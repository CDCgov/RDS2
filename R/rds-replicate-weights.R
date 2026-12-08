# Bootstrap replicate weights, for use outside this package.
#
# Ported in mechanism from RDS/R/replicate-weights.R:59-76, which is the only
# place RDS solves the problem this has to solve:
#
#   A replicate is a resample of (outcome, degree) along the tree. Its unit i
#   is NOT the same person as original row i -- it has a redrawn group and a
#   redrawn degree -- so its weight cannot simply be written into row i. But
#   svrepdesign() requires columns aligned to the ORIGINAL rows, because it
#   pairs each column with the original outcome values.
#
# The resolution is to attribute each replicate unit's weight to a randomly
# chosen original respondent sharing its (group, degree) cell, accumulating.
# The column then sits on the original rows while still carrying the
# replicate's weight structure.
#
# THE KEY IS THE ESTIMAND, not the fitted group. A replicate unit carrying
# estimand value v and degree d is attributed to an original respondent with
# that same (v, d). The column's weight mass on each value therefore equals the
# replicate's, and the weighted mean or proportion computed from the column is
# IDENTICALLY the replicate's own estimate -- so svrepdesign reproduces
# hcg_bootstrap()'s standard error rather than approximating it (measured on
# rdsmadrona at B = 25: 0.01100 against 0.01099). That identity is the sharpest
# available check that the attribution is right, and test-replicate-weights.R
# asserts it for both a categorical and a continuous outcome.
#
# Keying on the fitted group instead -- which is what this did first -- agrees
# for a plain categorical outcome, where group and estimand coincide, and
# quietly fails for a continuous one: it preserves mass per quantile BIN, not
# per value, so the column's weighted mean is not the replicate's. It also made
# the function depend on the generating fit for no reason.
#
# What it does not buy. The identity is specific to the estimand. For any OTHER
# column -- a second outcome, a regression covariate -- the attributed
# respondent shares the estimand and degree but not that column's value, so the
# column transmits the variability of the WEIGHTS without the variability of
# the VALUES, and intervals will run narrow. Use hcg_bootstrap() when this
# package can compute the estimand; use replicate weights when it cannot.
#
# Two departures from RDS. It computes `ids <- which(g == gb[i] & d == db[i])`
# inside a per-unit loop -- O(n^2) per replicate, and it errors on an empty
# cell because sample.int(0, 1) does. This uses the same offset/count tables
# the outcome reconstruction uses (R/reconstruct.R), which are built once, draw
# the whole column vectorised, and fall back to the group marginal when a cell
# was never observed.

#' Bootstrap replicate weights for use with the survey package
#'
#' Computes sample weights on each bootstrap replicate and attributes them
#' back to the original rows, giving an `n` x `n_samples` frame that
#' `survey::svrepdesign()` consumes directly.
#'
#' @param estimate An estimate from [rds_estimate()] (either method). The
#'   weights are recomputed with *this* estimator on every replicate, so the
#'   columns describe the design the estimate was actually produced under.
#' @param n_samples Number of replicate columns.
#' @param hcg_params Named list of settings for the generating HCG fit; see
#'   [hcg_bootstrap()].
#' @param include_sample_weights If `TRUE` (default) the first column,
#'   `weights`, holds the observed sample's weights -- what
#'   `svrepdesign(weights = )` wants.
#' @param refit_nodes Quadrature nodes for the per-replicate refits; same
#'   contract as in [hcg_bootstrap()].
#' @param parallel Fork the replicates across processes.
#' @param ncores Number of processes when `parallel = TRUE`.
#' @param ... Passed to [hcg_replicates()].
#' @return A data frame with `n_samples` columns named `rep_1` ... `rep_B`
#'   (plus `weights` first, unless disabled), in the **original row order** of
#'   the data passed to the estimate. Every column sums to the same total as
#'   the sample weights.
#' @details
#' **The scale is the population size**, matching `weights(estimate)`, not
#' normalised to 1. That makes `combined.weights = TRUE` the correct
#' `svrepdesign()` setting: the columns are complete weights, not multipliers.
#'
#' **For the estimand these are exact, not approximate.** Attribution matches
#' on the estimand's value as well as degree, so a replicate unit is always
#' placed on an original respondent holding the same value, and the weighted
#' proportion or mean computed from a column is identically that replicate's
#' own estimate. `svrepdesign()` therefore reproduces [hcg_bootstrap()]'s
#' standard error rather than approximating it -- for a continuous outcome as
#' well as a categorical one.
#'
#' **For any other variable they will run narrow.** A second outcome, or a
#' regression covariate, is not what the attribution matched on: the chosen
#' respondent shares the estimand and degree but not that column's value. The
#' columns then carry the variability of the weights without the variability
#' of the values. Use [hcg_bootstrap()] when this package can compute the
#' estimand, and replicate weights when it cannot.
#' @examples
#' data(rdsmadrona)
#' est <- rds_estimate(factor(disease), data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)
#' set.seed(1)
#' rw <- rds_replicate_weights(est, n_samples = 20)
#' dim(rw)
#' # Every column carries the same total mass as the sample weights.
#' range(colSums(rw))
#'
#' if (requireNamespace("survey", quietly = TRUE)) {
#'   d <- survey::svrepdesign(data = rdsmadrona, weights = rw$weights,
#'                            repweights = rw[-1], type = "bootstrap",
#'                            combined.weights = TRUE)
#'   survey::svymean(~ factor(disease), d)
#' }
#' @seealso [hcg_bootstrap()], [rds_aggregate_weights()]
#' @export
rds_replicate_weights <- function(estimate, n_samples = 500,
                                  include_sample_weights = TRUE,
                                  parallel = FALSE,
                                  ncores = parallel::detectCores(),
                                  hcg_params = list(),
                                  refit_nodes = NULL, ...) {
  if (!inherits(estimate, "rds_estimate")) {
    stop("rds_replicate_weights() takes the result of rds_estimate().",
         call. = FALSE)
  }
  if (is.null(estimate$weights)) {
    stop("this estimate carries no weights, so there is nothing to replicate. Re-run it with weights = TRUE.",
         call. = FALSE)
  }
  n_samples <- as.integer(n_samples)
  if (is.na(n_samples) || n_samples < 1) {
    stop("`n_samples` must be a positive number of replicate columns.",
         call. = FALSE)
  }
  gen <- .bootstrap_generator(estimate, hcg_params)
  n <- estimate$n

  # (estimand value, degree) -> the ORIGINAL ROW INDICES occupying that cell.
  # Built once from the estimate's own data, in the user's row order, with the
  # row index as the payload -- so a draw against it lands directly on the row
  # the column has to fill and nothing needs un-sorting afterwards.
  #
  # Keyed on the ESTIMAND, not on the fitted group. That is what RDS keys on
  # (replicate-weights.R:60-63 uses the outcome variable), and it is what makes
  # the column exact: mass is preserved per estimand VALUE, so the weighted
  # mean or proportion computed from the column is identically the replicate's
  # own estimate. Keying on the fitted group preserves mass per BIN for a
  # continuous outcome, which is not the same thing and quietly breaks the
  # identity. It also makes this function independent of the generating model.
  cell <- .recon_table(estimate$estimand, estimate$degrees, seq_len(n))

  est_fun <- .replicate_estimator(estimate, refit_nodes = refit_nodes)
  fun <- function(b) {
    e <- est_fun(b)
    w <- e$weights
    drawn <- .recon_draw(b$outcome, b$degree, cell)
    dest <- drawn$value
    ok <- !is.na(dest) & w > 0
    col <- numeric(n)
    if (any(ok)) {
      agg <- tapply(w[ok], factor(dest[ok], levels = seq_len(n)), sum)
      agg[is.na(agg)] <- 0
      col <- as.numeric(agg)
    }
    list(col = col, fallback = drawn$n_fallback,
         dropped = sum(is.na(dest) & w > 0))
  }

  reps <- hcg_replicates(gen, n_samples, fun = fun, parallel = parallel,
                         ncores = ncores, ...)

  mat <- vapply(reps, `[[`, numeric(n), "col")
  dim(mat) <- c(n, n_samples)
  fallbacks <- sum(vapply(reps, `[[`, integer(1), "fallback"))
  dropped <- sum(vapply(reps, `[[`, integer(1), "dropped"))
  if (dropped) {
    warning(sprintf("%d replicate unit(s) across %d replicates had no original respondent to attribute their weight to and were dropped; those columns sum to less than the sample weights.",
                    dropped, n_samples), call. = FALSE)
  }

  out <- as.data.frame(mat)
  names(out) <- paste0("rep_", seq_len(n_samples))
  if (isTRUE(include_sample_weights)) {
    out <- cbind(weights = estimate$weights, out)
  }
  attr(out, "reconstruction_fallbacks") <- fallbacks
  # Carried so rds_aggregate_weights() can convert a whole-population figure into
  # a denominator population, the same way rds_aggregate() does from the estimate.
  attr(out, "subset_share") <- estimate$subset_share
  out
}
