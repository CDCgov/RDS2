# The successive-sampling estimator as an estimate object.
#
# Why this is a two-step call -- ss_fixed_point() then ss_estimate() -- rather
# than an `estimator = "ss"` argument on rds_estimate():
#
#   SS WEIGHTS DO NOT DEPEND ON THE OUTCOME. They are a function of the degree
#   distribution alone, so one degree fit serves every outcome in the study,
#   and refitting it per outcome would be pure waste. HCG weights are the
#   opposite: the transition matrix is estimated on the outcome's own groups,
#   so an HCG fit cannot be reused across outcomes at all.
#
# That asymmetry is real and worth exposing. An `estimator =` switch would
# hide it behind a single call shape and quietly refit the degree distribution
# once per outcome.
#
# The outcome handling routes through .prepare_outcome(), the same helper
# rds_estimate() uses, so missing outcomes and `subset` mean exactly the same
# thing on both paths. Nothing else in the preparation layer applies here:
# there is no binning (the estimator never forms outcome groups), no rare-group
# pooling (there is no transition matrix to destabilise), and no sorting (the
# estimator is order-free -- it reads per-degree tallies, not a sequence).

#' Successive-sampling (Gile) estimate of a population quantity
#'
#' Applies the successive-sampling weights from [ss_fixed_point()] to an
#' outcome, giving a Hajek estimate. A **factor or character** outcome gives
#' prevalences; a **numeric** gives a weighted mean, exactly as in
#' [rds_estimate()].
#'
#' @param outcome The trait of interest. Resolved against `data` when given.
#' @param fit A fit from [ss_fixed_point()]. Its `weights` must be aligned
#'   row-for-row with `outcome` -- pass the same data frame to both.
#' @param id,recruiter_id The recruitment tree. Required, but resolved from
#'   same-named columns of `data` when not supplied. The point estimate does
#'   not use them; they are what lets [rds_bootstrap()] build a recruitment
#'   model for this estimate, and they are validated here so a broken tree is
#'   reported at estimation time rather than at bootstrap time.
#' @param data Optional data frame the variables are resolved against.
#' @param subset Logical vector; subjects outside it are held out of the
#'   estimate, exactly as missing outcomes are.
#' @return An `ss_estimate` object, which is an [rds_estimate()] with a
#'   different `$fit`. Carries the estimate, the per-subject `weights`, and a
#'   recipe recording how it was produced.
#' @details
#' **The weights come from the whole sample, the estimate from part of it.**
#' A subject with a missing outcome still contributes their degree to the
#' successive-sampling fit -- the degree distribution is a property of the
#' sample, not of the outcome -- and is then dropped from the Hajek average,
#' which renormalises over the rest. This is the same excluded-level logic
#' [rds_estimate()] applies to the recruitment tree, applied to the quantity
#' this estimator actually reads.
#'
#' **Bootstrapping needs a recruitment model.** The SS estimator has none: it
#' is a design-based weighting with no model of who recruited whom, so its
#' sampling distribution cannot be simulated from the fit alone.
#' `rds_bootstrap()` on an `ss_estimate` therefore fits an HCG to supply the
#' generator, and recomputes *this* estimator on each replicate. See
#' [rds_bootstrap()].
#' @seealso [ss_fixed_point()] for the degree fit, [rds_estimate()] for the
#'   HCG estimator, [rds_bootstrap()] for standard errors.
#' @examples
#' data(rdsmadrona)
#'
#' # One degree fit serves every outcome in the study.
#' ss <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000)
#' ss_estimate(disease, ss, data = rdsmadrona)
#' ss_estimate(todiseased, ss, data = rdsmadrona)
#' @export
ss_estimate <- function(outcome, fit, id, recruiter_id, data = NULL,
                        subset = NULL) {
  .e <- parent.frame()
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id))
  outcome <- .getvar(substitute(outcome), data, .e, "outcome")
  id <- .getvar(if (.m[["id"]]) NULL else substitute(id), data, .e, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          substitute(recruiter_id), data, .e, "recruiter_id")
  subset <- eval(substitute(subset), data, .e)

  .ss_estimate_fit(outcome, fit, id, recruiter_id, subset = subset)
}

# The estimator proper, on plain vectors. Same shell/internal split as
# rds_estimate(): rds_bootstrap() recomputes through this, so the bootstrap
# and the point estimate are the same code by construction.
.ss_estimate_fit <- function(outcome, fit, id, recruiter_id, subset = NULL) {
  if (!is.list(fit) || is.null(fit$weights) || is.null(fit$degree_value)) {
    stop("`fit` must come from ss_fixed_point(). (For an HCG fit, the estimator is rds_estimate().)",
         call. = FALSE)
  }
  n <- length(outcome)
  if (length(fit$weights) != n) {
    stop(sprintf("`fit` was built on %d subject(s) but `outcome` has %d. The successive-sampling weights are aligned row-for-row with the degrees ss_fixed_point() was given, so both calls need the same data in the same order.",
                 length(fit$weights), n), call. = FALSE)
  }
  if (length(id) != n || length(recruiter_id) != n) {
    stop(sprintf("length mismatch: outcome has %d element(s), id has %d, recruiter_id has %d",
                 n, length(id), length(recruiter_id)), call. = FALSE)
  }
  # Validated here rather than at bootstrap time: a duplicate id or a missing
  # recruiter is a data problem the user wants told about now, even though the
  # point estimate below does not read the tree.
  .validate_tree(id, recruiter_id)

  # groups = FALSE: no binning, no pooling. See the file header.
  po <- .prepare_outcome(outcome, subset = subset, groups = FALSE)

  w <- as.numeric(fit$weights)
  w[po$mask] <- 0
  keep <- !po$mask
  if (po$is_continuous) {
    estimate <- wtd_mean(outcome[keep], w[keep])
    spread <- c(sd = wtd_sd(outcome[keep], w[keep]))
    quantiles <- wtd_quantile(outcome[keep], w[keep])
  } else {
    estimate <- wtd_mean(droplevels(factor(outcome[keep])), w[keep])
    spread <- NULL
    quantiles <- NULL
  }

  out <- list(
    estimate = estimate,
    outcome_type = if (po$is_continuous) "continuous" else "categorical",
    sd = spread, quantiles = quantiles,
    weights = w,
    excluded = po$mask,
    ids = as.character(id),
    # Same contract as rds_estimate(): the estimand and the degree in the
    # user's row order, with exclusion folded into the VALUE exactly as a
    # replicate carries it (NA for continuous, the reserved level otherwise).
    estimand = .estimand_with_exclusion(outcome, po$mask, po$is_continuous),
    degrees = as.numeric(fit$degrees),
    n = n, n_excluded = sum(po$mask),
    population_size = fit$population_size,
    # NULL, not a string: this estimator never sorts. It reads per-degree
    # tallies, so there is no recruitment order for print() to report.
    time_source = NULL,
    pooled_groups = character(0),
    breaks = NULL,
    fit = fit,
    order = seq_len(n),
    # The estimator does not use the tree, but bootstrapping it does: the SS
    # estimator has no recruitment model of its own, so its sampling
    # distribution has to be generated from one that does. Keeping the inputs
    # here is what lets rds_bootstrap() build that generator without asking
    # the user to supply the data a second time.
    data = data.frame(id = as.character(id),
                      recruiter_id = as.character(recruiter_id),
                      degree = as.numeric(fit$degrees),
                      stringsAsFactors = FALSE),
    raw_outcome = outcome,
    recipe = list(estimator = "ss", population_size = fit$population_size,
                  ss = fit$recipe)
  )
  class(out) <- c("ss_estimate", "rds_estimate", "list")
  out
}
