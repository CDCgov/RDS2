# Which branch of the estimator will run.
#
# Factored out because TWO callers need the answer and they must not disagree:
# hcg() dispatches on it, and rds_estimate() needs it to know whether `time`
# is required -- the finite-population estimator reads the sample as a
# sequence, the small-fraction one is order-free. If these two rules drifted
# apart, rds_estimate() would either demand a time the estimator never uses or
# fail to demand one it does.
.use_small_fraction <- function(n, population_size, small_fraction = NULL) {
  if (is.null(population_size)) {
    if (isFALSE(small_fraction)) {
      stop("small_fraction = FALSE needs a population_size: the ",
           "finite-population correction is a function of N.", call. = FALSE)
    }
    return(TRUE)
  }
  if (is.null(small_fraction)) return(n / population_size < 0.01)
  isTRUE(small_fraction)
}

#' Homophily configuration graph (HCG) estimator
#'
#' Dispatches between the finite-population estimator [hcg_exact()] and its
#' small-sample-fraction closed form [hcg_small_fraction()].
#'
#' @param outcome The trait of interest. Resolved against `data` when given.
#' @param id,recruiter_id,degree Per-subject columns. Required, but resolved
#'   from a same-named column of `data` when not supplied.
#' @param time Recruitment time, resolved from a `time` column of `data` when
#'   not supplied. Required on the finite-population path, where it verifies
#'   that the rows are in recruitment order; not needed on the small-fraction
#'   path, which is order-free. Wave is never substituted for it -- wave is
#'   topological depth, not elapsed time. Pass `time = seq_along(id)` if the
#'   rows are already ordered.
#' @param data Optional data frame the variables are resolved against.
#' @param population_size Population size N. `NULL` forces the small-fraction
#'   path, since the finite-population correction needs N.
#' @param small_fraction `NULL` (default) selects automatically on
#'   `n / N < 0.01`; `TRUE` or `FALSE` forces the branch. Note that a
#'   small-fraction fit still *uses* `population_size` when one is given: N
#'   does not enter the estimate (the estimator is the n/N -> 0 limit), but it
#'   sets `group_size = N * y_hat` and puts sample weights on the population
#'   scale rather than expressing them as shares of n.
#' @param seed_weights Optional per-subject design weights for randomly
#'   selected seeds (`NA` off seeds).
#' @param ... Passed to the selected estimator.
#' @param weights If `TRUE`, compute and attach per-subject sample weights.
#'   Off by default: weights are genuine extra work, not a by-product of
#'   fitting, and code built on these kernels should not pay for what it does
#'   not use.
#' @return An `rds_fit`.
#' @examples
#' data(rdsmadrona)
#'
#' # Columns named by convention are found in `data`.
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' fit
#'
#' # Name them explicitly when they differ (rdstime uses SER / NETWORK).
#' data(rdstime)
#' hcg(var1, id = SER, recruiter_id = recruiter.id, degree = NETWORK,
#'     time = DATEINTERVIEW, data = rdstime, population_size = 3000)
#'
#' # Or pass vectors directly -- the same call, with no `data`.
#' hcg(rdsmadrona$disease, rdsmadrona$id, rdsmadrona$recruiter_id,
#'     rdsmadrona$degree, time = seq_len(nrow(rdsmadrona)),
#'   population_size = 1000)
#'
#' # Weights are extra work, so ask for them.
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' sum(weights(fit))          # calibrated to the population size
#' summary(fit)
#' @export
hcg <- function(outcome, id, recruiter_id, degree, time, data = NULL,
                population_size = NULL, small_fraction = NULL,
                seed_weights = NULL, ..., weights = FALSE) {
  .e <- parent.frame()
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree), seed_weights = missing(seed_weights),
          time = missing(time))
  # The dispatcher resolves EVERY data column itself and hands the estimators
  # plain vectors with data = NULL. Passing the promises down instead would
  # make the inner substitute() resolve in hcg()'s frame rather than the
  # user's -- the standard NSE-through-a-wrapper trap, and the reason any
  # future wrapper around these functions must resolve before delegating.
  outcome <- .getvar(substitute(outcome), data, .e, "outcome")
  subject_id <- .getvar(if (.m[["id"]]) NULL else substitute(id), data, .e, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          substitute(recruiter_id), data, .e, "recruiter_id")
  degree <- .getvar(if (.m[["degree"]]) NULL else substitute(degree), data, .e,
                    "degree")
  seed_weights <- if (.m[["seed_weights"]]) NULL else
    eval(substitute(seed_weights), data, .e)
  # Resolve here, not in hcg_exact: passing the promise down would make the
  # inner substitute() evaluate it in hcg()'s frame rather than the user's.
  # Same convention as the other columns: not supplied means look for a
  # same-named column of `data`. See rds_estimate() for why `time` may not be
  # the one argument that skips this.
  time <- .optvar(if (.m[["time"]]) NULL else substitute(time), data, .e,
                  "time", supplied = !.m[["time"]])

  small_fraction <- .use_small_fraction(length(subject_id), population_size,
                                        small_fraction)

  if (small_fraction) {
    # Genuinely order-free: tallies and harmonic means, no sequence anywhere.
    # Demanding `time` on this path would be a tax that buys nothing, so it is
    # accepted and ignored.
    hcg_small_fraction(outcome = outcome, id = subject_id,
                       recruiter_id = recruiter_id, degree = degree,
                       data = NULL, population_size = population_size,
                       seed_weights = seed_weights, weights = weights, ...)
  } else {
    if (is.null(time)) {
      stop("hcg() requires `time` on the finite-population path: it reads the sample as a sequence, so it needs to know what defines that order. Pass the recruitment time; if the rows are already in recruitment order, say so with time = seq_along(id). rds_estimate() handles the sorting for you. (No time is needed when population_size is NULL or small_fraction = TRUE -- that estimator is order-free.)",
           call. = FALSE)
    }
    hcg_exact(outcome = outcome, id = subject_id,
              recruiter_id = recruiter_id, degree = degree, time = time,
              data = NULL, population_size = population_size,
              seed_weights = seed_weights, weights = weights, ...)
  }
}
