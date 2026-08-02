#' Volz-Heckathorn (RDS-II) weights
#'
#' Inverse-degree sampling weights: the small-sample-fraction limit of the
#' successive-sampling weights. Kept as a comparator and as a component of the
#' contingency test's null weighting.
#'
#' @param degree Per-subject network size. Resolved against `data` when given.
#' @param data Optional data frame the variables are resolved against.
#' @param population_size If supplied, weights are scaled to sum to N;
#'   otherwise they sum to the sample size.
#' @param seeds Optional logical vector marking seed rows. Seeds are
#'   conditioned on, not sampled: they get weight 0 and the recruits'
#'   inverse-degree weights carry the whole total. This is the
#'   \eqn{N \to \infty} limit of [ss_fixed_point()] with the same `seeds`
#'   (a self-representing unit's share of the total is \eqn{1/N \to 0}).
#' @return Numeric vector of weights.
#' @details
#' A degree of zero is an **error**: a zero-degree respondent who was
#' nonetheless recruited is a contradiction, not a missing value, and it
#' usually means the questionnaire did not count recruiters. A missing degree
#' is also an error -- impute it first, with [rds_estimate()] or by hand.
#'
#' The scale is fixed on the WEIGHTS, so they sum to `n` (mean weight 1), or
#' to `population_size` when one is given. This is a no-op for the Hajek
#' ratio, which is scale-invariant, but it makes `sum(w)` mean what it says
#' and it is what `rds_estimate(method = "ss")` relies on when it uses these as the
#' `N = Inf` limit of the successive-sampling weights.
#' @examples
#' data(rdsmadrona)
#' w <- vh_weights(degree, data = rdsmadrona, population_size = 1000)
#' sum(w)
#' @export
vh_weights <- function(degree, data = NULL, population_size = NULL,
                       seeds = NULL) {
  degree <- .getvar(enquo(degree), data, "degree")
  if (anyNA(degree)) {
    stop(sprintf("%d of %d degrees are missing. Impute them first (RDS2 does ",
                 sum(is.na(degree)), length(degree)),
         "not silently give missing degrees zero weight).", call. = FALSE)
  }
  if (any(degree == 0)) {
    stop(sprintf(
      "%d of %d subjects report degree 0, which cannot be true of someone who was recruited. This usually means the network-size question did not count recruiters; consider `degree + 1`.",
      sum(degree == 0), length(degree)), call. = FALSE)
  }
  if (any(degree < 0)) stop("negative degree", call. = FALSE)
  # Scale so the weights sum to n (equivalently, mean weight 1), which is what
  # this function has always documented. It previously normalised the DEGREES
  # to mean one and inverted, which fixes the scale of the degrees and leaves
  # the weights' scale free: by Jensen, mean(1/d) >= 1/mean(d), so the total
  # came out as n times the arithmetic-over-harmonic mean degree ratio -- 597.5
  # rather than 500 on rdsmadrona. Hajek estimates are scale-invariant so no
  # estimate ever moved, but `sum(w)` did not mean what it said, and replicate
  # weights built on VH had a different total in every column.
  w <- 1 / degree
  if (!is.null(seeds)) {
    if (!is.logical(seeds) || length(seeds) != length(degree) || anyNA(seeds)) {
      stop("`seeds` must be a logical vector with one entry per degree and ",
           "no NAs", call. = FALSE)
    }
    if (all(seeds)) {
      stop("every row is a seed: there are no recruits to weight", call. = FALSE)
    }
    # Conditioning: seeds carry no recruitment-channel weight, and on this
    # scale (the N -> Inf limit) a self-representing unit's mass is 0, so the
    # recruits carry the whole total.
    w[seeds] <- 0
  }
  total <- if (is.null(population_size)) length(degree) else population_size
  total * w / sum(w)
}
