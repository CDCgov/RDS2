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
#' @return Numeric vector of weights.
#' @details
#' Differs deliberately from `RDS::vh.weights` in two ways. A degree of zero
#' is a hard **error** rather than being silently rewritten to 1: a
#' zero-degree respondent who was nonetheless recruited is a contradiction,
#' not a missing value, and it almost always means the questionnaire did not
#' count recruiters. Missing degrees are likewise an error rather than being
#' silently given weight 0 -- imputation is the caller's decision. The
#' mean-one normalization of the degrees is kept: it is a no-op for the
#' Hajek ratio, but it fixes the scale for anyone reading the weights.
#' @examples
#' data(rdsmadrona)
#' w <- vh_weights(degree, data = rdsmadrona, population_size = 1000)
#' sum(w)
#' @export
vh_weights <- function(degree, data = NULL, population_size = NULL) {
  .e <- parent.frame()          # eager: see ss_fixed_point
  degree <- .getvar(substitute(degree), data, .e, "degree")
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
  d <- length(degree) * degree / sum(degree)     # mean-one scale
  w <- 1 / d
  if (!is.null(population_size)) w <- population_size * w / sum(w)
  w
}
