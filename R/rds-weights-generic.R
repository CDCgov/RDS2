#' Sample weights for an RDS study
#'
#' Generic. Given a fitted model it returns per-subject weights calibrated so
#' that each group's weight mass matches the fitted group size; given a degree
#' vector and seed design weights it returns the ungrouped (no-outcome)
#' analogue for designs with randomly selected, design-weighted seeds.
#'
#' @param x An `rds_fit`, or a per-subject degree vector.
#' @param ... Passed to the method.
#' @return A list with `weights` and the inclusion-probability components.
#' @details
#' Weights are not a by-product of fitting: computing them means per-group
#' successive-sampling inclusion followed by calibration, so the estimators
#' take `weights = FALSE` by default. To get them, call this on a fit, refit
#' with `weights = TRUE`, or use `weights(fit)`.
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' w <- rds_weights(fit)$weights
#' sum(w)
#' @export
rds_weights <- function(x, ...) UseMethod("rds_weights")
