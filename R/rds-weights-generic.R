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
#' Weights are not a by-product of fitting -- this does real work (per-group
#' successive-sampling inclusion, then calibration) -- which is why the
#' estimators take `weights = FALSE` by default. Call this directly, or refit
#' with `weights = TRUE`, or use `weights(fit)`.
#'
#' Before Phase 1 the two branches were separate exported functions
#' (`hcg_sample_weights` and `rds_seed_weights`) with different conventions for
#' identifying seeds. They are one generic now.
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' w <- rds_weights(fit)$weights
#' sum(w)
#' @export
rds_weights <- function(x, ...) UseMethod("rds_weights")
