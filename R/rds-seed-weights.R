# Combined-inclusion sample weights for the UNGROUPED estimators (SS and
# VH) with design-weighted random seeds -- the m = 1 case of the
# SEED_WEIGHTS.md section 6.4 construction (SEED_IMPLEMENTATION_PLAN.md
# Step 5b). One function serves both estimators because VH is exactly the
# N -> infinity limit of SS: the method follows from whether a population
# size is supplied.
#
#   pi_i = pi_T_i + pi_R_i - pi_T_i * pi_R_i,      weight_i prop. 1/pi_i
#
#   seed channel   pi_T: Hajek-rescaled design weights (full-coverage
#                  assumption N_frame = N; only RELATIVE weights matter),
#                  tier-2 population-average imputation n_seeds / N for
#                  recruits.
#   recruit channel pi_R: expected-sample-size identity, now global
#                  (sum_pop pi_R = n_B). VH (population_size = NULL):
#                  N pi_R_i = n_B d_i / dbar with dbar the harmonic mean
#                  of RECRUIT degrees (the paper's section 5.1 estimator);
#                  all channels scale as 1/N, so no numeric N is needed
#                  and the cross term (second order) is dropped.
#                  SS (population_size given): exact successive-sampling
#                  inclusion at the ss_fixed_point degree table,
#                  SEED-DEPLETED by the observed seeds (the b-prime form,
#                  measured essentially exact to n/N = 0.5 in
#                  studies/random_seed/weights_out).
#
# There is no group structure, so calibration carries no distributional
# content -- a single global rescale to N (or n). The recruitment TREE is
# never used, so subject/recruiter ids are not taken: the seed set is
# encoded in seed_weights' NA pattern.

#' Sample weights for SS/VH estimators with design-weighted random seeds
#'
#' @param x Per-subject degree (network size).
#' @param data Optional data frame that the variable arguments are resolved
#'   against. Absent, or lacking the named column, they resolve in the caller,
#'   which is the raw-vector call style.
#' @param ... Unused.
#' @param seed_weights Design weights for the randomly selected seeds:
#'   one entry per subject, a positive weight at every seed position and
#'   NA at every non-seed position (the NA pattern IS the seed
#'   indicator). Only the relative weights matter. Supplying weights
#'   asserts the seeds are a probability sample from the target
#'   population (SEED_WEIGHTS.md section 1.1).
#' @param population_size Known N. NULL (default) gives the VH
#'   small-fraction limit, which needs no numeric N; a value switches the
#'   recruitment channel to the exact successive-sampling inclusion at
#'   the `ss_fixed_point` fit.
#' @param coverage Assumed frame coverage phi in (0, 1]; see
#'   `rds_weights` -- a sensitivity diagnostic, not a remedy.
#' @return List with `weights` (summing to N, or n when N is absent),
#'   the N-scaled channel components `pi_recruit` and `pi_seed_channel`,
#'   `is_seed`, `seed_mass_share` (fraction of total weight mass on the
#'   seed stratum), `mean_degree` (the VH harmonic estimate, or the SS
#'   fit's), `method`, and `coverage`. (A recruit-stratum design-effect
#'   knob was implemented, measured, and REMOVED: under the combined
#'   multiplicity weights the stratum means are individually biased and
#'   positively correlated -- recruits partially mirror the seed draw --
#'   so no value of it beat the pure construction on MSE in either seed
#'   regime tested; see studies/random_seed/weights_out/study_deff.R.)
#' @examples
#' data(rdsmadrona)
#' # Seeds carry a design weight; everyone else is NA.
#' is_seed <- !(rdsmadrona$recruiter_id %in% rdsmadrona$id)
#' sw <- ifelse(is_seed, 1, NA_real_)
#' w <- rds_weights(rdsmadrona$degree, sw, population_size = 1000)
#' sum(w$weights)
#' w$seed_mass_share                     # share of weight on the seed stratum
#' @export
rds_weights.default <- function(x,
                                seed_weights,
                                data = NULL,
                                population_size = NULL,
                                coverage = 1,
                                ...) {
  .e <- parent.frame()
  degree <- .getvar(substitute(x), data, .e, "degree", "x")
  seed_weights <- eval(substitute(seed_weights), data, .e)
  n <- length(degree)
  stopifnot(
    length(seed_weights) == n,
    all(is.finite(degree)),
    all(degree > 0),
    is.numeric(coverage), length(coverage) == 1,
    coverage > 0, coverage <= 1
  )
  is_seed <- !is.na(seed_weights)
  if (!any(is_seed)) {
    stop("no seeds: seed_weights is NA everywhere. This function is for ",
         "designs with randomly selected, design-weighted seeds; for ",
         "unseeded SS/VH weights use ss_inclusion_weights / 1 over degree.",
         call. = FALSE)
  }
  if (all(is_seed)) {
    stop("no recruits: seed_weights is non-NA everywhere", call. = FALSE)
  }
  w_raw <- as.numeric(seed_weights[is_seed])
  if (!all(is.finite(w_raw)) || any(w_raw <= 0)) {
    stop("seed weights must be positive and finite", call. = FALSE)
  }
  n_seeds <- sum(is_seed)
  n_recruit <- n - n_seeds

  # Recruit channel, N-scaled (b_i = N * pi_R_i).
  if (is.null(population_size)) {
    method <- "vh"
    recruit_degrees <- degree[!is_seed]
    mean_degree <- length(recruit_degrees) / sum(1 / recruit_degrees)
    pi_recruit_scaled <- n_recruit * degree / mean_degree
  } else {
    method <- "ss"
    ss_fit <- ss_fixed_point(degrees = degree, population_size = population_size)
    mean_degree <- ss_fit$mean_degree
    counts <- as.numeric(ss_fit$population_count)
    seed_tab <- table(factor(degree[is_seed],
                             levels = ss_fit$degree_value))
    counts <- pmax(counts - as.numeric(seed_tab), 1e-9)
    incl <- ss_inclusion_weights(degree, ss_fit$degree_value, counts,
                       n = n_recruit)
    pi_recruit_scaled <- as.numeric(population_size) / incl$weights
  }

  # Seed channel, N-scaled (a_i = N * pi_T_i): Hajek under the
  # full-coverage assumption; tier-2 imputation for recruits.
  pi_seed_scaled <- numeric(n)
  pi_seed_scaled[is_seed] <- sum(w_raw) / (coverage * w_raw)
  pi_seed_scaled[!is_seed] <- n_seeds

  if (!is.null(population_size)) {
    pi_t <- pmin(1, pi_seed_scaled / population_size)
    pi_r <- pmin(1, pi_recruit_scaled / population_size)
    combined <- pi_t + pi_r - pi_t * pi_r
  } else {
    combined <- pi_seed_scaled + pi_recruit_scaled
  }
  weights <- ifelse(combined > 0, 1 / combined, 0)

  # Global rescale (no group structure to calibrate to).
  total_mass <- if (is.null(population_size)) n else
    as.numeric(population_size)
  weights <- weights * total_mass / sum(weights)

  list(
    weights = weights,
    pi_recruit = pi_recruit_scaled,
    pi_seed_channel = pi_seed_scaled,
    is_seed = is_seed,
    seed_mass_share = sum(weights[is_seed]) / sum(weights),
    mean_degree = mean_degree,
    method = method,
    coverage = coverage
  )
}
