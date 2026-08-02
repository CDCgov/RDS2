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
#                  design-shaped imputation for recruits (flat under
#                  "srs"/undeclared, degree-proportional under "ppd").
#   recruit channel pi_R: VH (population_size = NULL):
#                  N pi_R_i = n_B d_i / dbar with dbar the harmonic mean
#                  of RECRUIT degrees (the paper's section 5.1 estimator);
#                  all channels scale as 1/N, so no numeric N is needed
#                  and the cross term (second order) is dropped.
#                  SS (population_size given): the JOINT dual-frame solver
#                  in ss_fixed_point(seeds=, seed_weights=): combined
#                  inclusion and degree table iterated to self-consistency,
#                  seed depletion inside the loop, seeds' own recruitment
#                  channel by add-one-back. The VH branch is that solver's
#                  N -> Inf limit (tested in test-seed-conditioning.R).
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
#'   population.
#' @param population_size Known N. NULL (default) gives the VH
#'   small-fraction limit, which needs no numeric N; a value hands the whole
#'   construction to [ss_fixed_point()]'s joint dual-frame solver, which
#'   iterates the combined inclusion and the degree table to
#'   self-consistency.
#' @param seed_design Declared seed design (`"srs"` or `"ppd"`), shaping the
#'   recruits' imputed seed channel; see [ss_fixed_point()]. NULL (the
#'   default) assumes `"srs"`.
#' @return List with `weights` (summing to N, or n when N is absent),
#'   the N-scaled channel components `pi_recruit` and `pi_seed_channel`,
#'   `is_seed`, `seed_mass_share` (fraction of total weight mass on the
#'   seed stratum), `mean_degree` (the VH harmonic estimate, or the SS
#'   fit's), and `method`. Full frame coverage (N_frame = N) is assumed.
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
                                seed_design = NULL,
                                ...) {
  degree <- .getvar(enquo(x), data, "degree", "x")
  seed_weights <- .mask_eval(enquo(seed_weights), data)
  n <- length(degree)
  stopifnot(
    length(seed_weights) == n,
    all(is.finite(degree)),
    all(degree > 0)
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

  if (is.null(population_size)) {
    # VH small-fraction limit: N-scaled channels, cross term dropped as
    # second order. Recruit channel from the recruit harmonic mean; seed
    # channel Hajek for seeds, flat tier-2 imputation for recruits.
    method <- "vh"
    recruit_degrees <- degree[!is_seed]
    mean_degree <- length(recruit_degrees) / sum(1 / recruit_degrees)
    pi_recruit_scaled <- n_recruit * degree / mean_degree
    pi_seed_scaled <- numeric(n)
    pi_seed_scaled[is_seed] <- sum(w_raw) / w_raw
    pi_seed_scaled[!is_seed] <- n_seeds
    combined <- pi_seed_scaled + pi_recruit_scaled
    weights <- ifelse(combined > 0, 1 / combined, 0)
    weights <- weights * n / sum(weights)
  } else {
    # Finite population: the whole construction is the joint dual-frame
    # solver -- combined inclusion and degree table iterated to
    # self-consistency, seed depletion inside the loop, seeds' recruitment
    # channel by add-one-back. The solver's weights ARE the construction
    # (1/pi, Hajek-scaled to N); nothing is re-derived here.
    method <- "ss"
    N <- as.numeric(population_size)
    ss_fit <- ss_fixed_point(degrees = degree, population_size = N,
                             seeds = is_seed, seed_weights = seed_weights,
                             seed_design = seed_design)
    mean_degree <- ss_fit$mean_degree
    pi_recruit_scaled <- N * ss_fit$pi_recruit
    pi_seed_scaled <- N * ss_fit$pi_T
    weights <- ss_fit$weights
  }

  list(
    weights = weights,
    pi_recruit = pi_recruit_scaled,
    pi_seed_channel = pi_seed_scaled,
    is_seed = is_seed,
    seed_mass_share = sum(weights[is_seed]) / sum(weights),
    mean_degree = mean_degree,
    method = method
  )
}
