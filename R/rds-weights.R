# Per-subject sample weights from an HCG fit (SEED_WEIGHTS.md section 6.4;
# SEED_IMPLEMENTATION_PLAN.md Step 5).
#
# Everything the construction needs beyond the raw data comes FROM THE FIT:
# the prevalences and mean degrees; the population size (sum of the fit's
# `group_size`, present whenever the fit was given one); the normalized
# per-subject seed weights (`fit$seed_weights`, stored by the estimators
# when the fit used design-weighted seeds); and the recruitment-channel
# method (exact successive-sampling inclusion from `degree_fits` for
# finite-population fits, the closed-form PPS limit for small-fraction
# fits).
#
# Unseeded fits keep the standard construction: every subject gets the
# recruitment-channel weight 1/pi_R, calibrated so each group's weight
# mass is proportional to the fitted prevalence.
#
# Seeded fits use the combined-inclusion (dual-frame) construction (S10):
#
#   pi_i = pi_T_i + pi_R_i - pi_T_i * pi_R_i,      weight_i prop. 1/pi_i,
#
# under the adopted assumptions: the TLS frame covers the full population
# (N_frame = N; seed weights Hajek-rescaled so their sample sum expands to
# N -- only RELATIVE seed weights matter), and recruits' unobserved TLS
# channel is imputed at the population average pi_T = n_seeds / N (tier 2:
# exact in aggregate under full coverage). Every inclusion probability
# scales as 1/N, so the seed/recruit arbiter is N-free and the
# small-fraction weights need no numeric N: for a fit without
# `group_size` the N-scaled forms are used directly and the
# (second-order) cross term is dropped. Seeds get BOTH channels -- a
# high-degree seed is weighted below its design weight because it had a
# second route into the sample (the multiplicity correction). A
# seeds-only (Hole B) group has no recruitment channel, so its weights
# reduce to the design weights.

#' Per-subject sample weights from an HCG fit
#'
#' @param x The fitted model.
#' @param ... Unused.
#' @return List with `weights` (calibrated so group totals are
#'   `N * y_hat[k]`, or `n * y_hat[k]` shares when the fit has no
#'   population size), the channel components `pi_recruit` and
#'   `pi_seed_channel` (on the N-scaled relative scale when N is absent),
#'   `is_seed`, and `seed_mass_share` -- each group's fraction of weight
#'   mass on the seed stratum (a section 6.4 diagnostic).
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' w <- rds_weights(fit)
#' sum(w$weights)                        # calibrated to N
#' tapply(w$weights, fit$data$outcome, sum)   # group mass = N * y_hat
#' @export
rds_weights.rds_fit <- function(x, ...) {
  fit <- x
  stopifnot(
    is.list(fit),
    all(c("y_hat", "mean_degree") %in% names(fit))
  )
  if (is.null(fit$data)) {
    stop("fit carries no $data (an older fit?); refit with the current ",
         "estimators, which ship the data on the fit", call. = FALSE)
  }
  subject_id <- fit$data$id
  recruiter_id <- fit$data$recruiter_id
  degree <- fit$data$degree
  outcome <- fit$data$outcome
  n <- length(subject_id)
  outcome <- as.factor(outcome)
  groups <- levels(outcome)
  n_groups <- length(groups)
  stopifnot(length(fit$y_hat) == n_groups,
            length(fit$mean_degree) == n_groups)
  y_hat <- as.numeric(fit$y_hat)
  mean_degree <- as.numeric(fit$mean_degree)
  group_index <- as.integer(outcome)
  is_seed <- !(recruiter_id %in% subject_id)
  n_recruit_by_group <- tabulate(group_index[!is_seed], n_groups)

  # Population size and recruitment-channel method, from the fit.
  population_size <- if (!is.null(fit$group_size)) {
    sum(as.numeric(fit$group_size))
  } else {
    NULL
  }
  method <- if (!is.null(fit$degree_fits) && !is.null(population_size)) {
    "ss"
  } else {
    "pps"
  }

  seed_weights <- fit$seed_weights
  seeded <- !is.null(seed_weights)
  if (seeded) {
    if (length(seed_weights) != n ||
        any(is.na(seed_weights[is_seed])) ||
        any(!is.na(seed_weights[!is_seed]))) {
      stop("fit$seed_weights does not align with the data's seed pattern",
           call. = FALSE)
    }
  }

  # Channels. Finite fits: block B ran the joint solver per group, and its
  # per-subject channels are ON the fit (degree_fits[[g]]$pi_recruit / $pi_T,
  # aligned to the group's members in row order) -- they are read, not
  # re-derived, so the fit and the weights cannot disagree. The support
  # covers every observed degree by construction, so the historical
  # falls-back-to-PPS support guard is gone. Small-fraction fits (no
  # degree_fits): the closed-form N-scaled limits, which are the solver's
  # N -> Inf limit (tested in test-seed-conditioning.R).
  pi_recruit_scaled <- numeric(n)
  pi_seed_scaled <- numeric(n)
  solver_backed <- rep(FALSE, n)
  for (g in seq_len(n_groups)) {
    members <- which(group_index == g)
    if (!length(members)) next
    df <- if (method == "ss") fit$degree_fits[[g]] else NULL
    if (!is.null(df) && !is.null(df$pi_recruit) &&
        length(df$pi_recruit) == length(members)) {
      pi_recruit_scaled[members] <- population_size * df$pi_recruit
      pi_seed_scaled[members] <- population_size * df$pi_T
      solver_backed[members] <- TRUE
      next
    }
    if (y_hat[g] <= 0 || mean_degree[g] <= 0) {
      pi_recruit_scaled[members] <- 0
      next
    }
    # The VH-limit closed form b_i = n_Bk * d_i / (y_hat_k * dbar_k)
    # (SEED_WEIGHTS.md section 6.4 Decision 1b).
    pi_recruit_scaled[members] <- n_recruit_by_group[g] * degree[members] /
      (y_hat[g] * mean_degree[g])
  }

  # Seed channel for rows the solver did not cover. Full frame coverage
  # (N_frame = N) is assumed throughout; the coverage knob and its
  # sensitivity sweep were removed 2026-08-02 (the post-hoc rescale of
  # stored channels was only a first-order approximation to a coverage
  # refit, and no study used coverage != 1).
  n_seeds <- sum(is_seed)
  if (seeded) {
    w_raw <- as.numeric(seed_weights[is_seed])
    # TLS channel, N-scaled: a_s = N * pi_T_s. Hajek: w_tilde expands to
    # N, so N * pi_T_s = N / w_tilde_s = sum(w) / w_s. Recruits: the flat
    # aggregate imputation N * pi_T = n_seeds (exact in aggregate).
    hand <- !solver_backed
    pi_seed_scaled[hand & is_seed] <-
      (sum(w_raw) / as.numeric(seed_weights))[hand & is_seed]
    # Recruits: the imputed channel, SHAPED BY THE DECLARED DESIGN (E2).
    # Flat under "srs"/undeclared (exact in aggregate); degree-proportional
    # under "ppd", N * pi_T = n_seeds * d / dbar with dbar the overall mean
    # degree, matching the seed_rate block B passes its per-group solves.
    # This branch was missing: the closed form hard-coded the flat form, so
    # a "ppd" declaration was silently ignored on the small-fraction path
    # and its weights came out as if the seeds had been drawn by SRS. Caught
    # by ladder rung 4, where the two estimators sat 2.4e-03 apart at every
    # N because a constant like that cannot be removed by growing N.
    hand_rec <- hand & !is_seed
    pi_seed_scaled[hand_rec] <-
      if (identical(fit$seed_design_declared, "ppd")) {
        dbar_all <- sum(y_hat * mean_degree)
        if (dbar_all > 0) n_seeds * degree[hand_rec] / dbar_all else n_seeds
      } else {
        n_seeds
      }
  } else {
    # Conditioning (E1): a seed was drawn with certainty and a non-seed was
    # not a seed with certainty, so pi_T is 1 on seeds and 0 elsewhere --
    # OVERWRITING any stored channel. The overwrite matters when a caller
    # strips seed_weights off a seeded fit (the "ignore the design"
    # comparator): the stored per-group channels still carry the seeded
    # solve's imputation, and mixing those with the conditioning statement
    # would be a silent hybrid of two constructions.
    pi_seed_scaled[] <- 0
    if (!is.null(population_size)) {
      pi_seed_scaled[is_seed] <- population_size
    }
  }

  # Combine. With N: true probabilities incl. the multiplicity cross term.
  # Without N: the N-scaled sum (cross term is second order in 1/N -- the
  # small-fraction form; the ratio pi_T/pi_R, which sets the seed/recruit
  # split, is exact either way).
  if (!is.null(population_size)) {
    pi_t <- pmin(1, pi_seed_scaled / population_size)
    pi_r <- pmin(1, pi_recruit_scaled / population_size)
    combined <- pi_t + pi_r - pi_t * pi_r
  } else {
    combined <- pi_seed_scaled + pi_recruit_scaled
  }
  weights <- ifelse(combined > 0, 1 / combined, 0)
  # Small-fraction unseeded: the N -> Inf limit of the certainty-unit weight
  # is 0 (a self-representing unit's share of the total vanishes).
  if (!seeded && is.null(population_size)) {
    weights[is_seed] <- 0
  }

  # Per-group calibration: group weight mass = N * y_hat[k] (or n shares).
  total_mass <- if (is.null(population_size)) n else population_size
  for (g in seq_len(n_groups)) {
    members <- which(group_index == g)
    if (!length(members)) next
    mass <- sum(weights[members])
    target <- total_mass * y_hat[g]
    weights[members] <- if (mass > 0) weights[members] * target / mass
    else if (length(members)) rep(target / length(members), length(members))
  }

  seed_mass_share <- vapply(seq_len(n_groups), function(g) {
    members <- group_index == g
    total <- sum(weights[members])
    if (total > 0) sum(weights[members & is_seed]) / total else NA_real_
  }, numeric(1))
  names(seed_mass_share) <- groups

  # Which construction produced each group's channels: "solver" means read
  # off block B's joint fit, "closed_form" the VH-limit fallback. The old
  # scalar `method` claimed the SS path for the whole fit even when a group
  # had silently fallen back, which is how the 5.1 fit bias hid.
  channel_source <- vapply(seq_len(n_groups), function(g) {
    members <- group_index == g
    if (!any(members)) return(NA_character_)
    if (all(solver_backed[members])) "solver" else "closed_form"
  }, character(1))
  names(channel_source) <- groups

  list(
    weights = weights,
    pi_recruit = pi_recruit_scaled,
    pi_seed_channel = pi_seed_scaled,
    is_seed = is_seed,
    seed_mass_share = seed_mass_share,
    channel_source = channel_source,
    method = method
  )
}
