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
#' @param fit The HCG fit (from `hcg_small_fraction_estimate` or
#'   `hcg_dual_estimate`). Self-contained: supplies the data it was run
#'   on (`fit$data`), `y_hat` and `mean_degree`, `group_size` (fixes the
#'   population size when present), and -- for fits that used
#'   design-weighted seeds -- `seed_weights`, which switches on the
#'   combined-inclusion construction. Finite-population fits
#'   (`degree_fits` present) use the exact successive-sampling
#'   recruitment channel; small-fraction fits the closed-form PPS limit.
#' @param coverage The assumed frame coverage phi = N_frame / N in
#'   (0, 1]. The shipped assumption is 1 (full coverage); sweeping it
#'   down scales the seeds' TLS inclusion up by 1/phi, shrinking the seed
#'   stratum's weight share. NOTE (measured,
#'   studies/random_seed/weights_out): this sweep is a sensitivity
#'   DIAGNOSTIC -- most frame-coverage bias enters through the fitted
#'   y_hat itself, which weights cannot repair.
#' @return List with `weights` (calibrated so group totals are
#'   `N * y_hat[k]`, or `n * y_hat[k]` shares when the fit has no
#'   population size), the channel components `pi_recruit` and
#'   `pi_seed_channel` (on the N-scaled relative scale when N is absent),
#'   `is_seed`, and `seed_mass_share` -- each group's fraction of weight
#'   mass on the seed stratum (a section 6.4 diagnostic).
hcg_sample_weights <- function(fit, coverage = 1) {
  stopifnot(
    is.list(fit),
    all(c("y_hat", "mean_degree") %in% names(fit)),
    is.numeric(coverage), length(coverage) == 1,
    coverage > 0, coverage <= 1
  )
  if (is.null(fit$data)) {
    stop("fit carries no $data (an older fit?); refit with the current ",
         "estimators, which ship the data on the fit", call. = FALSE)
  }
  subject_id <- fit$data$subject_id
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

  # Recruitment channel, on the N-scaled relative form b_i = N * pi_R_i:
  # PPS: b_i = n_Bk * d_i / (y_hat_k * dbar_k) (the VH-limit successive-
  # sampling inclusion, SEED_WEIGHTS.md section 6.4 Decision 1b). SS: the
  # exact class inclusion at the fitted group population, times N.
  pi_recruit_scaled <- numeric(n)
  for (g in seq_len(n_groups)) {
    members <- which(group_index == g)
    if (!length(members)) next
    if (y_hat[g] <= 0 || mean_degree[g] <= 0) {
      pi_recruit_scaled[members] <- 0
      next
    }
    if (method == "ss") {
      df <- fit$degree_fits[[g]]
      if (!is.null(df) && !is.null(df$degree_value) &&
          all(degree[members] %in% df$degree_value) &&
          n_recruit_by_group[g] > 0) {
        # SEED-DEPLETED pool (b'): the true process draws recruits from
        # the population minus the (observed, conditioned-on) seeds, so
        # subtract the seeds' class occupancy from the fitted table
        # before the SS inclusion. With b' in hand the cross-form
        # combination a + (1 - a) b' below is the exact structure at the
        # exact level (measured in
        # studies/random_seed/weights_out/study_cross_term.R).
        counts <- as.numeric(df$population_count)
        seed_members <- members[is_seed[members]]
        if (length(seed_members)) {
          seed_tab <- table(factor(degree[seed_members],
                                   levels = df$degree_value))
          counts <- pmax(counts - as.numeric(seed_tab), 1e-9)
        }
        incl <- ss_weights(degree[members], df$degree_value, counts,
                           n = n_recruit_by_group[g])
        pi_recruit_scaled[members] <- population_size / incl$weights
        next
      }
    }
    pi_recruit_scaled[members] <- n_recruit_by_group[g] * degree[members] /
      (y_hat[g] * mean_degree[g])
  }

  # Seed channel, from the fit's stored normalized seed weights.
  seed_weights <- fit$seed_weights
  seeded <- !is.null(seed_weights)
  if (seeded) {
    if (length(seed_weights) != n ||
        any(is.na(seed_weights[is_seed])) ||
        any(!is.na(seed_weights[!is_seed]))) {
      stop("fit$seed_weights does not align with the data's seed pattern",
           call. = FALSE)
    }
    w_raw <- as.numeric(seed_weights[is_seed])
    n_seeds <- sum(is_seed)
    # TLS channel, N-scaled: a_s = N * pi_T_s. Hajek: w_tilde expands to
    # coverage * N, so N * pi_T_s = N / w_tilde_s = sum(w) / (coverage *
    # w_s). Recruits: the tier-2 population-average imputation
    # N * pi_T = n_seeds (exact in aggregate under full coverage;
    # independent of `coverage`, whose action is on the seeds' own
    # channel).
    pi_seed_scaled <- numeric(n)
    pi_seed_scaled[is_seed] <- sum(w_raw) / (coverage * w_raw)
    pi_seed_scaled[!is_seed] <- n_seeds
  } else {
    pi_seed_scaled <- numeric(n)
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

  list(
    weights = weights,
    pi_recruit = pi_recruit_scaled,
    pi_seed_channel = pi_seed_scaled,
    is_seed = is_seed,
    seed_mass_share = seed_mass_share,
    method = method,
    coverage = coverage
  )
}
