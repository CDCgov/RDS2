# The degree-weighted estimators -- successive sampling and its N = Inf limit,
# Volz-Heckathorn -- as the `method = "ss"` branch of rds_estimate().
#
# There USED to be a separate public entry point, ss_estimate(). It was folded
# into rds_estimate(method = ) once three facts lined up: the internal
# architecture was already an estimator switch (every estimate carries
# recipe$estimator and the bootstrap dispatches on it); the package already
# selects estimators by string everywhere else (rds_differential_activity's
# method=, the plots' est_fun=); and the fit-reuse asymmetry that justified the
# split had become an optional `fit` argument, which works identically either
# way. The merge also makes the two families share one preparation pipeline,
# so missing data, subset, degree imputation and tree validation cannot drift
# between them -- they are the same code, not two copies under a treaty.
#
# WHY VH LIVES HERE. The SS fixed point solves K_d prop n_d/pi_d(K); as
# n/N -> 0 the inclusion probability becomes proportional to degree and the
# weight K_d/n_d collapses to 1/d, which is the VH weight exactly. VH is
# therefore the boundary case of this estimator, not a sibling of it, and it
# is selected the way every limit in this package is selected: by
# `population_size` being absent, or `small_fraction = TRUE` when N is known
# but the correction is to be switched off. Representing it as a fit of the
# same SHAPE (see .vh_fit) means the bootstrap, the replicate weights and the
# pooling code need no VH branch.

# The estimator proper, on plain vectors. rds_estimate() resolves columns and
# validates `...` before calling this; rds_bootstrap()'s replicate refit calls
# it directly with a rebuilt fit, so the bootstrap and the point estimate are
# the same code by construction.
#
# `fit` is a prior ss_fixed_point() result (or a .vh_fit()); NULL means build
# one here from the (imputed) degrees. `ss_opts` are pass-through options for
# that internal ss_fixed_point() call, already validated by the shell.
.estimate_ss <- function(outcome, id, recruiter_id, degree = NULL,
                         time = NULL, population_size = NULL,
                         small_fraction = NULL, subset = NULL,
                         weights = TRUE, impute_degree = TRUE,
                         fit = NULL, ss_opts = list()) {
  if (!is.null(population_size)) {
    if (!is.numeric(population_size) || length(population_size) != 1 ||
        is.na(population_size) || population_size <= 0) {
      stop("`population_size` must be a single positive number.", call. = FALSE)
    }
  }

  if (!is.null(fit)) {
    if (!is.list(fit) || is.null(fit$weights) || is.null(fit$degree_value)) {
      stop("`fit` must come from ss_fixed_point(). (For an HCG fit, the estimator is rds_estimate(method = \"hcg\").)",
           call. = FALSE)
    }
    if (length(ss_opts)) {
      stop(sprintf("%s configure ss_fixed_point(), but a `fit` was supplied and is used as given. Set them on the ss_fixed_point() call instead.",
                   paste0("`", names(ss_opts), "`", collapse = ", ")),
           call. = FALSE)
    }
    if (length(fit$weights) != length(outcome)) {
      stop(sprintf("`fit` was built on %d subject(s) but `outcome` has %d. The successive-sampling weights are aligned row-for-row with the degrees ss_fixed_point() was given, so both calls need the same data in the same order.",
                   length(fit$weights), length(outcome)), call. = FALSE)
    }
    # A fit that never saw the seed set weights seeds as successive-sampling
    # draws, which is the pre-conditioning estimator; refusing is cheaper
    # than a silently different estimand (SEED_CONDITIONING_PLAN2.md 4.4).
    if (!isTRUE(fit$recipe$seeds_aware)) {
      stop("`fit` was built without `seeds`: it treats every row, seeds ",
           "included, as a successive-sampling draw. Refit with ",
           "ss_fixed_point(..., seeds = ) marking the seed rows.",
           call. = FALSE)
    }
    # Both supplied: check they describe the same sample rather than silently
    # preferring one -- a mismatch is a plausible number from the wrong
    # weights. Omitted, the fit's own degrees are the degrees.
    if (!is.null(degree)) {
      if (!isTRUE(all.equal(as.numeric(fit$degrees), as.numeric(degree)))) {
        stop("`fit` was built on different degrees from the `degree` supplied here. Pass one or the other, or make them agree -- weighting one sample by another's degree fit produces a plausible number from the wrong weights.",
             call. = FALSE)
      }
    } else {
      degree <- as.numeric(fit$degrees)
    }
    if (!is.null(population_size) && !is.null(fit$population_size) &&
        !isTRUE(all.equal(population_size, fit$population_size))) {
      stop(sprintf("`population_size` is %s but `fit` was built at %s. The successive-sampling weights are a function of N, so the two cannot disagree; drop one.",
                   format(population_size), format(fit$population_size)),
           call. = FALSE)
    }
    if (!is.null(small_fraction)) {
      stop("`small_fraction` selects which fit to BUILD, but a `fit` was supplied and defines the weights as given.",
           call. = FALSE)
    }
  }

  # THE SAME preparation pipeline as method = "hcg": tree validation, missing
  # outcomes and `subset` to the reserved level, within-group-median degree
  # imputation, time imputation. Identical semantics by shared code, not by
  # policy. Differences: no time requirement (this estimator is order-free)
  # and no rare-group pooling (there is no transition matrix to destabilise).
  # For a continuous outcome the imputation groups are the same default
  # quantile bins the HCG path would form; that is `breaks`' only trace here.
  prep <- .rds_prepare(
    outcome, id, recruiter_id, degree, time = time, subset = subset,
    impute_degree = impute_degree, require_time = FALSE,
    transition_combine_rare_groups = FALSE)

  # Everything below runs in the USER's row order: the estimator reads
  # per-degree tallies, not a sequence, so prep's sorting is undone here and
  # `restore` never needs to be applied by anything downstream.
  r <- prep$restore
  deg <- prep$degree[r]
  excl <- prep$excluded[r]
  raw <- prep$raw_outcome[r]
  ids <- prep$id[r]
  rids <- prep$recruiter_id[r]
  tm <- if (identical(prep$time_source, "supplied")) prep$time[r] else NULL
  n <- prep$n

  if (is.null(fit)) {
    vh <- if (is.null(small_fraction)) is.null(population_size) else
      isTRUE(small_fraction)
    # Seeds are conditioned on (SEED_CONDITIONING_PLAN2.md): the finite fit
    # pins them as certainty units (weight 1), the VH limit zeroes them.
    is_seed_u <- !(rids %in% ids)
    fit <- if (vh) {
      .vh_fit(deg, population_size, seeds = is_seed_u)
    } else {
      do.call(ss_fixed_point, c(list(degrees = deg, data = NULL,
                                     population_size = population_size,
                                     seeds = is_seed_u),
                                ss_opts))
    }
  }

  w <- as.numeric(fit$weights)
  # Same denominator rescale as the hcg branch (see .rds_estimate_fit): the
  # design weights of missing-outcome subjects are redistributed over the
  # retained sample; the mass of subset-masked subjects is dropped.
  subset_share <- NULL
  if (any(excl)) {
    masked <- prep$masked[r]
    total <- sum(w)
    masked_mass <- sum(w[masked])
    if (any(masked) && total > 0) subset_share <- 1 - masked_mass / total
    w[excl] <- 0
    retained <- sum(w)
    if (retained > 0) w <- w * ((total - masked_mass) / retained)
  } else {
    w[excl] <- 0
  }
  keep <- !excl
  if (prep$is_continuous) {
    estimate <- wtd_mean(raw[keep], w[keep])
    spread <- c(sd = wtd_sd(raw[keep], w[keep]))
    quantiles <- wtd_quantile(raw[keep], w[keep])
  } else {
    estimate <- wtd_mean(droplevels(factor(raw[keep])), w[keep])
    spread <- NULL
    quantiles <- NULL
  }

  out <- list(
    estimate = estimate,
    outcome_type = if (prep$is_continuous) "continuous" else "categorical",
    sd = spread, quantiles = quantiles,
    weights = w,
    excluded = excl,
    # The reason half of `excluded`: TRUE where the subject was held out by
    # `subset` rather than by a missing outcome. Carried because the
    # bootstrap has to rebuild a generating fit that splits the two the same
    # way this estimate did (see .ss_generator()).
    masked = prep$masked[r],
    ids = ids,
    # Same contract as the hcg branch: the estimand and the degree in the
    # user's row order, with exclusion folded into the VALUE exactly as a
    # replicate carries it (NA for continuous, the reserved level otherwise).
    estimand = .estimand_with_exclusion(raw, excl, prep$is_continuous,
                                        prep$masked[r]),
    degrees = deg,
    subset_share = subset_share,
    n_missing = sum(excl & !prep$masked[r]),
    n = n, n_excluded = sum(excl),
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
    data = data.frame(id = ids, recruiter_id = rids, degree = deg,
                      stringsAsFactors = FALSE),
    times = tm,
    raw_outcome = raw,
    # "vh" and "ss" differ only in how the degree fit was arrived at, so the
    # label is for reporting; every downstream branch keys on "ss".
    recipe = list(estimator = "ss",
                  weights = if (identical(fit$recipe$kind, "vh")) "vh" else "ss",
                  population_size = fit$population_size,
                  ss = fit$recipe)
  )
  if (!isTRUE(weights)) out$weights <- NULL
  class(out) <- c("ss_estimate", "rds_estimate", "list")
  out
}

# The Volz-Heckathorn limit, shaped as an ss_fixed_point() result.
#
# Only the fields anything downstream reads are populated. `population_count`
# and `inclusion` are deliberately absent rather than faked: at N = Inf there
# is no finite population to count and no inclusion probability to report, and
# inventing numbers for them would make a limit look like a fit.
.vh_fit <- function(degrees, population_size = NULL, seeds = NULL) {
  degrees <- as.numeric(degrees)
  w <- vh_weights(degrees, population_size = population_size, seeds = seeds)
  # Mean degree over the degrees the estimator actually inverts: the
  # recruits'. Seeds are conditioned on, not sampled, so their degrees carry
  # no size-bias to undo -- and every other VH-limit path in the package
  # (hcg-dual.R:590, rds-seed-weights.R:101) already computes the recruit
  # harmonic mean, which this previously disagreed with.
  dd <- if (is.null(seeds)) degrees else degrees[!seeds]
  list(
    degree_value = sort(unique(degrees)),
    weights = w,
    degrees = degrees,
    mean_degree = length(dd) / sum(1 / dd),   # the harmonic mean
    population_size = population_size,
    converged = TRUE,
    recipe = list(kind = "vh", population_size = population_size,
                  seeds_aware = !is.null(seeds),
                  n_seeds = if (is.null(seeds)) NA_integer_ else
                    as.integer(sum(seeds)))
  )
}
