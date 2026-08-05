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
                         fit = NULL, ss_opts = list(),
                         seed_weights = NULL, seed_design = NULL) {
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
    # Seeds are conditioned on by default (SEED_CONDITIONING_PLAN2.md): the
    # finite fit pins them as certainty units (weight 1), the VH limit
    # zeroes them. With seed_weights or a declared seed_design they are
    # instead treated as the probability sample they were, by the same
    # joint solver -- there is no separate seeded estimator, only this one
    # at a non-degenerate pi_T. The seed set comes from the tree, so no
    # seed indicator argument is needed.
    is_seed_u <- !(rids %in% ids)
    # NO permutation: `deg`, `ids` and `rids` are indexed by prep$restore, so
    # they are already back in the CALLER's row order, and seed_weights
    # arrives in that order too. (The HCG path is the mirror image -- there
    # the data is left in recruitment order and the weights are sorted to
    # match, rds-estimate.R. Getting this backwards moves an estimate
    # silently; that is what happened when seed_weights first rode in
    # through `...` unsorted.) Asserted rather than assumed:
    sw_u <- seed_weights
    if (!is.null(sw_u)) {
      if (length(sw_u) != length(deg)) {
        stop(sprintf("`seed_weights` must have one entry per subject (%d), not %d.",
                     length(deg), length(sw_u)), call. = FALSE)
      }
      if (!identical(which(!is.na(sw_u)), which(is_seed_u))) {
        stop("`seed_weights` must be non-NA at exactly the seed rows (the ",
             "subjects whose recruiter is not itself in the sample) and NA ",
             "everywhere else. Its NA pattern does not match the ",
             "recruitment tree.", call. = FALSE)
      }
    }
    fit <- if (vh) {
      .vh_fit(deg, population_size, seeds = is_seed_u,
              seed_weights = sw_u, seed_design = seed_design)
    } else {
      do.call(ss_fixed_point, c(list(degrees = deg, data = NULL,
                                     population_size = population_size,
                                     seeds = is_seed_u,
                                     seed_weights = sw_u,
                                     seed_design = seed_design),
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
.vh_fit <- function(degrees, population_size = NULL, seeds = NULL,
                    seed_weights = NULL, seed_design = NULL) {
  degrees <- as.numeric(degrees)
  n <- length(degrees)
  seed_design <- .check_seed_design(seed_design, seed_weights)
  if (!is.null(seeds)) {
    # No N here by construction, so "ppd" always resolves to 1/degree; the
    # successive-sampling refinement is undefined in this limit.
    seed_weights <- .seed_weights_from_design(seed_weights, degrees, seeds,
                                              seed_design, NULL)
  } else if (.seed_design_is_weighted(seed_design)) {
    stop("seed_design = \"", seed_design, "\" needs `seeds` to say which ",
         "rows are seeds.", call. = FALSE)
  }
  if (!is.null(seeds) && !is.null(seed_weights)) {
    # The same contract ss_fixed_point() enforces. .estimate_ss checks the
    # pattern against the tree before calling here, but this function is
    # also the bootstrap's refit path, where the weights column rides in on
    # a generated replicate -- misalignment must be loud, not a silently
    # different estimate.
    if (length(seed_weights) != n ||
        any(is.na(seed_weights[seeds])) ||
        any(!is.na(seed_weights[!seeds]))) {
      stop("`seed_weights` must have one entry per degree: a positive weight ",
           "on every seed row and NA on every non-seed row", call. = FALSE)
    }
    w_chk <- as.numeric(seed_weights[seeds])
    if (!all(is.finite(w_chk)) || any(w_chk <= 0)) {
      stop("seed weights must be positive and finite", call. = FALSE)
    }
  }
  # Mean degree over the degrees the estimator actually inverts: the
  # recruits'. Seeds are conditioned on, not sampled, so their degrees carry
  # no size-bias to undo -- and every other VH-limit path in the package
  # (hcg-dual.R:590) already computes the recruit harmonic mean, which this
  # previously disagreed with. Under VH this is also the estimate of the
  # POPULATION mean degree, which the "ppd" imputation below needs.
  dd <- if (is.null(seeds)) degrees else degrees[!seeds]
  mean_degree <- length(dd) / sum(1 / dd)

  pi_recruit_scaled <- NULL
  pi_seed_scaled <- NULL
  if (is.null(seed_weights)) {
    w <- vh_weights(degrees, population_size = population_size, seeds = seeds)
  } else {
    # SEEDED VH: the N -> Inf limit of the joint dual-frame solver, not a
    # parallel formula. Channels are N-scaled (N * pi) so they stay finite
    # as N grows; the cross term pi_T * pi_R is O(1/N) against them and
    # vanishes, which is why this is a sum rather than (C1)'s combination.
    #
    # dbar IS A FIXED POINT HERE, not a plug-in. The mean degree is the
    # Hajek mean of the sampled degrees under the very weights it
    # determines. Unseeded that system has a closed form -- w propto 1/d
    # gives dbar = n / sum(1/d), the recruit harmonic mean -- which is why
    # every unseeded path can just plug it in. With a seed channel the
    # weights are no longer proportional to 1/d and the closed form is
    # gone. Plugging the harmonic mean in anyway is what the retired
    # rds_weights.default did, and measured against the solver at
    # N = 1e7 it left a degree-CORRELATED tilt (weight ratio 0.988 to
    # 1.009, correlation with degree 0.89) because the solver's own dbar
    # was 12.02 against the plug-in's 11.13. Solving it removes that.
    n_seeds <- sum(seeds)
    n_recruit <- n - n_seeds
    w_raw <- as.numeric(seed_weights[seeds])
    seed_hajek <- sum(w_raw) / w_raw
    channels <- function(dbar) {
      a <- numeric(n)
      # Seeds: Hajek on their own design weights, free of dbar. Recruits:
      # the imputed channel shaped by the declared design (E2) -- flat
      # under "srs", degree-proportional under "ppd" where N pi_T =
      # n_s d / dbar, which is why "ppd" needs the fixed point too.
      a[seeds] <- seed_hajek
      a[!seeds] <- if (identical(seed_design, "ppd")) {
        n_seeds * degrees[!seeds] / dbar
      } else {
        n_seeds
      }
      b <- n_recruit * degrees / dbar
      list(a = a, b = b, w = ifelse(a + b > 0, 1 / (a + b), 0))
    }
    for (it in seq_len(100L)) {
      ch <- channels(mean_degree)
      upd <- sum(degrees * ch$w) / sum(ch$w)
      if (abs(upd - mean_degree) < 1e-10 * max(1, mean_degree)) {
        mean_degree <- upd
        break
      }
      mean_degree <- upd
    }
    ch <- channels(mean_degree)
    pi_seed_scaled <- ch$a
    pi_recruit_scaled <- ch$b
    w <- ch$w
    total <- if (is.null(population_size)) n else as.numeric(population_size)
    w <- w * total / sum(w)
  }
  list(
    degree_value = sort(unique(degrees)),
    weights = w,
    degrees = degrees,
    mean_degree = mean_degree,
    pi_recruit = pi_recruit_scaled,
    pi_seed_channel = pi_seed_scaled,
    # As resolved (generated from a declared design when not supplied); the
    # bootstrap generator reads it off the fit, mirroring ss_fixed_point().
    seed_weights = seed_weights,
    population_size = population_size,
    converged = TRUE,
    recipe = list(kind = "vh", population_size = population_size,
                  seeds_aware = !is.null(seeds),
                  seeds_conditioned = !is.null(seeds) && is.null(seed_weights),
                  seeded = !is.null(seed_weights),
                  seed_design = if (!.seed_design_is_weighted(seed_design)) NULL else
                    seed_design,
                  n_seeds = if (is.null(seeds)) NA_integer_ else
                    as.integer(sum(seeds)))
  )
}
