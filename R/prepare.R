# The preparation layer.
#
# Everything that makes real survey data usable by the kernels lives here:
# validation, missing-data handling, continuous binning, time imputation, and
# the ordering the finite-population estimator depends on. The kernels below
# keep their strict contract (complete data, positive degrees, recruitment
# order); this layer is what lets a user not have to satisfy it by hand.
#
# .rds_prepare() returns prepared vectors plus `restore`, the inverse
# permutation. Every per-subject value handed back to the user goes through
# it, so results come back aligned to the rows that were passed in.

# --- degree ----------------------------------------------------------------

# Within-group median imputation for missing degree (RDS/R/excluded-level.R:102).
# A degree of zero is NOT treated as missing: see .check_degree().
.impute_degree <- function(degree, outcome) {
  miss <- is.na(degree)
  if (!any(miss)) return(degree)
  warning(sprintf("%d of %d subject(s) are missing degree; imputing the within-group median.",
                  sum(miss), length(degree)), call. = FALSE)
  overall <- stats::median(degree, na.rm = TRUE)
  for (l in unique(outcome[!is.na(outcome)])) {
    grp <- !is.na(outcome) & outcome == l
    if (any(grp & miss)) {
      m <- stats::median(degree[grp], na.rm = TRUE)
      degree[grp & miss] <- if (is.na(m)) overall else m
    }
  }
  degree[is.na(degree)] <- overall
  degree
}

.check_degree <- function(degree, id, recruiter_id) {
  if (!is.numeric(degree)) {
    stop(sprintf("`degree` must be numeric, not %s. If it was read in as text, convert it explicitly with as.numeric().",
                 class(degree)[1]), call. = FALSE)
  }
  if (all(is.na(degree))) {
    stop("`degree` is missing for every subject; there is nothing to impute from.",
         call. = FALSE)
  }
  zero <- which(degree %in% 0)
  if (length(zero)) {
    stop(sprintf(
      "%d of %d subjects report degree 0 (row%s %s). Someone who was recruited has at least one network member, so this is a contradiction rather than a missing value -- it almost always means the network-size question did not count recruiters. Consider `degree + 1`, or condition_degree() to floor each degree at its observed recruitment-tree degree.",
      length(zero), length(degree), if (length(zero) > 1) "s" else "",
      .row_list(zero)), call. = FALSE)
  }
  neg <- which(degree < 0)
  if (length(neg)) {
    stop(sprintf("%d subject(s) report a negative degree (row%s %s)",
                 length(neg), if (length(neg) > 1) "s" else "", .row_list(neg)),
         call. = FALSE)
  }
  if (any(!is.finite(degree) & !is.na(degree))) {
    stop("degree contains non-finite values", call. = FALSE)
  }
  invisible(TRUE)
}

# --- time ------------------------------------------------------------------

# Fill missing recruitment times from the tree, then repair violations.
#
#   1. downward pass: a subject with a resolved recruiter takes the
#      recruiter's time;
#   2. upward pass:   a subject still missing but with timed recruits takes
#      the earliest of them;
#   3. anything still missing (an isolated seed) takes the median;
#   4. repair: a downward pass enforcing time >= recruiter's time.
#
# Ties are left exactly equal rather than nudged by an epsilon: the sort key
# breaks them by wave, which is both exact and free of the numerical
# fragility an arbitrary epsilon introduces. This generalises RDS's
# make.valid.recruitment.time (RDS/R/rds.data.frame.R:386), which handles only
# the recruiter-inherit case and gives seeds the global minimum.
.impute_time <- function(time, id, recruiter_id, wave) {
  n <- length(id)
  parent <- .parent_index(id, recruiter_id)
  miss0 <- is.na(time)
  if (all(miss0)) {
    stop("time is missing for every subject", call. = FALSE)
  }

  # 1. downward, in wave order so parents resolve before children
  for (w in sort(unique(wave))) {
    at <- which(wave == w & is.na(time) & !is.na(parent))
    if (length(at)) time[at] <- time[parent[at]]
  }
  # 2. upward from recruits
  still <- which(is.na(time))
  if (length(still)) {
    kids_min <- rep(NA_real_, n)
    ok <- !is.na(parent) & !is.na(time)
    if (any(ok)) {
      agg <- tapply(as.numeric(time)[ok], parent[ok], min)
      kids_min[as.integer(names(agg))] <- agg
    }
    take <- still[!is.na(kids_min[still])]
    if (length(take)) time[take] <- kids_min[take]
  }
  # 3. isolated
  if (anyNA(time)) time[is.na(time)] <- stats::median(time, na.rm = TRUE)

  # 4. repair, downward. Counted and reported: moving a subject forward changes
  # the order the estimator reads, and therefore the answer, so it must not
  # happen silently. Each subject sits in exactly one wave, so this counts
  # subjects moved.
  n_repaired <- 0L
  for (w in sort(unique(wave))) {
    at <- which(wave == w & !is.na(parent))
    if (length(at)) {
      fixed <- pmax(time[at], time[parent[at]])
      n_repaired <- n_repaired + sum(fixed != time[at])
      time[at] <- fixed
    }
  }
  if (n_repaired) {
    warning(sprintf("%d subject(s) had a recruitment time earlier than the recruiter who enrolled them; moved forward to the recruiter's time so the sample has a well-defined order. rds_validate_tree(id, recruiter_id, time) names the rows.",
                    n_repaired), call. = FALSE)
  }
  if (any(miss0)) {
    warning(sprintf("%d of %d subject(s) are missing a recruitment time; imputed from the recruitment tree.",
                    sum(miss0), n), call. = FALSE)
  }
  time
}

# --- ordering --------------------------------------------------------------

# TRUE when every subject's recruiter precedes them.
.parent_precedes <- function(id, recruiter_id) {
  p <- .parent_index(id, recruiter_id)
  all(is.na(p) | p < seq_along(id))
}

# The canonical order: time, then wave, then id.
#
# The wave tiebreak is load-bearing, not decorative. On rdstime 484 of 511
# timestamps are tied (times recorded to the minute) and order(time) ALONE
# leaves children above parents; order(time, wave) fixes it. The id tiebreak
# makes the result invariant to the row order of the input, so a permuted copy
# of the same data produces bit-identical output.
.rds_order <- function(time, wave, id) {
  order(time, wave, as.character(id))
}

# --- the outcome ------------------------------------------------------------

# Everything that turns a user's outcome column into something an estimator
# can fit: what counts as excluded, what the estimand is, how a continuous
# variable becomes groups, and which groups are too thin to fit on.
#
# Separate from .rds_prepare() because it has a second caller: the plots'
# fast VH sweep (.sweep_estimator), which needs the mask and the
# declared-type rule but no tree work. Both estimation methods reach it
# through .rds_prepare(), so missing data and `subset` mean the same thing
# under method = "hcg" and method = "ss" by shared code, not by vigilance --
# the inconsistency being unpicked from RDS is exactly this (three different
# missing-degree rules there, and which one fires depends on which function
# you called).
#
# `groups = FALSE` skips binning and pooling, which the successive-sampling
# estimator has no use for: its weights are a function of degree alone, so it
# never forms outcome groups and has no transition matrix for thin groups to
# destabilise. The parts that must not drift -- the mask, the declared-type
# rule, the too-few-observations guards -- are shared unconditionally.
.prepare_outcome <- function(outcome, subset = NULL, breaks = 2,
                             groups = TRUE,
                             transition_combine_rare_groups = TRUE,
                             transition_rare_group_count_limit = 10,
                             transition_pooling_min_groups = 5) {
  # Checked whether or not the outcome turns out to be continuous: `breaks`
  # is silently unused on the categorical branch, so a malformed value would
  # otherwise be reported for one outcome type and ignored for another.
  .check_breaks(breaks)
  mask <- .excluded_mask(outcome, subset)
  # Partition the mask by REASON. A subject held out by `subset` is MASKED:
  # they are not in the estimand's denominator, and their population mass
  # should not be. A subject with a missing outcome is MISSING: they belong
  # to the denominator, their outcome just was not observed, so their mass is
  # redistributed over the retained groups (the same reading the renormalised
  # proportions assert). When both apply, masked wins: subset membership is a
  # statement about the denominator, missingness is not.
  #
  # The reason then travels in the VALUE, as a second reserved level, so the
  # fitted groups carry it and a bootstrap replicate inherits it from the
  # group it was drawn into.
  masked <- .masked_mask(outcome, subset) & mask

  # The estimand is decided by the DECLARED TYPE of the outcome and nothing
  # else. Numeric means a weighted mean; factor or character means
  # proportions. Use factor() to force categorical treatment of a numeric.
  #
  # It is tempting to also look at the number of distinct values, so that a
  # 0/1 indicator reports "prevalence" rather than a "weighted mean" of 0.19.
  # Do not: that makes the estimand depend on the DATA rather than on the
  # call. A 1-7 Likert item reports a mean, but a `subset` that happens to
  # leave only {5, 7} would silently switch it to "the proportion scoring 7"
  # -- the same variable, the same call, a different quantity, and no
  # indication that anything changed. Whether the outcome is numeric is under
  # the user's control; how many distinct values survive a subset is not.
  #
  # (For a 0/1 numeric the weighted mean IS the prevalence of 1, so nothing is
  # lost by the plainer rule -- only a label.)
  #
  # Note this is independent of .cut_quantile()'s short-circuit, which may
  # form the fitting groups from the distinct values rather than from quantile
  # cuts. That affects how the weights are fitted, never which quantity is
  # reported.
  is_continuous <- is.numeric(outcome) && !is.factor(outcome)

  n_keep <- sum(!mask)
  if (n_keep == 0) {
    stop("no subjects remain after removing missing outcomes and applying `subset`; there is nothing to estimate.",
         call. = FALSE)
  }
  if (n_keep < 3) {
    stop(sprintf("only %d subject(s) remain after removing missing outcomes and applying `subset`; that is too few to estimate anything.",
                 n_keep), call. = FALSE)
  }

  if (!groups) {
    return(list(raw_outcome = outcome, group = NULL, fit_group = NULL,
                pooled_groups = character(0), mask = mask, masked = masked,
                is_continuous = is_continuous))
  }

  if (is_continuous) {
    group <- .cut_excluded(outcome, breaks, mask, masked)
  } else {
    group <- .mint_excluded(factor(outcome), mask, masked)
  }
  group <- .excluded_last(group)

  # Groups used for FITTING may pool the rare ones; `group` stays as reported.
  pool <- .pool_rare_groups(group, limit = transition_rare_group_count_limit,
                            min_groups = transition_pooling_min_groups,
                            enabled = transition_combine_rare_groups)
  if (length(pool$pooled)) {
    message(sprintf("Combining %d group(s) with fewer than %d subject(s) into one group for the transition fit (%d subjects: %s). This affects only how the model is fitted -- the original groups are what is reported. Set transition_combine_rare_groups = FALSE to disable.",
                    length(pool$pooled), transition_rare_group_count_limit,
                    pool$n_pooled, paste(utils::head(pool$pooled, 8),
                                         collapse = ", ")))
  }
  list(raw_outcome = outcome, group = group, fit_group = pool$group,
       pooled_groups = pool$pooled, mask = mask, masked = masked,
       is_continuous = is_continuous)
}

# --- the prepare step -------------------------------------------------------

.rds_prepare <- function(outcome, id, recruiter_id, degree, time = NULL,
                         subset = NULL, breaks = 2,
                         impute_degree = TRUE, sort = TRUE,
                         require_time = TRUE,
                         transition_combine_rare_groups = TRUE,
                         transition_rare_group_count_limit = 10,
                         transition_pooling_min_groups = 5) {
  n <- length(id)
  lens <- c(outcome = length(outcome), recruiter_id = length(recruiter_id),
            degree = length(degree))
  if (any(lens != n)) {
    bad <- names(lens)[lens != n]
    stop(sprintf("length mismatch: id has %d element(s) but %s", n,
                 paste(sprintf("%s has %d", bad, lens[bad]), collapse = ", ")),
         call. = FALSE)
  }
  .validate_tree(id, recruiter_id)
  .check_degree(degree, id, recruiter_id)

  wave <- .tree_wave(id, recruiter_id)

  # outcome: continuous -> bins; missing/subset -> reserved level. Shared with
  # the method = "ss" branch so the two cannot diverge -- see
  # .prepare_outcome().
  po <- .prepare_outcome(
    outcome, subset = subset, breaks = breaks, groups = TRUE,
    transition_combine_rare_groups = transition_combine_rare_groups,
    transition_rare_group_count_limit = transition_rare_group_count_limit,
    transition_pooling_min_groups = transition_pooling_min_groups)
  raw_outcome <- po$raw_outcome
  mask <- po$mask
  is_continuous <- po$is_continuous
  group <- po$group
  fit_group <- po$fit_group

  if (impute_degree) degree <- .impute_degree(degree, fit_group)
  if (anyNA(degree)) stop("degree is still missing after imputation", call. = FALSE)

  # time
  #
  # WAVE IS NEVER SUBSTITUTED FOR TIME. Wave is topological depth and time is
  # elapsed recruitment; quietly using the first where the second was meant
  # produces a different number under the same call, which is the failure mode
  # this package exists to remove. So when `time` is absent there are exactly
  # two outcomes, and which one applies is a property of the ESTIMATOR:
  #
  #   * the finite-population estimator reads the sample as a sequence (its
  #     depletion prefix-scan), so it needs to know what defines that
  #     sequence -- absent time is an error;
  #   * the small-fraction estimator is order-free (tallies and harmonic
  #     means, no sequence anywhere), so it neither needs nor gets a time, and
  #     `time_source` stays NULL rather than naming a substitute.
  #
  # The rows are still SORTED in the order-free case -- by (wave, id), which
  # is a deterministic topological order -- because the bootstrap walks the
  # tree and needs recruiters before recruits. That is an ordering of
  # convenience, not a claim about when anyone was interviewed, and nothing
  # downstream reads it as one.
  if (is.null(time)) {
    if (require_time) {
      stop("`time` is required here: the finite-population estimator reads the sample as a sequence, so it needs to know what defines that order. Wave is NOT substituted -- it is topological depth, not elapsed time, and using it silently would change the estimate without saying so. Pass the recruitment time; if the rows are already in recruitment order, say so with time = seq_along(id). (No time is needed when population_size is NULL or small_fraction = TRUE, since that estimator is order-free.)",
           call. = FALSE)
    }
    time_source <- NULL
    ord <- if (sort) order(wave, as.character(id)) else seq_len(n)
  } else {
    if (length(time) != n) {
      stop(sprintf("time has %d element(s) but there are %d subjects",
                   length(time), n), call. = FALSE)
    }
    .check_time_class(time)
    time <- .impute_time(time, id, recruiter_id, wave)
    time_source <- "supplied"
    ord <- if (sort) .rds_order(time, wave, id) else seq_len(n)
  }
  restore <- order(ord)

  out <- list(
    outcome = fit_group[ord], reported_group = group[ord],
    raw_outcome = raw_outcome[ord], pooled_groups = po$pooled_groups,
    id = as.character(id)[ord], recruiter_id = as.character(recruiter_id)[ord],
    degree = degree[ord], time = if (is.null(time)) NULL else time[ord],
    wave = wave[ord],
    excluded = mask[ord], masked = po$masked[ord],
    is_continuous = is_continuous,
    time_source = time_source, order = ord, restore = restore, n = n
  )
  if (!.parent_precedes(out$id, out$recruiter_id)) {
    stop("after ordering, some subjects still precede their recruiter. This means the recruitment times are inconsistent with the tree in a way the wave tiebreak cannot repair.",
         call. = FALSE)
  }
  out
}

# --- the kernel-side ordering contract --------------------------------------

# Assert that rows are in recruitment order. Called by the finite-population
# estimator, whose depletion prefix-scan (R/hcg-dual.R) reads the sample as a
# sequence: a wrong order there does not error, it silently returns a
# wrong-but-finite answer. That is the failure this exists to convert into a
# loud one.
#
# BOTH invariants are checked, because neither implies the other. Time
# sortedness alone is not enough: on rdstime 484 of 511 timestamps are tied, so
# a pure time sort happily passes is.unsorted() while leaving recruits above
# their recruiters. Parent-before-child alone is not enough either, since many
# topologically valid orders are temporally wrong.
#
# The cost is negligible. Both passes are O(n) and vectorised, and the
# finite-population estimator already computes match(recruiter_id, subject_id)
# for its own purposes, so the incremental work is a comparison. Measured at
# n = 1e5: 11 ms including a fresh match().
.assert_recruitment_order <- function(time, id, recruiter_id,
                                      fn = "this estimator") {
  if (anyNA(time)) {
    stop(sprintf("%s: `time` has %d missing value(s). Sortedness is undefined with missing times; impute them first, or use rds_estimate(), which imputes from the recruitment tree.",
                 fn, sum(is.na(time))), call. = FALSE)
  }
  if (is.unsorted(time)) {
    stop(sprintf("%s: rows are not in recruitment order -- `time` is not non-decreasing. Sort by order(time, wave, id), NOT by order(time) alone: with tied times a plain time sort can still leave recruits above their recruiters. rds_estimate() does this for you and restores your original row order afterwards.",
                 fn), call. = FALSE)
    }
  if (!.parent_precedes(id, recruiter_id)) {
    p <- .parent_index(id, recruiter_id)
    bad <- which(!is.na(p) & p >= seq_along(id))
    stop(sprintf("%s: rows are not in recruitment order -- %d subject(s) appear before their recruiter (row%s %s). `time` is sorted, so this is a tie-ordering problem: sort by order(time, wave, id) rather than order(time). rds_estimate() does this for you.",
                 fn, length(bad), if (length(bad) > 1) "s" else "",
                 .row_list(bad)), call. = FALSE)
  }
  invisible(TRUE)
}
