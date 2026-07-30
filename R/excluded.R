# Missing outcomes and subsetting.
#
# Ported from RDS/R/excluded-level.R, whose design is the right one: rather
# than dropping rows with a missing outcome -- which orphans their recruits and
# truncates the recruitment chains the estimator reads -- excluded subjects are
# recoded into a reserved factor level. They keep their degree and their place
# in the tree, get their own row and column of theta, and are removed only at
# the output boundary, where the remaining proportions are renormalised.
#
# "Excluded" means missing outcome OR outside a `subset` expression; the two
# are the same mechanism.
#
# The reserved level is always located BY NAME, never by position.
#
# Differences from RDS: `.drop_excluded()` is actually used here. In RDS it is
# defined (excluded-level.R:76) and never called -- all six strip sites are
# hand-inlined, which is how they drifted apart.

.rds_excluded <- "~~~excluded~~~"

# TRUE where a subject is excluded.
.excluded_mask <- function(outcome, subset = NULL) {
  m <- is.na(outcome) | as.character(outcome) %in% .rds_excluded
  if (!is.null(subset)) {
    if (length(subset) != length(outcome)) {
      stop(sprintf("`subset` has length %d but there are %d subjects",
                   length(subset), length(outcome)), call. = FALSE)
    }
    m <- m | !(subset %in% TRUE)      # NA in subset excludes
  }
  m
}

# Recode masked subjects into the reserved level, appended last. Returns the
# input unchanged when nothing is masked, so complete-data analyses are
# bit-identical to not having this machinery at all.
.mint_excluded <- function(outcome, mask) {
  if (!any(mask)) return(outcome)
  x <- as.character(outcome)
  x[mask] <- .rds_excluded
  lev <- if (is.factor(outcome)) {
    levels(outcome)[levels(outcome) %in% x[!mask] & levels(outcome) != .rds_excluded]
  } else {
    sort(unique(x[!mask]))
  }
  factor(x, levels = c(lev, .rds_excluded))
}

# Keep the observed levels in their declared order, reserved level last.
#
# The order is NOT alphabetised: a factor's level order is information (a
# cascade runs HIV- -> undiagnosed -> ... -> suppressed), and it carries
# through to every reported estimate. .mint_excluded() preserves it for
# factors and sorts unique values for characters, which have no declared
# order; .cut_excluded() produces bins in numeric order, which alphabetising
# would scramble ("[13,86]" sorts before "[6,13)"). This helper only enforces
# the one invariant output relies on: the reserved level, when present, sits
# last. Everything downstream matches levels by NAME, never by position.
.excluded_last <- function(f) {
  lev <- levels(f)
  obs <- lev[lev != .rds_excluded]
  factor(f, levels = if (.rds_excluded %in% lev) c(obs, .rds_excluded) else obs)
}

# Drop the reserved entry from a named vector, renormalising a proportion.
.drop_excluded <- function(est, renormalize = TRUE) {
  if (is.null(names(est))) return(est)
  keep <- names(est) != .rds_excluded
  if (all(keep)) return(est)
  e <- est[keep]
  if (renormalize && isTRUE(sum(e) > 0)) e <- e / sum(e)
  e
}

# Quantile binning for a continuous outcome. Replaces Hmisc::cut2, which is
# RDS's only Hmisc call site (RDS/R/utils.R:70-76), with base quantile + cut,
# keeping the "<= g distinct values means it is already categorical"
# short-circuit.
.cut_quantile <- function(x, breaks) {
  u <- unique(x[!is.na(x)])
  if (length(u) <= breaks) return(factor(x))
  q <- unique(stats::quantile(x, seq(0, 1, length.out = breaks + 1), na.rm = TRUE))
  if (length(q) < 2) return(factor(x))
  cut(x, q, include.lowest = TRUE)
}

# Bin a continuous outcome using ONLY retained values for the breakpoints, so
# excluded subjects cannot shift the cut points, then recode them to the
# reserved level.
.cut_excluded <- function(x, breaks, mask) {
  if (!any(mask)) return(.cut_quantile(x, breaks))
  f <- rep(NA_character_, length(x))
  cf <- .cut_quantile(x[!mask], breaks)
  f[!mask] <- as.character(cf)
  f[mask] <- .rds_excluded
  factor(f, levels = c(levels(cf), .rds_excluded))
}

# The estimand with exclusion folded into the VALUE rather than kept in a
# parallel logical vector: NA for a continuous outcome, the reserved level for
# a categorical one.
#
# This is the form a bootstrap replicate carries, so both estimation entry
# points record it in this shape. Two things then need no special case: the
# refit on a replicate re-derives exclusion by the ordinary missing-outcome
# rule, and rds_replicate_weights() can match a replicate unit to an original
# respondent on (value, degree) with excluded units matching each other.
.estimand_with_exclusion <- function(outcome, mask, is_continuous) {
  if (is_continuous) {
    outcome[mask] <- NA
    outcome
  } else {
    .excluded_last(.mint_excluded(factor(outcome), mask))
  }
}

# Engine-side guard: the estimators are only ever handed complete outcomes.
.assert_complete_outcome <- function(outcome) {
  if (anyNA(outcome)) {
    stop("missing outcome values reached an estimation engine. Missing-data handling belongs to rds_estimate(); the kernels require complete data.",
         call. = FALSE)
  }
  invisible(TRUE)
}

# --- pooling rare groups for the transition fit -----------------------------

.rds_pooled <- "~~~pooled rare groups~~~"

# Combine groups below `limit` into a single bucket FOR FITTING ONLY. The
# original groups are what gets reported; see rds_estimate(), which derives
# every reported quantity from the per-subject weights rather than from the
# fitted y_hat, so un-pooling needs no special case.
#
# Why this exists: a k x k transition matrix estimated on thin groups is a
# large variance liability and an occasional pathological cost. Measured on
# rdsmadrona at n = 300 with a grouping independent of the trait (so any
# inflation is pure waste), 40 groups against the degree-only estimator:
#   design effect 15.9x, mean fit 0.833s, p90 3.4s, 23 outer iterations
# and with rare groups pooled:
#   design effect  3.1x, mean fit 0.025s, p90 0.03s, 4 outer iterations
# The iteration drop is the mechanism: pooling removes the structurally
# degenerate groups that push block A into multistart and out to its cap.
#
# Three guards, because pooling trades a semantic cost for a statistical one:
#   * `min_groups` -- do not touch a variable with few levels. A test coded
#     negative / positive / indeterminate must never have positive and
#     indeterminate merged just because both are rare in a low-prevalence
#     sample; there the individual levels ARE the question.
#   * at least two rare groups -- pooling one group with itself is a no-op.
#   * the reserved missing-data level is never a candidate. It has a specific
#     job holding the recruitment tree together and is stripped at the output
#     boundary.
.pool_rare_groups <- function(group, limit = 10, min_groups = 5,
                              enabled = TRUE) {
  none <- list(group = group, pooled = character(0), n_pooled = 0L)
  if (!enabled || is.null(limit) || limit <= 1) return(none)
  lev <- setdiff(levels(group), .rds_excluded)
  if (length(lev) < min_groups) return(none)
  cnt <- table(group)[lev]
  rare <- names(cnt)[cnt < limit]
  if (length(rare) < 2) return(none)
  x <- as.character(group)
  hit <- x %in% rare
  x[hit] <- .rds_pooled
  keep_lev <- c(setdiff(lev, rare), .rds_pooled)
  if (.rds_excluded %in% levels(group)) keep_lev <- c(keep_lev, .rds_excluded)
  list(group = factor(x, levels = keep_lev), pooled = rare,
       n_pooled = sum(hit))
}
