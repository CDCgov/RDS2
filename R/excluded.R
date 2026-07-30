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

# Two reserved levels, because exclusion has two REASONS and they are handled
# differently downstream. A subject held out by `subset` is not in the
# estimand's denominator; a subject whose outcome is missing is, and their
# fitted mass is redistributed over the retained groups. Keeping the reason in
# the VALUE (and so in the fitted group) rather than in a parallel vector is
# what lets a bootstrap replicate inherit it: the replicate draws a group, and
# the group says which kind of exclusion it is.
.rds_excluded <- "~~~excluded~~~"
.rds_excluded_subset <- "~~~excluded subset~~~"
.rds_reserved <- c(.rds_excluded, .rds_excluded_subset)

# TRUE where a subject is excluded.
.excluded_mask <- function(outcome, subset = NULL) {
  m <- is.na(outcome) | as.character(outcome) %in% .rds_reserved
  if (!is.null(subset)) {
    if (length(subset) != length(outcome)) {
      stop(sprintf("`subset` has length %d but there are %d subjects",
                   length(subset), length(outcome)), call. = FALSE)
    }
    m <- m | !(subset %in% TRUE)      # NA in subset excludes
  }
  m
}

# TRUE where a subject is excluded BECAUSE OF `subset` rather than because
# their outcome is missing. Read from the value as well as from `subset`, so a
# bootstrap replicate carrying the reserved subset level is recognised even
# when no `subset` expression is in play.
.masked_mask <- function(outcome, subset = NULL) {
  m <- as.character(outcome) %in% .rds_excluded_subset
  if (!is.null(subset)) m <- m | !(subset %in% TRUE)
  m
}

# Recode masked subjects into the reserved level, appended last. Returns the
# input unchanged when nothing is masked, so complete-data analyses are
# bit-identical to not having this machinery at all.
.mint_excluded <- function(outcome, mask, masked = NULL) {
  if (!any(mask)) return(outcome)
  if (is.null(masked)) masked <- rep(FALSE, length(mask))
  x <- as.character(outcome)
  x[mask & !masked] <- .rds_excluded
  x[mask & masked] <- .rds_excluded_subset
  lev <- if (is.factor(outcome)) {
    levels(outcome)[levels(outcome) %in% x[!mask] &
                    !(levels(outcome) %in% .rds_reserved)]
  } else {
    sort(unique(x[!mask]))
  }
  factor(x, levels = c(lev, intersect(.rds_reserved, x[mask])))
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
  obs <- lev[!(lev %in% .rds_reserved)]
  factor(f, levels = c(obs, intersect(.rds_reserved, lev)))
}

# Drop the reserved entry from a named vector, renormalising a proportion.
.drop_excluded <- function(est, renormalize = TRUE) {
  if (is.null(names(est))) return(est)
  keep <- !(names(est) %in% .rds_reserved)
  if (all(keep)) return(est)
  e <- est[keep]
  if (renormalize && isTRUE(sum(e) > 0)) e <- e / sum(e)
  e
}

# `breaks` reaches .cut_quantile as a bin count, where anything below 2 makes
# the binning meaningless rather than merely coarse -- and does so silently,
# because seq(0, 1, length.out = breaks + 1) degenerates instead of failing.
# Left unchecked, `breaks = 0` and `breaks = -1` fall through to factor(x) and
# fit one group per distinct value, `breaks = 1` fits a single group, and
# `breaks = NA` surfaces as "missing value where TRUE/FALSE needed" from the
# short-circuit below. Checked here so the message names the argument.
.check_breaks <- function(breaks) {
  ok <- length(breaks) == 1L && is.numeric(breaks) && !is.na(breaks) &&
    is.finite(breaks) && breaks == round(breaks) && breaks >= 2
  if (!ok) {
    stop(sprintf("`breaks` must be a single whole number >= 2; got %s. It is the number of quantile bins a continuous outcome is cut into, and fewer than two bins leaves nothing to compare.",
                 paste(deparse(breaks), collapse = "")), call. = FALSE)
  }
  invisible(breaks)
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
.cut_excluded <- function(x, breaks, mask, masked = NULL) {
  if (!any(mask)) return(.cut_quantile(x, breaks))
  if (is.null(masked)) masked <- rep(FALSE, length(mask))
  f <- rep(NA_character_, length(x))
  cf <- .cut_quantile(x[!mask], breaks)
  f[!mask] <- as.character(cf)
  f[mask & !masked] <- .rds_excluded
  f[mask & masked] <- .rds_excluded_subset
  factor(f, levels = c(levels(cf), intersect(.rds_reserved, f[mask])))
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
.estimand_with_exclusion <- function(outcome, mask, is_continuous,
                                     masked = NULL) {
  if (is_continuous) {
    # A numeric has no room for a reason, so a continuous replicate learns it
    # from the drawn group instead -- see .replicate_estimator().
    outcome[mask] <- NA
    outcome
  } else {
    .excluded_last(.mint_excluded(factor(outcome), mask, masked))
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
  lev <- setdiff(levels(group), .rds_reserved)
  if (length(lev) < min_groups) return(none)
  cnt <- table(group)[lev]
  rare <- names(cnt)[cnt < limit]
  if (length(rare) < 2) return(none)
  x <- as.character(group)
  hit <- x %in% rare
  x[hit] <- .rds_pooled
  keep_lev <- c(setdiff(lev, rare), .rds_pooled)
  keep_lev <- c(keep_lev, intersect(.rds_reserved, levels(group)))
  list(group = factor(x, levels = keep_lev), pooled = rare,
       n_pooled = sum(hit))
}
