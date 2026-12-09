# Aggregating estimates across disjoint RDS samples.
#
# Written from scratch: RDS has no equivalent in any form, which is a real gap
# for the common multi-city / multi-site study.
#
# The point estimate is uncontroversial -- sites partition the population, so
# the population quantity is the N_h-weighted average of the site quantities:
#
#   p_hat = sum_h N_h p_hat_h / sum_h N_h
#
# The interval is closed form. Sites are INDEPENDENT, so
#
#   Var(p_hat) = sum_h (N_h/N)^2 Var_h
#
# exactly, and the per-site variances are already in hand from each site's own
# bootstrap. There is nothing to simulate.
#
# An earlier version built an aggregated distribution by drawing independently from
# each site's replicates and took its sd. That estimates a quantity the line
# above computes, and estimates it noisily -- at 2000 draws the aggregated se moved
# about 5% run to run on identical inputs, so an interval depended on the RNG
# state. The draw is gone.
#
# `$replicates` is still returned for anyone wanting the aggregated DISTRIBUTION
# rather than its second moment. It pairs each site's replicate i, truncated to
# the shortest site. Any pairing is valid, because independence makes every
# combination of one draw per site a legitimate aggregated draw; the index pairing
# is chosen because it is deterministic.

#' Aggregate estimates across disjoint RDS samples
#'
#' Combines estimates from several non-overlapping populations (sites, cities,
#' waves) into one population-weighted estimate with a standard error.
#'
#' @param ... Estimates from [rds_estimate()], or a single
#'   list of them. Named arguments (or a named list) label the sites.
#' @param population_size Per-site population sizes. Defaults to each site's
#'   fitted **denominator** population -- `sum(weights(estimate))`, which is
#'   its `population_size` for an unconditional outcome and the fitted
#'   subpopulation size under `subset` or structured missingness. That is the
#'   right weight for a conditional estimand: aggregating
#'   suppression-among-the-treated should weight a site by its treated
#'   population, not by everyone. Pass values directly to override, which is
#'   also how to aggregate small-fraction estimates (they carry no `N`). A supplied
#'   value is read as the site's WHOLE population unless
#'   `subset_population = TRUE`.
#' @param subset_population Whether a supplied `population_size` already
#'   refers to the subpopulation the estimand conditions on. `FALSE`
#'   (default) treats it as the site's whole population and converts it by
#'   multiplying by the estimate's fitted subset share, so census totals can
#'   be passed for a conditional estimand and still weight it correctly.
#'   `TRUE` uses the values as given -- for a denominator known from
#'   programmatic data rather than estimated from the survey. Ignored when
#'   `population_size` is not supplied, and a no-op for an unconditional
#'   estimand, whose share is 1.
#' @param ci_type How the aggregated confidence interval is formed. `"normal"`
#'   (default) is `estimate +/- 1.96 * se` with the closed-form standard
#'   error, truncated to `[0, 1]` for a categorical outcome. `"percentile"`
#'   takes the 2.5% and 97.5% quantiles of the aggregated `$replicates`. It is
#'   set here and is not inherited from the sites, whose own `ci_type` is
#'   irrelevant: their replicates are stored either way.
#' @return An `rds_aggregate` object with `$estimate`, `$se`, `$ci`, `$ci_type`,
#'   `$sites`, `$population_size` and, when replicates were available,
#'   `$replicates`.
#'   `as.data.frame()` extracts the aggregated estimate table.
#' @details
#' **The sites must be disjoint.** This aggregates a *stratified* design: each site
#' is a separate population and `N_h` is its size. It is not a way to combine
#' several samples from the *same* population, which needs a different
#' construction entirely.
#'
#' **The standard error is closed form.** Sites are independent, so
#' `Var = sum_h N_h^2 Var_h / (sum_h N_h)^2` exactly, and the site variances
#' come from each site's own bootstrap. Nothing is simulated, so the same
#' inputs always give the same standard error, under either `ci_type`.
#'
#' **Two interval types.** `ci_type = "normal"` is `estimate +/- 1.96 * se`
#' from that closed form. For a categorical outcome the limits are truncated
#' to `[0, 1]`, so an interval that reaches a boundary is not symmetric about
#' the estimate; read the standard error from `$se`, not back from the
#' limits.
#'
#' `ci_type = "percentile"` takes the 2.5% and 97.5% quantiles of the aggregated
#' `$replicates`. Those pair each site's replicate *i* and are truncated to
#' the site with the fewest, so the percentile limits depend on that pairing
#' and on the smallest replicate count. The pairing is by index, which makes
#' the result deterministic, and any pairing is valid under independence.
#' Percentile limits are tail quantiles and want 1000 or more replicates at
#' every site. As with a single site, the percentile interval is not anchored
#' on the estimate, and a warning names any level whose estimate falls
#' outside it.
#'
#' Both types need the same thing from the sites: either none of them
#' bootstrapped (an aggregated estimate with no interval) or all of them. Interval
#' *coverage* has not been established for either type.
#'
#' `$replicates` is returned under both types. Its spread is **not** what the
#' standard error is computed from.
#'
#' **Categorical outcomes must share their groups.** Aggregation is per level, and
#' a level missing from one site is treated as prevalence zero there, which is
#' right only if it genuinely is. A level that was merely never *asked* about
#' at a site is not the same thing, and this cannot tell the difference.
#' @examples
#' data(rdsmadrona)
#' # Two disjoint "sites" carved out of one sample, for illustration. The
#' # split is by SEED, so each side is a complete set of recruitment chains;
#' # splitting on row number would cut trees in half and leave recruits whose
#' # recruiter is in the other site.
#' seeds <- unique(rds_seed_id(id, recruiter_id, data = rdsmadrona))
#' north <- rds_seed_id(id, recruiter_id, data = rdsmadrona) %in%
#'          seeds[c(TRUE, FALSE)]
#' a <- rds_estimate(factor(disease), data = rdsmadrona[north, ],
#'                   time = seq_len(nrow(rdsmadrona[north, ])),
#'                   population_size = 600)
#' b <- rds_estimate(factor(disease), data = rdsmadrona[!north, ],
#'                   time = seq_len(nrow(rdsmadrona[!north, ])),
#'                   population_size = 400)
#' rds_aggregate(north = a, south = b)
#' @seealso [rds_aggregate_weights()] for the weight-level version, which supports
#'   regression and anything else `survey` can express.
#' @export
rds_aggregate <- function(..., population_size = NULL,
                     subset_population = FALSE,
                     ci_type = c("normal", "percentile")) {
  ci_type <- match.arg(ci_type)
  ests <- .aggregate_collect(...)
  k <- length(ests)

  N <- if (is.null(population_size)) {
    # Each site's weight is its estimated DENOMINATOR population: sum of the
    # estimate's weights, which equals N_h for an unconditional outcome and
    # the fitted subpopulation size under `subset` or structured missingness.
    # Aggregating suppressed-given-on-ART across counties must weight each county
    # by its on-ART population, not its whole population. The estimate must
    # still carry a population size -- without one the weights sum to n, a
    # sample size, which is not an aggregation weight.
    vapply(ests, function(e) {
      if (is.null(e$population_size) || !is.finite(e$population_size)) {
        return(NA_real_)
      }
      if (!is.null(e$weights)) sum(e$weights) else as.numeric(e$population_size)
    }, numeric(1))
  } else {
    N0 <- as.numeric(population_size)
    if (length(N0) != k) {
      stop(sprintf("`population_size` has %d value(s) but %d estimates were given.",
                   length(N0), k), call. = FALSE)
    }
    # A supplied size is read as the site's WHOLE population, because that is
    # what census and programmatic figures are. For a conditional estimand the
    # aggregation weight is the DENOMINATOR population, so the estimate's own
    # fitted subset share converts one into the other. An unconditional
    # estimate has no share, the factor is 1, and this is a no-op.
    if (isTRUE(subset_population)) {
      N0
    } else {
      N0 * vapply(ests, function(e) e$subset_share %||% 1, numeric(1))
    }
  }
  if (length(N) != k) {
    stop(sprintf("`population_size` has %d value(s) but %d estimates were given.",
                 length(N), k), call. = FALSE)
  }
  if (anyNA(N) || any(N <= 0)) {
    bad <- names(ests)[is.na(N) | N <= 0]
    stop(sprintf("no population size for site(s) %s. Aggregation weights each site by its population size, so every site needs one -- either fit with population_size =, or pass population_size = c(...) here.",
                 paste0("`", bad, "`", collapse = ", ")), call. = FALSE)
  }
  share <- N / sum(N)

  # Line the sites up on a common set of levels. A level absent from a site is
  # prevalence zero THERE, which is the right reading for a trait that could
  # have been reported and was not -- see the note in @details.
  types <- vapply(ests, function(e) e$outcome_type, character(1))
  if (length(unique(types)) > 1) {
    stop("cannot aggregate a continuous estimate with a categorical one; they are not the same quantity.",
         call. = FALSE)
  }
  # types[[1]], not types[1]: vapply over a named list carries the site name
  # through, and identical(c(north = "continuous"), "continuous") is FALSE.
  continuous <- identical(types[[1]], "continuous")
  nm <- if (continuous) NULL else
    sort(unique(unlist(lapply(ests, function(e) names(e$estimate)))))
  align <- function(v) {
    if (continuous) return(as.numeric(v)[1L])
    out <- stats::setNames(numeric(length(nm)), nm)
    hit <- intersect(names(v), nm)
    out[hit] <- v[hit]
    out
  }

  per_site <- vapply(ests, function(e) align(e$estimate),
                     numeric(if (continuous) 1L else length(nm)))
  if (is.null(dim(per_site))) per_site <- matrix(per_site, nrow = 1L)
  estimate <- as.numeric(per_site %*% share)
  names(estimate) <- nm

  # The aggregated REPLICATES, when every site has them. Row i combines each
  # site's replicate i, truncated to the shortest site. The sites are
  # independent, so any pairing of their replicates is a valid draw from the
  # aggregated distribution and the index one is as good as another -- with the
  # advantage of being deterministic.
  has_reps <- vapply(ests, function(e) !is.null(e$replicates), logical(1))
  replicates <- NULL
  if (all(has_reps)) {
    B <- min(vapply(ests, function(e) nrow(e$replicates), numeric(1)))
    replicates <- matrix(0, nrow = B, ncol = length(estimate),
                         dimnames = list(NULL, nm))
    for (h in seq_len(k)) {
      R <- ests[[h]]$replicates[seq_len(B), , drop = FALSE]
      if (!continuous) {
        aligned <- matrix(0, nrow = B, ncol = length(nm),
                          dimnames = list(NULL, nm))
        hit <- intersect(colnames(R), nm)
        aligned[, hit] <- R[, hit, drop = FALSE]
        R <- aligned
      }
      replicates <- replicates + share[h] * R
    }
  }

  # The standard error is ALWAYS the closed form, never the spread of the
  # replicates above, and that holds under ci_type = "percentile" too: only
  # the interval's LIMITS are read off the replicates there. Under independence Var = sum_h share_h^2 Var_h exactly,
  # so taking the sd of an aggregated draw would be estimating a quantity already
  # in hand -- and estimating it noisily: at 2000 draws the aggregated se wobbled
  # by about 5% run to run on identical inputs, which made an interval depend
  # on the RNG state. The replicates are still returned, for anyone wanting
  # the aggregated distribution itself.
  {
    ses <- lapply(ests, function(e) if (is.null(e[["se"]])) NULL else align(e[["se"]]))
    no_se <- vapply(ses, is.null, logical(1))
    if (all(no_se)) {
      # An aggregated point estimate with no uncertainty is a legitimate thing to
      # want, and refusing it would force a full bootstrap of every site just
      # to see the aggregated number. print() says plainly that there is no
      # interval rather than showing an NA one.
      se <- rep(NA_real_, length(estimate))
      var_source <- "none (no site was bootstrapped)"
    } else if (any(no_se)) {
      stop(sprintf("site(s) %s have no standard error while others do. Bootstrap all of them or none -- aggregating part of the variance would understate it without saying so.",
                   paste0("`", names(ests)[no_se], "`", collapse = ", ")),
           call. = FALSE)
    } else {
      v <- vapply(ses, identity, numeric(length(estimate)))
      if (is.null(dim(v))) v <- matrix(v, nrow = 1L)
      se <- sqrt(as.numeric(v^2 %*% share^2))
      var_source <- "site standard errors combined analytically"
    }
  }
  names(se) <- nm

  # The interval, through the same helper the bootstraps use. With no site
  # bootstrapped there is no interval of either type: both come back NA and
  # print() says so. With every site bootstrapped the two types differ only
  # in where the limits are read from. A zero-count level keeps today's
  # behaviour under both (estimate 0, se 0, an all-zero replicate column):
  # author ruling 2026-12-08, the zero-cell question is a separate task
  # (RDS2_POOL_ZERO_LEVEL_PLAN.md).
  if (identical(ci_type, "percentile") && !all(is.na(se))) {
    if (is.null(replicates)) {
      # Bootstrapped sites always carry replicates, so this is an object
      # someone stripped or built by hand. The normal interval can still be
      # formed from the se; a percentile one has nothing to be read from.
      stop(sprintf("site(s) %s carry a standard error but no bootstrap replicates, so a percentile interval cannot be formed. Re-run the bootstrap on them, or use ci_type = \"normal\".",
                   paste0("`", names(ests)[!has_reps], "`", collapse = ", ")),
           call. = FALSE)
    }
    .note_percentile_replicates(ci_type, nrow(replicates))
    ci <- .bootstrap_ci(estimate, se, replicates, type = "percentile",
                        level = 0.95, categorical = !continuous)
  } else {
    ci <- .bootstrap_ci(estimate, se, NULL, type = "normal", level = 0.95,
                        categorical = !continuous, z = 1.96)
  }

  out <- list(
    estimate = estimate, se = se, ci = ci, ci_type = ci_type,
    outcome_type = types[[1]],
    replicates = replicates,
    variance_source = var_source,
    sites = data.frame(site = names(ests), population_size = N,
                       share = share, n = vapply(ests, function(e) e$n,
                                                 numeric(1)),
                       stringsAsFactors = FALSE),
    population_size = sum(N),
    site_estimates = per_site
  )
  class(out) <- c("rds_aggregate", "list")
  out
}

# Accept rds_aggregate(a, b), rds_aggregate(list(a, b)), and either with names.
.aggregate_collect <- function(...) {
  ests <- list(...)
  if (length(ests) == 1L && is.list(ests[[1]]) &&
      !inherits(ests[[1]], "rds_estimate")) {
    ests <- ests[[1]]
  }
  if (length(ests) < 2L) {
    stop("aggregation needs at least two estimates.", call. = FALSE)
  }
  bad <- !vapply(ests, inherits, logical(1), "rds_estimate")
  if (any(bad)) {
    stop(sprintf("argument(s) %s are not estimates. rds_aggregate() takes results of rds_estimate().",
                 paste(which(bad), collapse = ", ")), call. = FALSE)
  }
  if (is.null(names(ests)) || any(!nzchar(names(ests)))) {
    blank <- if (is.null(names(ests))) seq_along(ests) else which(!nzchar(names(ests)))
    nms <- names(ests) %||% rep("", length(ests))
    nms[blank] <- paste0("site", blank)
    names(ests) <- nms
  }
  ests
}

#' @export
as.data.frame.rds_aggregate <- function(x, ...) {
  .estimate_table(x$estimate, x$se, x$ci)
}

#' @export
print.rds_aggregate <- function(x, ...) {
  cat("Aggregated RDS estimate\n")
  cat(sprintf("  %d sites   total population size = %s   total n = %d\n",
              nrow(x$sites), format(x$population_size), sum(x$sites$n)))
  cat(sprintf("  variance: %s\n", x$variance_source))
  tab <- if (all(is.na(x$se))) {
    cbind(estimate = x$estimate)
  } else {
    cbind(estimate = x$estimate, se = x$se, lower = x$ci[, 1],
          upper = x$ci[, 2])
  }
  rownames(tab) <- names(x$estimate) %||% "mean"
  cat("\n"); print(round(tab, 4))
  # Per-site detail is data, not display: `$sites` and `$site_estimates`
  # carry it for whoever wants it.
  if (all(is.na(x$se))) {
    cat("\n(no confidence interval: run hcg_bootstrap() on each site first)\n")
  } else {
    cat("\n", .ci_footer(x$ci_type %||% "normal",
                         !identical(x$outcome_type, "continuous")),
        "\n", sep = "")
  }
  invisible(x)
}

#' @export
coef.rds_aggregate <- function(object, ...) object$estimate

#' @rdname confint.rds_estimate
#' @export
confint.rds_aggregate <- function(object, parm, level = 0.95,
                                  ci_type = object$ci_type %||% "normal",
                                  ...) {
  .check_dots_empty("confint", ...)
  ci_type <- match.arg(ci_type, c("normal", "percentile"))
  # No site bootstrapped: there is no interval of either type, and the answer
  # is NA limits as it always was, not an error.
  if (all(is.na(object$se))) ci_type <- "normal"
  ci <- .bootstrap_ci(object$estimate, object$se, object$replicates,
                      type = ci_type, level = level,
                      categorical = !identical(object$outcome_type,
                                               "continuous"))
  a <- (1 - level) / 2
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

# --- the general mechanism --------------------------------------------------

#' Stacked replicate weights across disjoint RDS samples
#'
#' Stacks each site's replicate weights into one frame, scaled so that each
#' site's rows carry its own population size. One `survey::svrepdesign()` over
#' the stack then supports regression, domain estimation and anything else
#' `survey` can express -- not just the proportions [rds_aggregate()] handles.
#'
#' @param ... Replicate-weight frames from [rds_replicate_weights()], or a
#'   single list of them, one per site, in the same order as the stacked data.
#' @param subset_population Whether a supplied `population_size` already
#'   refers to the subpopulation the estimand conditions on; see
#'   [rds_aggregate()]. `FALSE` (default) reads it as the site's whole population
#'   and converts it by the subset share carried on the replicate weights.
#' @param population_size Per-site population sizes `N_h`. Each site's columns
#'   are rescaled to sum to its own `N_h`. Defaults to the totals already on
#'   the frames.
#' @return A data frame with `sum(n_h)` rows and one column per replicate,
#'   with a leading `weights` column when the inputs carried one. Rows are the
#'   sites stacked in the order given, so `rbind()` the site data frames in
#'   that same order.
#' @details
#' **Replicate columns are matched by index across sites, and that is fine
#' here.** Sites are independent, so column *b* pairs unrelated draws -- but a
#' replication variance estimator only needs each column to be a valid
#' reweighting of the whole stacked sample, which it is. Sites must therefore
#' supply the same number of replicate columns; the shortest is not padded,
#' because silently reusing columns would correlate what is meant to be
#' independent.
#'
#' Continuous outcomes need no special handling: the weights do not know what
#' will be computed from them.
#' @examples
#' data(rdsmadrona)
#' seeds <- unique(rds_seed_id(id, recruiter_id, data = rdsmadrona))
#' north <- rds_seed_id(id, recruiter_id, data = rdsmadrona) %in%
#'          seeds[c(TRUE, FALSE)]
#' a <- rds_estimate(factor(disease), data = rdsmadrona[north, ],
#'                   time = seq_len(nrow(rdsmadrona[north, ])),
#'                   population_size = 600)
#' b <- rds_estimate(factor(disease), data = rdsmadrona[!north, ],
#'                   time = seq_len(nrow(rdsmadrona[!north, ])),
#'                   population_size = 400)
#' set.seed(1)
#' wa <- rds_replicate_weights(a, n_samples = 10)
#' wb <- rds_replicate_weights(b, n_samples = 10)
#' stacked <- rds_aggregate_weights(north = wa, south = wb)
#' dim(stacked)
#' # Rows are the sites in the order given, so pair the data the same way:
#' # rbind(rdsmadrona[north, ], rdsmadrona[!north, ]).
#' @seealso [rds_aggregate()], [rds_replicate_weights()]
#' @export
rds_aggregate_weights <- function(..., population_size = NULL,
                             subset_population = FALSE) {
  ws <- list(...)
  if (length(ws) == 1L && is.list(ws[[1]]) && !is.data.frame(ws[[1]])) {
    ws <- ws[[1]]
  }
  if (length(ws) < 2L) {
    stop("aggregation needs at least two sites' replicate weights.", call. = FALSE)
  }
  if (!all(vapply(ws, is.data.frame, logical(1)))) {
    stop("rds_aggregate_weights() takes data frames from rds_replicate_weights().",
         call. = FALSE)
  }

  has_wt <- vapply(ws, function(w) "weights" %in% names(w), logical(1))
  if (length(unique(has_wt)) > 1) {
    stop("some sites include a `weights` column and some do not; build them all the same way (include_sample_weights).",
         call. = FALSE)
  }
  has_wt <- has_wt[1]

  n_rep <- vapply(ws, function(w) ncol(w) - as.integer(has_wt), integer(1))
  if (length(unique(n_rep)) > 1) {
    stop(sprintf("sites have different numbers of replicate columns (%s). A stacked replication variance estimator needs one column per replicate across the whole sample; recycling the shorter site's columns would correlate sites that are meant to be independent.",
                 paste(n_rep, collapse = ", ")), call. = FALSE)
  }
  B <- n_rep[1]

  N <- if (is.null(population_size)) {
    vapply(ws, function(w) sum(w[[if (has_wt) "weights" else 1L]]), numeric(1))
  } else {
    N0 <- as.numeric(population_size)
    if (length(N0) != length(ws)) {
      stop(sprintf("`population_size` has %d value(s) but %d sites were given.",
                   length(N0), length(ws)), call. = FALSE)
    }
    # Same reading as rds_aggregate(): a supplied size is the site's whole
    # population unless told otherwise. The share rides on the replicate
    # weights as an attribute, since these are data frames rather than
    # estimates.
    if (isTRUE(subset_population)) {
      N0
    } else {
      N0 * vapply(ws, function(w) attr(w, "subset_share") %||% 1, numeric(1))
    }
  }

  # Rescale each site's columns to its own N_h. Without this a site whose
  # weights were built on a share scale would silently contribute in
  # proportion to its SAMPLE size rather than its population size.
  scaled <- lapply(seq_along(ws), function(h) {
    w <- ws[[h]]
    as.data.frame(lapply(w, function(col) {
      s <- sum(col)
      if (s > 0) col * N[h] / s else col
    }))
  })

  out <- do.call(rbind, scaled)
  names(out) <- c(if (has_wt) "weights", paste0("rep_", seq_len(B)))
  rownames(out) <- NULL
  attr(out, "sites") <- data.frame(
    site = names(ws) %||% paste0("site", seq_along(ws)),
    n = vapply(ws, nrow, integer(1)), population_size = N,
    stringsAsFactors = FALSE)
  out
}
