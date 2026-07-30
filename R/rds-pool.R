# Pooling estimates across disjoint RDS samples.
#
# Written from scratch: RDS has no equivalent in any form, which is a real gap
# for the common multi-city / multi-site study.
#
# The point estimate is uncontroversial -- sites partition the population, so
# the population quantity is the N_h-weighted average of the site quantities:
#
#   p_hat = sum_h N_h p_hat_h / sum_h N_h
#
# The interval is where the design decision is. Sites are INDEPENDENT samples,
# so replicate b of site 1 has no relationship to replicate b of site 2, and
# pairing them by index is arbitrary. The obvious implementation -- resample
# every site down to min(B_h) and add the columns -- therefore throws away
# replicates for no gain, and worse, its answer depends on an ordering that
# carries no information.
#
# So the pooled draw is built by sampling INDEPENDENTLY from each site's
# replicate distribution:
#
#   p^(i) = sum_h N_h p_h^(b_h(i)) / sum_h N_h,   b_h(i) drawn iid from site h
#
# This handles unequal B_h natively, discards nothing, and makes the number of
# pooled draws a free choice rather than a consequence of the smallest site.
# It is exact under independence in the sense that matters: the pooled draw's
# variance converges to sum_h (N_h/N)^2 Var_h, which is what independence
# implies.
#
# The analytic fallback -- combining the per-site standard errors directly --
# is used when a site has no replicates. It gives the same variance; what it
# cannot give is a pooled DISTRIBUTION, which is why the draw is preferred.

#' Pool estimates across disjoint RDS samples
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
#'   right weight for a conditional estimand: pooling
#'   suppression-among-the-treated should weight a site by its treated
#'   population, not by everyone. Pass values directly to override, which is
#'   also how to pool small-fraction estimates (they carry no `N`). A supplied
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
#' @param n_draws Size of the pooled replicate distribution. Only used when
#'   every site carries bootstrap replicates.
#' @return An `rds_pool` object with `$estimate`, `$se`, `$ci`, `$sites`,
#'   `$population_size` and, when replicates were available, `$replicates`.
#'   `as.data.frame()` extracts the pooled estimate table.
#' @details
#' **The sites must be disjoint.** This pools a *stratified* design: each site
#' is a separate population and `N_h` is its size. It is not a way to combine
#' several samples from the *same* population, which needs a different
#' construction entirely.
#'
#' **The interval.** Sites are independent, so replicate *b* of one site has
#' nothing to do with replicate *b* of another and pairing them by index would
#' be arbitrary. The pooled distribution is instead built by drawing
#' independently from each site's replicates, which handles unequal replicate
#' counts natively and discards none of them. If any site has no replicates,
#' the standard errors are combined analytically instead --
#' `Var = sum_h N_h^2 Var_h / (sum_h N_h)^2` -- which gives the same variance
#' but no pooled distribution.
#'
#' **Categorical outcomes must share their groups.** Pooling is per level, and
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
#' rds_pool(north = a, south = b)
#' @seealso [rds_pool_weights()] for the weight-level version, which supports
#'   regression and anything else `survey` can express.
#' @export
rds_pool <- function(..., population_size = NULL, subset_population = FALSE,
                     n_draws = 2000) {
  ests <- .pool_collect(...)
  k <- length(ests)

  N <- if (is.null(population_size)) {
    # Each site's weight is its estimated DENOMINATOR population: sum of the
    # estimate's weights, which equals N_h for an unconditional outcome and
    # the fitted subpopulation size under `subset` or structured missingness.
    # Pooling suppressed-given-on-ART across counties must weight each county
    # by its on-ART population, not its whole population. The estimate must
    # still carry a population size -- without one the weights sum to n, a
    # sample size, which is not a pooling weight.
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
    # pooling weight is the DENOMINATOR population, so the estimate's own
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
    stop(sprintf("no population size for site(s) %s. Pooling weights each site by its population size, so every site needs one -- either fit with population_size =, or pass population_size = c(...) here.",
                 paste0("`", bad, "`", collapse = ", ")), call. = FALSE)
  }
  share <- N / sum(N)

  # Line the sites up on a common set of levels. A level absent from a site is
  # prevalence zero THERE, which is the right reading for a trait that could
  # have been reported and was not -- see the note in @details.
  types <- vapply(ests, function(e) e$outcome_type, character(1))
  if (length(unique(types)) > 1) {
    stop("cannot pool a continuous estimate with a categorical one; they are not the same quantity.",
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

  # Pooled distribution by independent draws, when every site has replicates.
  has_reps <- vapply(ests, function(e) !is.null(e$replicates), logical(1))
  replicates <- NULL
  if (all(has_reps)) {
    n_draws <- as.integer(n_draws)
    if (is.na(n_draws) || n_draws < 2) {
      stop("`n_draws` must be at least 2.", call. = FALSE)
    }
    replicates <- matrix(0, nrow = n_draws, ncol = length(estimate),
                         dimnames = list(NULL, nm))
    for (h in seq_len(k)) {
      R <- ests[[h]]$replicates
      # Independent draws, not a paired index: see the file header.
      pick <- sample.int(nrow(R), n_draws, replace = TRUE)
      Rh <- R[pick, , drop = FALSE]
      if (!continuous) {
        aligned <- matrix(0, nrow = n_draws, ncol = length(nm),
                          dimnames = list(NULL, nm))
        hit <- intersect(colnames(R), nm)
        aligned[, hit] <- Rh[, hit, drop = FALSE]
        Rh <- aligned
      }
      replicates <- replicates + share[h] * Rh
    }
    se <- apply(replicates, 2L, stats::sd)
    var_source <- "pooled replicate draws"
  } else {
    ses <- lapply(ests, function(e) if (is.null(e$se)) NULL else align(e$se))
    no_se <- vapply(ses, is.null, logical(1))
    if (all(no_se)) {
      # A pooled point estimate with no uncertainty is a legitimate thing to
      # want, and refusing it would force a full bootstrap of every site just
      # to see the pooled number. print() says plainly that there is no
      # interval rather than showing an NA one.
      se <- rep(NA_real_, length(estimate))
      var_source <- "none (no site was bootstrapped)"
    } else if (any(no_se)) {
      stop(sprintf("site(s) %s have no standard error while others do. Bootstrap all of them or none -- pooling part of the variance would understate it without saying so.",
                   paste0("`", names(ests)[no_se], "`", collapse = ", ")),
           call. = FALSE)
    } else {
      v <- vapply(ses, identity, numeric(length(estimate)))
      if (is.null(dim(v))) v <- matrix(v, nrow = 1L)
      se <- sqrt(as.numeric(v^2 %*% share^2))
      var_source <- "analytic (site standard errors combined)"
    }
  }
  names(se) <- nm

  ci <- cbind(lower = estimate - 1.96 * se, upper = estimate + 1.96 * se)
  rownames(ci) <- nm %||% "mean"

  out <- list(
    estimate = estimate, se = se, ci = ci,
    outcome_type = types[[1]],
    replicates = replicates, n_draws = if (is.null(replicates)) NULL else nrow(replicates),
    variance_source = var_source,
    sites = data.frame(site = names(ests), population_size = N,
                       share = share, n = vapply(ests, function(e) e$n,
                                                 numeric(1)),
                       stringsAsFactors = FALSE),
    population_size = sum(N),
    site_estimates = per_site
  )
  class(out) <- c("rds_pool", "list")
  out
}

# Accept rds_pool(a, b), rds_pool(list(a, b)), and either with names.
.pool_collect <- function(...) {
  ests <- list(...)
  if (length(ests) == 1L && is.list(ests[[1]]) &&
      !inherits(ests[[1]], "rds_estimate")) {
    ests <- ests[[1]]
  }
  if (length(ests) < 2L) {
    stop("pooling needs at least two estimates.", call. = FALSE)
  }
  bad <- !vapply(ests, inherits, logical(1), "rds_estimate")
  if (any(bad)) {
    stop(sprintf("argument(s) %s are not estimates. rds_pool() takes results of rds_estimate().",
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
as.data.frame.rds_pool <- function(x, ...) {
  .estimate_table(x$estimate, x$se, x$ci)
}

#' @export
print.rds_pool <- function(x, ...) {
  cat("Pooled RDS estimate\n")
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
    cat("\n(no confidence interval: run rds_bootstrap() on each site first)\n")
  }
  invisible(x)
}

#' @export
coef.rds_pool <- function(object, ...) object$estimate

#' @export
confint.rds_pool <- function(object, parm, level = 0.95, ...) {
  z <- stats::qnorm(1 - (1 - level) / 2)
  ci <- cbind(object$estimate - z * object$se, object$estimate + z * object$se)
  a <- (1 - level) / 2
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")
  rownames(ci) <- names(object$estimate) %||% "mean"
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

# --- the general mechanism --------------------------------------------------

#' Stacked replicate weights across disjoint RDS samples
#'
#' Stacks each site's replicate weights into one frame, scaled so that each
#' site's rows carry its own population size. One `survey::svrepdesign()` over
#' the stack then supports regression, domain estimation and anything else
#' `survey` can express -- not just the proportions [rds_pool()] handles.
#'
#' @param ... Replicate-weight frames from [rds_replicate_weights()], or a
#'   single list of them, one per site, in the same order as the stacked data.
#' @param subset_population Whether a supplied `population_size` already
#'   refers to the subpopulation the estimand conditions on; see
#'   [rds_pool()]. `FALSE` (default) reads it as the site's whole population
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
#' stacked <- rds_pool_weights(north = wa, south = wb)
#' dim(stacked)
#' # Rows are the sites in the order given, so pair the data the same way:
#' # rbind(rdsmadrona[north, ], rdsmadrona[!north, ]).
#' @seealso [rds_pool()], [rds_replicate_weights()]
#' @export
rds_pool_weights <- function(..., population_size = NULL,
                             subset_population = FALSE) {
  ws <- list(...)
  if (length(ws) == 1L && is.list(ws[[1]]) && !is.data.frame(ws[[1]])) {
    ws <- ws[[1]]
  }
  if (length(ws) < 2L) {
    stop("pooling needs at least two sites' replicate weights.", call. = FALSE)
  }
  if (!all(vapply(ws, is.data.frame, logical(1)))) {
    stop("rds_pool_weights() takes data frames from rds_replicate_weights().",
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
    # Same reading as rds_pool(): a supplied size is the site's whole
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
