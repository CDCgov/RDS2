#' Estimate a population quantity from an RDS study
#'
#' The user-facing entry point. Validates the recruitment tree, handles
#' missing outcomes, degrees and recruitment times, bins a continuous outcome,
#' sorts into recruitment order, fits the homophily configuration graph model,
#' and returns results aligned to the rows you passed in.
#'
#' @param outcome The trait of interest. A **factor or character** gives
#'   prevalences; a **numeric** gives a weighted mean. The choice depends only
#'   on the declared type, never on the data -- wrap a numeric in `factor()`
#'   to get proportions instead.
#' @param id,recruiter_id,degree Per-subject columns. Required, but resolved
#'   from a same-named column of `data` when not supplied.
#' @param time Recruitment time. Optional but strongly recommended: without it
#'   the recruitment order is taken from the tree (wave), which is a coarser
#'   proxy. Missing values are imputed from the tree.
#' @param data Optional data frame the variables are resolved against.
#' @param population_size Population size N. `NULL` uses the small-fraction
#'   estimator.
#' @param subset Logical vector; subjects outside it are held out of the
#'   estimate but kept in the recruitment tree, exactly as missing outcomes are.
#' @param breaks Number of quantile bins for a continuous outcome.
#' @param weights If `TRUE` (default) compute per-subject sample weights.
#' @param impute_degree Impute missing degrees with the within-group median.
#' @param transition_combine_rare_groups Combine groups smaller than
#'   `transition_rare_group_count_limit` into a single group **for fitting the
#'   transition matrix only**. The original groups are what is reported. A
#'   transition matrix estimated on thin groups is a large variance liability
#'   (measured: a 16-fold design effect at 40 groups on n = 300, against 3-fold
#'   with pooling) and an occasional pathological cost in fit time.
#' @param transition_rare_group_count_limit Groups with fewer subjects than
#'   this are candidates for pooling.
#' @param transition_pooling_min_groups Pooling is not attempted unless the
#'   outcome has at least this many groups. The guard matters: a test coded
#'   negative / positive / indeterminate should never have positive and
#'   indeterminate merged merely because both are rare in a low-prevalence
#'   sample, because there the individual levels are the question being asked.
#' @param ... Passed to [hcg()].
#' @return An `rds_estimate` object: the estimate, per-subject `weights` and
#'   `excluded` flags in the **original row order**, and the underlying fit.
#' @details
#' **Missing outcomes are not dropped.** A subject with a missing outcome (or
#' one held out by `subset`) keeps their degree and their position in the
#' recruitment tree, and is recoded into a reserved group so the chains the
#' estimator reads stay intact. They receive weight zero and are removed from
#' the reported estimate, which is renormalised over the remaining groups.
#' Dropping such rows outright would orphan their recruits and truncate the
#' chains.
#'
#' **Continuous outcomes are binned to fit the model, but the estimate is
#' exact in the raw values.** Because the weights are calibrated so that each
#' bin's weight mass is `N * y_hat`, the Hajek mean over the raw values is
#' *identically* the post-stratified estimator `sum_k y_hat_k * mu_k`. There is
#' no bin-midpoint imputation anywhere in the point estimate. The bin count
#' does affect the answer, but through the weights rather than through any
#' coarsening of the outcome.
#'
#' **The estimand depends on the type you pass, not on the data.** A numeric
#' outcome always yields a weighted mean, however few distinct values it
#' happens to contain; a factor always yields proportions. This matters under
#' `subset`: a 1-7 Likert item reduced to `{5, 7}` still reports a mean, not
#' "the proportion scoring 7". For a 0/1 numeric the weighted mean is the
#' prevalence of 1, so use `factor(x)` if you would rather see it labelled
#' that way.
#'
#' **Row order.** The estimator requires recruitment order internally; this
#' function sorts by `(time, wave, id)` and restores your original order on the
#' way out. The `wave` tiebreak matters: on data with tied timestamps, sorting
#' on time alone can leave recruits above their recruiters.
#' @examples
#' data(rdsmadrona)
#' est <- rds_estimate(disease, data = rdsmadrona, population_size = 1000)
#' est
#'
#' # A continuous outcome: binned to fit, but estimated on the raw values.
#' rds_estimate(todiseased, data = rdsmadrona, population_size = 1000)
#'
#' # With recruitment times, and results aligned to the input rows.
#' data(rdstime)
#' e2 <- rds_estimate(var1, id = SER, recruiter_id = recruiter.id,
#'                    degree = NETWORK, time = DATEINTERVIEW,
#'                    data = rdstime, population_size = 3000)
#' length(e2$weights) == nrow(rdstime)
#' @export
rds_estimate <- function(outcome, id, recruiter_id, degree, time = NULL,
                         data = NULL, population_size = NULL, subset = NULL,
                         breaks = 2, weights = TRUE, impute_degree = TRUE,
                         transition_combine_rare_groups = TRUE,
                         transition_rare_group_count_limit = 10,
                         transition_pooling_min_groups = 5,
                         ...) {
  .e <- parent.frame()
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree))
  outcome <- .getvar(substitute(outcome), data, .e, "outcome")
  id <- .getvar(if (.m[["id"]]) NULL else substitute(id), data, .e, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          substitute(recruiter_id), data, .e, "recruiter_id")
  degree <- .getvar(if (.m[["degree"]]) NULL else substitute(degree), data, .e,
                    "degree")
  time <- eval(substitute(time), data, .e)
  subset <- eval(substitute(subset), data, .e)

  .rds_estimate_fit(
    outcome = outcome, id = id, recruiter_id = recruiter_id, degree = degree,
    time = time, population_size = population_size, subset = subset,
    breaks = breaks, weights = weights, impute_degree = impute_degree,
    transition_combine_rare_groups = transition_combine_rare_groups,
    transition_rare_group_count_limit = transition_rare_group_count_limit,
    transition_pooling_min_groups = transition_pooling_min_groups,
    hcg_args = list(...))
}

# The estimator proper, on plain vectors.
#
# rds_estimate() above is a resolution shell and nothing else. The split
# exists because there are TWO callers: the user, through the shell; and
# rds_bootstrap(), which must recompute this estimator on each replicate. A
# bootstrap that reimplemented the estimator would be measuring the spread of
# a different quantity from the one reported, and the divergence would be
# invisible -- both numbers look plausible. Routing both through one function
# makes "the bootstrap recomputes the point estimate" true by construction.
#
# It also keeps the bootstrap clear of the NSE-through-a-wrapper trap: calling
# rds_estimate() from inside a closure would have the inner substitute()
# resolve in the closure's frame rather than the user's.
#
# `hcg_args` is the shell's `...`, carried so a replicate is fitted under the
# same estimator options as the data was.
.rds_estimate_fit <- function(outcome, id, recruiter_id, degree, time = NULL,
                              population_size = NULL, subset = NULL,
                              breaks = 2, weights = TRUE, impute_degree = TRUE,
                              transition_combine_rare_groups = TRUE,
                              transition_rare_group_count_limit = 10,
                              transition_pooling_min_groups = 5,
                              hcg_args = list()) {
  if (!is.null(population_size)) {
    if (!is.numeric(population_size) || length(population_size) != 1 ||
        is.na(population_size) || population_size <= 0) {
      stop("`population_size` must be a single positive number.", call. = FALSE)
    }
  }
  prep <- .rds_prepare(
    outcome, id, recruiter_id, degree, time = time, subset = subset,
    breaks = breaks, impute_degree = impute_degree,
    transition_combine_rare_groups = transition_combine_rare_groups,
    transition_rare_group_count_limit = transition_rare_group_count_limit,
    transition_pooling_min_groups = transition_pooling_min_groups)

  # prep has already sorted into recruitment order, so the kernel's order
  # contract is satisfied by construction; pass the prepared time so its
  # assertion is a real check rather than a formality.
  fit <- do.call(hcg, c(list(
    outcome = prep$outcome, id = prep$id, recruiter_id = prep$recruiter_id,
    degree = prep$degree, time = prep$time,
    population_size = population_size, weights = TRUE), hcg_args))

  # Record what the outcome was before recoding, so a bootstrap of this fit
  # can put original values back into its replicates (see R/reconstruct.R).
  # Without it a replicate carries bin or bucket labels and only statistics of
  # `degree` are computable.
  #
  # EXCLUSION TRAVELS WITH THE VALUE. An excluded subject's recorded original
  # is NA (continuous) or the reserved level (categorical, already there), so
  # a replicate unit that lands in an excluded cell draws a missing value and
  # is excluded by the ordinary missing-outcome rule when the estimator is
  # recomputed. Nothing downstream has to be told which units were excluded.
  #
  # It is also what lets rds_replicate_weights() match a replicate unit to an
  # original respondent on (value, degree) with excluded units matching each
  # other, rather than needing a parallel exclusion vector threaded alongside.
  orig <- .estimand_with_exclusion(prep$raw_outcome, prep$excluded,
                                   prep$is_continuous)
  fit$data$outcome_original <- orig

  w <- fit$weights
  w[prep$excluded] <- 0                       # excluded carry no mass

  keep <- !prep$excluded
  # BOTH branches derive the estimate from the per-subject weights rather than
  # from the fitted y_hat. That is what makes the two internal recodings --
  # binning a continuous outcome, and pooling rare groups -- invisible in the
  # output: the weights are calibrated so each FITTED group's mass is
  # N * y_hat, so a Hajek average over the ORIGINAL values reproduces
  # sum_k y_hat_k * mu_k exactly. Without either recoding this is identical to
  # reading y_hat off the fit.
  if (prep$is_continuous) {
    estimate <- wtd_mean(prep$raw_outcome[keep], w[keep])
    spread <- c(sd = wtd_sd(prep$raw_outcome[keep], w[keep]))
    quantiles <- wtd_quantile(prep$raw_outcome[keep], w[keep])
  } else {
    estimate <- wtd_mean(droplevels(factor(prep$reported_group[keep])), w[keep])
    spread <- NULL
    quantiles <- NULL
  }

  out <- list(
    estimate = estimate,
    outcome_type = if (prep$is_continuous) "continuous" else "categorical",
    sd = spread, quantiles = quantiles,
    weights = w[prep$restore],                     # original row order
    excluded = prep$excluded[prep$restore],
    # Subject ids in the ORIGINAL row order. This is the key that maps a
    # replicate row (which is in recruitment order) back to the row the user
    # passed in -- see rds_replicate_weights(), whose whole contract is that
    # its columns stay aligned with the input data frame.
    ids = as.character(id),
    # The estimand and the (imputed) degree, also in the ORIGINAL row order.
    # `estimand` is exactly what a replicate's `outcome` column carries --
    # same scale, same exclusion marking -- which is what lets
    # rds_replicate_weights() match a replicate unit to an original respondent
    # on (value, degree) without consulting the fit.
    estimand = orig[prep$restore],
    degrees = prep$degree[prep$restore],
    n = prep$n, n_excluded = sum(prep$excluded),
    population_size = population_size,
    time_source = prep$time_source,
    pooled_groups = prep$pooled_groups,
    breaks = if (prep$is_continuous) breaks else NULL,
    fit = fit, order = prep$order,
    # Everything needed to recompute THIS estimator on a bootstrap replicate.
    # Carried on the object rather than left for the user to reassemble as a
    # closure, so rds_bootstrap(est) needs no configuration and cannot be
    # given a `fun` that silently computes something else.
    recipe = list(
      estimator = "hcg",
      population_size = population_size,
      breaks = breaks,
      impute_degree = impute_degree,
      transition_combine_rare_groups = transition_combine_rare_groups,
      transition_rare_group_count_limit = transition_rare_group_count_limit,
      transition_pooling_min_groups = transition_pooling_min_groups,
      hcg_args = hcg_args)
  )
  if (!isTRUE(weights)) out$weights <- NULL
  class(out) <- c("rds_estimate", "list")
  out
}

#' @export
print.rds_estimate <- function(x, ...) {
  cat(sprintf("RDS estimate (%s)\n",
              switch(x$recipe$estimator %||% "hcg",
                     hcg = "homophily configuration graph",
                     ss = "successive sampling",
                     x$recipe$estimator)))
  cat(sprintf("  n = %d", x$n))
  if (x$n_excluded) {
    cat(sprintf("  (%d excluded: missing outcome or outside subset)", x$n_excluded))
  }
  cat(sprintf("\n  outcome = %s", x$outcome_type))
  if (!is.null(x$breaks)) cat(sprintf(" (%d bins for fitting)", x$breaks))
  if (length(x$pooled_groups)) {
    cat(sprintf("\n  %d rare group(s) combined for fitting only",
                length(x$pooled_groups)))
  }
  if (!is.null(x$time_source)) {
    cat(sprintf("\n  recruitment order from %s", x$time_source))
  }
  cat("\n")
  if (!is.null(x$population_size)) {
    cat(sprintf("  population size = %s\n", format(x$population_size)))
  }
  # Only shown when it failed: a clean fit needs no announcement, but an
  # unconverged one must not be discoverable only by digging into $fit.
  if (isFALSE(x$fit$converged)) {
    cat(sprintf("  ** DID NOT CONVERGE ** (%s iterations, final change %.1e)\n",
                format(x$fit$iterations %||% NA),
                x$fit$final_y_hat_change %||% NA_real_))
  }
  # With a bootstrap attached the estimate is shown as a table with its
  # standard error and interval; without one, on its own. `$replicates` is
  # never printed -- it is B x k of raw draws, and printing it would bury
  # everything else.
  if (is.null(x$se)) {
    if (x$outcome_type == "continuous") {
      cat(sprintf("\nWeighted mean: %.4f   (sd %.4f)\n", x$estimate,
                  x$sd[["sd"]]))
      cat("\nWeighted quantiles:\n"); print(round(x$quantiles, 4))
    } else {
      cat("\nPrevalence:\n"); print(round(x$estimate, 4))
    }
    cat("\n(no confidence interval; rds_bootstrap() adds one)\n")
  } else {
    cat(sprintf("  %d bootstrap replicates\n", x$n_samples))
    tab <- cbind(estimate = x$estimate, se = x$se,
                 lower = x$ci[, 1], upper = x$ci[, 2])
    if (!is.null(x$deff)) tab <- cbind(tab, deff = x$deff)
    rownames(tab) <- if (x$outcome_type == "continuous") "mean" else
      names(x$estimate)
    cat(if (x$outcome_type == "continuous") "\nWeighted mean:\n" else
        "\nPrevalence:\n")
    print(round(tab, 4))
    cat("\nIntervals are estimate +/- 1.96 se.\n")
  }
  invisible(x)
}

#' @export
coef.rds_estimate <- function(object, ...) object$estimate

#' @export
weights.rds_estimate <- function(object, ...) object$weights
