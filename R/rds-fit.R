# The rds_fit class.
#
# Before Phase 1 every estimator returned a bare unclassed list, so there was
# no print method, no summary, and no way to ask a fit for its weights with
# the verb R users expect. This adds the class and the standard accessors.
#
# The weights contract (gap B): sample weights are NOT a by-product of
# fitting -- rds_weights() does real extra work (per-group successive-sampling
# inclusion, then calibration). So `weights = FALSE` is the default on the
# estimators, and code built on these kernels does not pay for what it does
# not use. Where weights DO fall out of the computation they are returned
# unconditionally with no argument: ss_fixed_point() has always returned
# `weights = K_d / n_d` and is left alone.
#
# Before Phase 1 rds_bootstrap() demanded `fit$weights` that no estimator
# produced, so callers had to splice it in by hand, undocumented. With
# `weights = TRUE` a fit is now directly usable.

.finalize_fit <- function(result, weights = FALSE) {
  class(result) <- c("rds_fit", "list")
  # Every fit passes through here, so this is the one place a failed
  # alternation can be announced. It reports honestly in `converged`, but
  # nothing previously said so out loud, and the gap is not marginal --
  # measured on 40 thin groups, cap-hitting fits ended with |change| up to
  # 4.5e-02 against a tolerance of 1e-4.
  #
  # Note deliberately that raising max_iterations is NOT the remedy: measured
  # at 100 / 500 / 2000 iterations the change does not shrink (7.7e-03,
  # 7.6e-03, 8.3e-03) while the runtime grows 20x. These fits are not
  # converging slowly, they are not converging, which is what thin groups do
  # to a transition matrix -- a group never recruited into is identified only
  # along a ray, so the alternation has nothing to settle onto.
  if (isFALSE(result$converged)) {
    warning(sprintf(
      "the estimator did not converge%s. The estimate is the state of an alternation that was still moving%s. This usually means some groups are too thin to identify a transition matrix; combining them helps (see transition_combine_rare_groups) whereas raising max_iterations does not.",
      if (!is.null(result$iterations))
        sprintf(" in %d iterations", result$iterations) else "",
      if (!is.null(result$final_y_hat_change))
        sprintf(" (final change %.1e)", result$final_y_hat_change) else ""),
      call. = FALSE)
  }
  if (isTRUE(weights)) {
    result$weights <- rds_weights(result)$weights
  }
  result
}

#' @export
print.rds_fit <- function(x, ...) {
  n <- if (!is.null(x$data)) nrow(x$data) else length(x$is_seed)
  n_seed <- if (!is.null(x$is_seed)) sum(x$is_seed) else NA_integer_
  cat("Homophily configuration graph fit\n")
  cat(sprintf("  n = %d (%s seeds)   groups = %d   mode = %s\n",
              n, format(n_seed), length(x$y_hat),
              x$estimation_mode %||% "?"))
  N <- if (!is.null(x$group_size)) sum(x$group_size) else NULL
  cat(sprintf("  population size = %s\n",
              if (is.null(N)) "Assumed large" else format(N)))
  if (!is.null(x$converged)) {
    cat(sprintf("  converged = %s (%s iterations)\n", x$converged,
                format(x$iterations %||% NA)))
  }
  cat("\nPrevalence:\n")
  print(round(x$y_hat, 4))
  if (!is.null(x$mean_degree)) {
    cat("\nMean degree by group:\n")
    print(round(x$mean_degree, 2))
  }
  if (is.null(x$weights)) {
    cat("\n(no sample weights on this fit; refit with weights = TRUE,",
        "or call rds_weights())\n")
  }
  invisible(x)
}

#' @export
coef.rds_fit <- function(object, ...) object$y_hat

#' @export
weights.rds_fit <- function(object, ...) {
  if (is.null(object$weights)) rds_weights(object, ...)$weights else object$weights
}

#' @export
summary.rds_fit <- function(object, ...) {
  w <- tryCatch(weights(object), error = function(e) NULL)
  out <- list(
    estimate = object$y_hat,
    mean_degree = object$mean_degree,
    n = if (!is.null(object$is_seed)) length(object$is_seed) else NA_integer_,
    n_seeds = if (!is.null(object$is_seed)) sum(object$is_seed) else NA_integer_,
    population_size = if (!is.null(object$group_size)) sum(object$group_size) else NULL,
    estimation_mode = object$estimation_mode,
    converged = object$converged,
    # Kish's unequal-weighting effect. This is only the weighting component of
    # the design effect; the recruitment-chain component is separate (it comes
    # from the second eigenvalue of theta) and the authoritative deff is the
    # bootstrap one. Reported here because it is free.
    deff_weights = if (!is.null(w)) 1 + stats::var(w) / mean(w)^2 else NULL,
    n_eff = if (!is.null(w)) sum(w)^2 / sum(w^2) else NULL
  )
  class(out) <- "summary.rds_fit"
  out
}

#' @export
print.summary.rds_fit <- function(x, ...) {
  cat("Homophily configuration graph fit\n")
  cat(sprintf("  n = %d (%s seeds)   mode = %s   converged = %s\n",
              x$n, format(x$n_seeds), x$estimation_mode %||% "?",
              format(x$converged)))
  cat(sprintf("  population size = %s\n",
              if (is.null(x$population_size)) "Assumed large"
              else format(x$population_size)))
  cat("\nPrevalence:\n"); print(round(x$estimate, 4))
  if (!is.null(x$mean_degree)) {
    cat("\nMean degree by group:\n"); print(round(x$mean_degree, 2))
  }
  if (!is.null(x$deff_weights)) {
    cat(sprintf("\nUnequal-weighting design effect: %.2f  (effective n = %.0f)\n",
                x$deff_weights, x$n_eff))
    cat("  Weighting component only; run rds_bootstrap() for a full design effect.\n")
  }
  invisible(x)
}

#' @export
as.data.frame.rds_fit <- function(x, ...) {
  d <- x$data
  if (is.null(d)) stop("this fit carries no `data`", call. = FALSE)
  if (!is.null(x$weights)) d$weights <- x$weights
  d
}

`%||%` <- function(a, b) if (is.null(a)) b else a
