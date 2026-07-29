# The user-level bootstrap: standard errors and intervals for an estimate.
#
# THE TWO LAYERS. hcg_replicates() (R/hcg-replicates.R) is the GENERATOR: it
# draws replicate samples from a fitted HCG and applies whatever `fun` it is
# given. This file is the ESTIMATOR layer: it knows what the point estimate
# was, recomputes exactly that on each replicate, and turns the spread into a
# standard error.
#
# The split is real: an HCG generator can drive an SS estimator, which is
# exactly what rds_bootstrap() on a method = "ss" estimate does. But it is an
# INTERNAL
# split. There is no user-facing choice of generating model here -- replicates
# always come from an HCG fitted to this estimate's own outcome. See
# .bootstrap_generator() for why generating under a different variable is a
# worse idea than it sounds, and hcg_replicates() for the escape hatch when
# someone genuinely needs one.
#
# WHY `fun` IS NOT A USER ARGUMENT HERE. The one thing that produced a
# correctly centred interval in Phase 2 testing was `fun` recomputing THE SAME
# estimator the point estimate used, and the failure mode when it does not is
# silent: an unweighted summary of a replicate estimates the unweighted sample
# quantity, lands a plausible distance away, and looks like a working
# bootstrap. So the estimate object carries its own recipe and this layer
# rebuilds `fun` from it. Anyone who wants an arbitrary `fun` has
# hcg_replicates(), where the responsibility is explicit.

#' Bootstrap standard errors and confidence intervals
#'
#' Draws `n_samples` replicate samples from a fitted recruitment model,
#' recomputes the estimate on each, and attaches a standard error, a
#' confidence interval and a design effect to the estimate object.
#'
#' @param estimate An estimate from [rds_estimate()], either method.
#' @param n_samples Number of bootstrap replicates. A few hundred is enough
#'   for a standard error; because only the `normal` interval is formed, there
#'   is no tail order statistic to stabilise and the thousands a percentile
#'   interval would want are unnecessary.
#' @param parallel Fork the replicates across processes.
#' @param ncores Number of processes when `parallel = TRUE`.
#' @param hcg_params Named list of settings for the generating HCG fit, e.g.
#'   `list(breaks = 4)`. Only has an effect where that fit is *constructed*,
#'   which means `method = "ss"`: an HCG estimate already carries the fit
#'   it was computed from, and that is necessarily the fit replicates are drawn
#'   from, so there is nothing here to configure. Names are checked against
#'   [rds_estimate()]'s settings.
#' @param ... Passed to [hcg_replicates()]; internal and testing options only,
#'   validated against a known set.
#' @return The estimate object, with `$se`, `$ci`, `$deff`, `$n_samples` and
#'   `$replicates` added. `$replicates` is the raw `n_samples` x k matrix of
#'   replicate estimates; it is returned but not printed.
#' @details
#' **The interval is `estimate +/- 1.96 * se`.** Only the normal form is
#' implemented. Pivotal, percentile and proportion intervals are all
#' reasonable and none of them has been asked for; adding one later is a small
#' change, and carrying four interval types before anyone needs a second is
#' not.
#'
#' **`mean(x$replicates)` will not equal `x$estimate`, and that is correct.**
#' Replicates are drawn from the *fitted* population, so they centre on
#' `E[estimator | fitted population]` rather than on the point estimate -- a
#' measured gap of about 0.4 sd when bootstrapping an SS estimator under an
#' HCG generator. The two quantities estimate different things. Anchoring the
#' interval on the point estimate and taking only the *spread* from the
#' bootstrap does not propagate that shift, which is the conservative choice.
#'
#' **Where replicates come from.** Always an HCG fitted to this estimate's own
#' outcome. An [rds_estimate()] already carries one, so it is used directly; an
#' a `method = "ss"` estimate has no recruitment model of its own -- successive sampling
#' is a design-based weighting that never says who recruited whom -- so one is
#' fitted on its outcome and tree at the same population size.
#'
#' There is deliberately no way to generate under a *different* variable.
#' Doing so (a rare trait under a well-measured correlate, to dodge the thin
#' transition counts a rare group gives) does not measure the rare trait's
#' variance more precisely; it measures a different quantity, because
#' resampling the trait within (correlate, degree) cells assumes the trait
#' drives recruitment only through the correlate -- and the trait's own
#' homophily is what the interval is meant to reflect. For methods work on
#' alternative generating processes, [hcg_replicates()] is exported and takes
#' any fit.
#'
#' **The design effect** is the bootstrap variance over the variance a simple
#' random sample of the same size would have given: `p(1-p)/n` for a
#' proportion, `s^2/n` for a mean, with `n` the number of subjects actually
#' contributing, and times the finite-population correction `1 - n/N` when a
#' `population_size` is known. The correction is not optional: at a finite
#' sampling fraction the replicate draw depletes as it walks the tree, so the
#' bootstrap spread already reflects sampling without replacement, and an
#' uncorrected reference would report the sampling fraction as though it were
#' a property of the design.
#'
#' This is the authoritative design effect. The `lambda2` approximation from
#' the transition matrix ignores tree structure, and the unequal-weighting
#' term reported by `summary()` on a *fit* is only the weighting component.
#'
#' **Calibration.** The authoritative reference is the simulation study in
#' `studies/bootstrap`, which sweeps homophily, degree spread, sampling
#' fraction and seed design against known truth. Its metric is `SD(z)`, the
#' standard deviation of the per-dataset studentized error
#' `(estimate - truth) / bootstrap se`: 1 means the standard errors are
#' right-sized, and unlike a mean-se-to-true-sd ratio its Monte Carlo error
#' does not inherit the kurtosis of the estimator's sampling distribution.
#' Across 240 finite-population cell-groups the study reports median `SD(z)`
#' 1.02 with normal-interval coverage median 0.944, and every exceedance
#' beyond 1.15 confined to the strongest-homophily corner.
#'
#' **This code reproduces the study.** The study's grid is entirely
#' three-group, so its published `lambda = 1.0`, `f = 0.30`, `same`-degrees
#' finite-population cell (n = 400, N = 1332, Poisson(10) + 1 degrees, 6
#' unbiased seeds, sizes proportional to 2:3:4) was re-run through the shipped
#' pipeline at S = 300, B = 200:
#'
#' \tabular{lrr}{
#'   \tab \strong{SD(z)} \tab \strong{coverage} \cr
#'   study, published \tab 1.00 / 0.96 / 1.05 \tab median 0.944 \cr
#'   this code \tab 1.07 / 0.94 / 1.03 \tab 0.95 / 0.95 / 0.93
#' }
#'
#' Bias is 0.001 or below in both. Repeating with the group count as the only
#' change -- two groups at p = 0.5, everything else identical -- gives
#' `SD(z)` 1.02 and coverage 0.93. **Two-group outcomes are calibrated**,
#' which is what theory predicts: reversibility leaves m = 2 with one free
#' transition parameter against three at m = 3, so there is less parameter
#' error for a parametric bootstrap to fail to propagate, not more.
#'
#' **A note on reading these numbers.** The nominal Monte Carlo band on
#' `SD(z)`, `1 +/- 2 / sqrt(2(S-1))`, assumes `z` is normal and is optimistic
#' when per-dataset standard errors are skewed. Measured directly on one
#' two-group configuration at S = 200, five independent seed streams gave
#' `SD(z)` of 1.164, 0.975, 1.020, 1.025 and 1.025 with coverage 0.890 to
#' 0.955 -- the first of those is a 3-sigma stream, and pooling to S = 800
#' returns 1.006 with coverage 0.941. A single run at S = 200 is not enough to
#' call a deviation of 0.1 in `SD(z)` real; the study uses S = 500.
#'
#' Separately, the bootstrap holds the observed recruitment tree fixed and, by
#' default, holds the seeds at their observed groups. Both are genuine sources
#' of variance in a real study that these replicates do not reproduce, so the
#' design effect is a lower bound on the full one.
#'
#' Where calibration does break down is documented in
#' `studies/bootstrap/FRACTION_STUDY2.md`: the deepest strong-homophily corner
#' (`lambda = 0.3` at a 0.90 sampling fraction with biased seeds), and data
#' where a group is never recruited into from outside, which this function
#' refuses outright rather than manufacture uncertainty for.
#' @seealso [hcg_replicates()] for the generator layer and an arbitrary `fun`.
#' @examples
#' data(rdsmadrona)
#' est <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)
#' set.seed(1)
#' est <- rds_bootstrap(est, n_samples = 50)
#' est
#' confint(est)
#' @export
rds_bootstrap <- function(estimate, n_samples = 500, ...) {
  UseMethod("rds_bootstrap")
}

#' @export
rds_bootstrap.default <- function(estimate, n_samples = 500, ...) {
  if (inherits(estimate, "rds_fit")) {
    stop("rds_bootstrap() takes an ESTIMATE, not a fit. A fit knows the model but not which quantity you are estimating, so it cannot recompute anything. Use rds_estimate() first and bootstrap its result; for replicate samples from a bare fit, the generator layer is hcg_replicates().",
         call. = FALSE)
  }
  stop(sprintf("rds_bootstrap() has no method for an object of class %s. It takes the result of rds_estimate().",
               paste0("`", class(estimate)[1], "`")), call. = FALSE)
}

#' @rdname rds_bootstrap
#' @export
rds_bootstrap.rds_estimate <- function(estimate, n_samples = 500,
                                       parallel = FALSE,
                                       ncores = parallel::detectCores(),
                                       hcg_params = list(), ...) {
  if (!is.numeric(n_samples) || length(n_samples) != 1 || is.na(n_samples) ||
      n_samples < 2) {
    stop("`n_samples` must be a single number of at least 2; a standard error needs a spread to measure.",
         call. = FALSE)
  }
  n_samples <- as.integer(n_samples)
  gen <- .bootstrap_generator(estimate, hcg_params)
  reps <- hcg_replicates(gen, n_samples, fun = .bootstrap_refit(estimate),
                         parallel = parallel, ncores = ncores, ...)
  .attach_bootstrap(estimate, reps, n_samples)
}

# --- the generating model ---------------------------------------------------

# The HCG fit replicates are drawn from. ONE path, no choice of model:
# replicates come from an HCG fitted to this estimate's own outcome, always.
#
# There is deliberately no user-facing `generator` argument. Generating under a
# DIFFERENT variable -- say a rare trait under a well-measured correlate, to
# dodge the thin transition counts a rare group gives -- sounds attractive and
# is the wrong trade: it does not estimate the rare trait's variance more
# precisely, it estimates a different quantity, because resampling the trait
# within (correlate, degree) cells assumes the trait drives recruitment only
# through the correlate. In RDS the trait's own homophily is exactly what the
# interval is supposed to reflect.
#
# Anyone doing methods work on alternative generating processes has
# hcg_replicates(), which is exported and takes any fit; that is how
# studies/bootstrap does it. Keeping the choice out of here means the interval
# always means one thing.
.bootstrap_generator <- function(estimate, hcg_params = list()) {
  switch(estimate$recipe$estimator %||% "hcg",
    # Already an HCG fitted to this outcome -- and it must be THE SAME fit the
    # point estimate came from, so hcg_params has nothing to act on here (see
    # the argument's docs).
    hcg = estimate$fit,
    ss  = .ss_generator(estimate, hcg_params),
    stop(sprintf("no bootstrap generating model for estimator '%s'",
                 estimate$recipe$estimator), call. = FALSE))
}

# An HCG fitted on the SS estimate's own outcome and tree, at the same
# population size. The SS estimator is design-based and has no recruitment
# model of its own, so there is nothing else to generate replicates from --
# and this is the one place a generating fit is CONSTRUCTED rather than
# inherited, hence the one place hcg_params can act.
.ss_generator <- function(estimate, hcg_params = list()) {
  d <- estimate$data
  args <- list(
    outcome = estimate$raw_outcome, id = d$id, recruiter_id = d$recruiter_id,
    degree = d$degree, time = estimate$times,
    population_size = estimate$recipe$population_size,
    subset = !estimate$excluded, weights = TRUE)
  if (length(hcg_params)) {
    if (is.null(names(hcg_params)) || any(!nzchar(names(hcg_params)))) {
      stop("`hcg_params` must be a named list.", call. = FALSE)
    }
    known <- setdiff(names(formals(.rds_estimate_fit)),
                     c("outcome", "id", "recruiter_id", "degree", "time",
                       "subset", "weights"))
    bad <- setdiff(names(hcg_params), known)
    if (length(bad)) {
      stop(sprintf("hcg_params: unrecognized name(s) %s. Settable: %s.",
                   paste0("`", bad, "`", collapse = ", "),
                   paste0("`", known, "`", collapse = ", ")), call. = FALSE)
    }
    args[names(hcg_params)] <- hcg_params
  }
  do.call(.rds_estimate_fit, args)$fit
}

# --- recomputing the estimator on a replicate -------------------------------

# Rebuild THIS estimator, configured as it was, as a function of a replicate.
#
# Two callers want this: rds_bootstrap(), which keeps the estimate, and
# rds_replicate_weights(), which keeps the weights. Both must be the estimator
# the user actually ran -- replicate weights from a differently-configured fit
# would be a plausible-looking wrong answer -- so they share one builder.
.replicate_estimator <- function(estimate) {
  r <- estimate$recipe
  switch(r$estimator %||% "hcg",
    hcg = function(b) {
      # Rows arrive in recruitment order (hcg_replicates walks the observed
      # tree), so the row index IS the order; say so rather than making the
      # preparation layer re-derive it from a wave.
      #
      # Warnings and messages are suppressed because each would otherwise fire
      # once per replicate: the rare-group pooling note, and the
      # non-convergence warning. Neither is lost -- pooling is a property of
      # the recipe and is reported on the point estimate, and convergence is
      # read straight off the fit below, which is the information the warning
      # carried.
      suppressWarnings(suppressMessages(.rds_estimate_fit(
        outcome = b$outcome, id = b$id, recruiter_id = b$recruiter_id,
        degree = b$degree, time = seq_len(nrow(b)),
        population_size = r$population_size,
        small_fraction = r$small_fraction, breaks = r$breaks,
        weights = TRUE, impute_degree = r$impute_degree,
        transition_combine_rare_groups = r$transition_combine_rare_groups,
        transition_rare_group_count_limit = r$transition_rare_group_count_limit,
        transition_pooling_min_groups = r$transition_pooling_min_groups,
        hcg_args = r$hcg_args)))
    },
    ss = function(b) {
      ss <- r$ss
      # Rebuild the SAME KIND of degree fit the point estimate used. VH is the
      # N = Inf limit rather than a call ss_fixed_point() can make, so it is
      # reconstructed directly; everything after this line is common.
      f <- if (identical(ss$kind, "vh")) {
        .vh_fit(b$degree, ss$population_size)
      } else suppressWarnings(suppressMessages(ss_fixed_point(
        degrees = b$degree, population_size = ss$population_size,
        inclusion = ss$inclusion, tol = ss$tol,
        max_iterations = ss$max_iterations, damping = ss$damping,
        nodes = ss$nodes)))
      suppressWarnings(suppressMessages(
        .estimate_ss(b$outcome, b$id, b$recruiter_id, fit = f)))
    },
    stop(sprintf("no replicate estimator for '%s'", r$estimator),
         call. = FALSE))
}

# The `fun` hcg_replicates() applies for a bootstrap: the replicate's estimate
# plus whether its own fit converged, so a run that quietly failed to converge
# on half its replicates can say so once rather than 500 times.
.bootstrap_refit <- function(estimate) {
  est_fun <- .replicate_estimator(estimate)
  function(b) {
    e <- est_fun(b)
    list(est = e$estimate, converged = !isFALSE(e$fit$converged))
  }
}

# --- assembling the interval ------------------------------------------------

.attach_bootstrap <- function(estimate, reps, n_samples) {
  est <- estimate$estimate
  nm <- names(est)
  k <- length(est)

  mat <- matrix(NA_real_, nrow = n_samples, ncol = k,
                dimnames = list(NULL, nm))
  for (b in seq_len(n_samples)) {
    v <- reps[[b]]$est
    if (is.null(nm)) {
      mat[b, 1L] <- as.numeric(v)[1L]
    } else {
      # A replicate need not contain every group -- a rare one can go
      # unsampled -- and its estimate is then shorter. The missing groups have
      # prevalence zero IN THAT REPLICATE, which is a real draw and not a
      # missing value, so they fill with 0 rather than NA. Dropping such
      # replicates instead would truncate exactly the tail the standard error
      # is trying to measure.
      row <- stats::setNames(numeric(k), nm)
      hit <- intersect(names(v), nm)
      row[hit] <- v[hit]
      extra <- setdiff(names(v), nm)
      if (length(extra)) {
        stop(sprintf("a bootstrap replicate produced group(s) %s that the estimate does not have. This should be impossible -- replicates are drawn over the fitted group set -- and means the generator and the estimate disagree about the outcome.",
                     paste0("`", extra, "`", collapse = ", ")), call. = FALSE)
      }
      mat[b, ] <- row
    }
  }

  se <- apply(mat, 2L, stats::sd)
  ci <- cbind(lower = est - 1.96 * se, upper = est + 1.96 * se)
  rownames(ci) <- nm %||% "mean"

  # Design effect: bootstrap variance over the variance a simple random sample
  # of the same size would have had. `n` is the number of subjects actually
  # contributing -- excluded subjects carry no weight and inflate nothing.
  #
  # THE REFERENCE CARRIES THE FINITE-POPULATION CORRECTION when N is known,
  # and it has to. At a finite sampling fraction the replicate draw depletes
  # both the degree tables and the transition row, so the bootstrap spread
  # already reflects sampling without replacement. Comparing it against an
  # uncorrected s^2/n measures the sampling fraction rather than the design.
  #
  # Worked example, rdsmadrona / disease at n = 500, N = 1000 (f = 0.50),
  # p_hat = 0.1920, B = 400:
  #
  #   bootstrap se                  0.012372   var 1.5306e-04
  #   SRS with replacement          0.017616   var 3.1032e-04
  #   SRS without replacement       0.012456   var 1.5516e-04
  #
  #   var ratio vs SRSWR   0.4932      <- the sampling fraction, not a design
  #   var ratio vs SRSWOR  0.9864      <- what this reports
  #
  # The bootstrap se is within 0.7% of the SRSWOR se; the whole of the 0.49 was
  # the correction 1 - n/N = 0.50. Nothing was wrong with the bootstrap, whose
  # calibration against known truth is established in studies/bootstrap (SE
  # ratios 0.82-1.06 under the shipped defaults) -- the reference was.
  # Regression-checked in test-rds-bootstrap.R.
  # (N - n)/(N - 1), the exact SRSWOR factor, not the (1 - n/N) approximation:
  # this is the baseline studies/bootstrap tabulates deff against
  # (R/calibration.R), and a deff that did not match the study's would be
  # quietly incomparable with every number in FRACTION_STUDY2.md.
  n_used <- estimate$n - estimate$n_excluded
  N <- estimate$population_size
  fpc <- if (!is.null(N) && is.finite(N) && N > n_used) {
    (N - n_used) / (N - 1)
  } else 1
  srs_var <- if (identical(estimate$outcome_type, "continuous")) {
    v <- estimate$sd[["sd"]]
    if (is.finite(v) && v > 0) v^2 / n_used * fpc else NA_real_
  } else {
    ifelse(est > 0 & est < 1, est * (1 - est) / n_used * fpc, NA_real_)
  }
  deff <- se^2 / srs_var

  converged <- vapply(reps, function(z) isTRUE(z$converged), logical(1))
  if (any(!converged)) {
    warning(sprintf("%d of %d bootstrap replicates did not converge. Their estimates are included, so the standard error may be inflated by fits that were still moving. Thin groups are the usual cause; see transition_combine_rare_groups.",
                    sum(!converged), n_samples), call. = FALSE)
  }

  estimate$se <- stats::setNames(as.numeric(se), nm)
  estimate$ci <- ci
  estimate$deff <- stats::setNames(as.numeric(deff), nm)
  estimate$n_samples <- n_samples
  estimate$replicates <- mat
  estimate$n_unconverged <- sum(!converged)
  estimate$bootstrap_retries <- attr(reps, "retries")
  estimate$reconstruction_fallbacks <- attr(reps, "reconstruction_fallbacks")
  estimate
}

# --- methods ----------------------------------------------------------------

#' @export
confint.rds_estimate <- function(object, parm, level = 0.95, ...) {
  if (is.null(object$se)) {
    stop("this estimate has no standard error yet. Run rds_bootstrap() on it first.",
         call. = FALSE)
  }
  # Recomputed from `$se` rather than read off `$ci` so that `level` works.
  # At the default 0.95 the two agree to the rounding in 1.96 vs qnorm(0.975).
  z <- stats::qnorm(1 - (1 - level) / 2)
  ci <- cbind(object$estimate - z * object$se, object$estimate + z * object$se)
  a <- (1 - level) / 2
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")
  rownames(ci) <- names(object$estimate) %||% "mean"
  if (!missing(parm)) ci <- ci[parm, , drop = FALSE]
  ci
}

#' @export
summary.rds_estimate <- function(object, ...) {
  out <- list(
    estimate = object$estimate,
    outcome_type = object$outcome_type,
    n = object$n, n_excluded = object$n_excluded,
    population_size = object$population_size,
    estimator = object$recipe$estimator %||% "hcg",
    pooled_groups = object$pooled_groups,
    se = object$se, ci = object$ci, deff = object$deff,
    n_samples = object$n_samples,
    n_unconverged = object$n_unconverged,
    # Effective sample size: what an SRS would have needed to reach this
    # precision. Reported per group for a categorical outcome, because the
    # design effect is not the same for a common and a rare level.
    n_eff = if (!is.null(object$deff))
      (object$n - object$n_excluded) / object$deff else NULL
  )
  class(out) <- "summary.rds_estimate"
  out
}

#' @export
print.summary.rds_estimate <- function(x, ...) {
  cat(sprintf("RDS estimate (%s)\n",
              switch(x$estimator, hcg = "homophily configuration graph",
                     ss = "successive sampling", x$estimator)))
  cat(sprintf("  n = %d", x$n))
  if (x$n_excluded) cat(sprintf("  (%d excluded)", x$n_excluded))
  if (!is.null(x$population_size))
    cat(sprintf("   population size = %s", format(x$population_size)))
  cat("\n")
  if (is.null(x$se)) {
    cat("\nEstimate:\n"); print(round(x$estimate, 4))
    cat("\n(no confidence interval; rds_bootstrap() adds one)\n")
    return(invisible(x))
  }
  tab <- cbind(estimate = x$estimate, se = x$se, lower = x$ci[, 1],
               upper = x$ci[, 2], deff = x$deff, n_eff = x$n_eff)
  rownames(tab) <- names(x$estimate) %||% "mean"
  cat(sprintf("  %d bootstrap replicates", x$n_samples))
  if (!is.null(x$n_unconverged) && x$n_unconverged)
    cat(sprintf("  (%d did not converge)", x$n_unconverged))
  cat("\n\n")
  print(round(tab, 4))
  cat("\nIntervals are estimate +/- 1.96 se. deff is bootstrap variance over",
      "\nthe SRS variance at the same n; n_eff is n / deff.\n")
  invisible(x)
}
