# The user-level bootstrap: standard errors and intervals for an estimate.
#
# THE TWO LAYERS. hcg_replicates() (R/hcg-replicates.R) is the GENERATOR: it
# draws replicate samples from a fitted HCG and applies whatever `fun` it is
# given. This file is the ESTIMATOR layer: it knows what the point estimate
# was, recomputes exactly that on each replicate, and turns the spread into a
# standard error.
#
# The split is real: an HCG generator can drive an SS estimator, which is
# exactly what hcg_bootstrap() on a method = "ss" estimate does. But it is an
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
#'   for a standard error; percentile limits are tail quantiles and want
#'   1000 or more.
#' @param parallel Fork the replicates across processes.
#' @param ncores Number of processes when `parallel = TRUE`.
#' @param hcg_params Named list of settings for the generating HCG fit, e.g.
#'   `list(breaks = 4)`. Only has an effect where that fit is *constructed*,
#'   which means `method = "ss"`: an HCG estimate already carries the fit
#'   it was computed from, and that is necessarily the fit replicates are drawn
#'   from, so there is nothing here to configure. Names are checked against
#'   [rds_estimate()]'s settings.
#' @param refit_nodes Quadrature nodes for the replicate refits. `NULL`
#'   (default): the estimate's own `nodes` when one was chosen, otherwise 64
#'   -- certified for refit accuracy and noticeably faster than the point
#'   fit's 128. Pass `128` for refits configured identically to the point
#'   fit. Errors on estimators with no quadrature to configure (the
#'   small-fraction HCG, Volz-Heckathorn).
#' @param ci_type How the confidence interval is formed from the replicates.
#'   `"normal"` (default) is `estimate +/- 1.96 * se`, truncated to `[0, 1]`
#'   for a categorical outcome. `"percentile"` takes the 2.5% and 97.5%
#'   quantiles of the replicates. See Details. Either type can be had later
#'   from the same object with `confint(x, ci_type = )`, without re-running.
#' @param ... Passed to [hcg_replicates()]. `seed_redraw` (`"tilted"` /
#'   `"srs"`) selects how a seeded fit's replicate seeds are drawn -- the
#'   scheme that actually ran lands on the result as `$seed_redraw`; the
#'   rest are internal and testing options, validated against a known set.
#' @return The estimate object, with `$se`, `$ci`, `$ci_type`, `$deff`,
#'   `$n_samples` and `$replicates` added. `$replicates` is the raw
#'   `n_samples` x k matrix of replicate estimates; it is returned but not
#'   printed.
#' @details
#' **Two interval types.** `ci_type = "normal"` is `estimate +/- 1.96 * se`.
#' For a categorical outcome the limits are truncated to `[0, 1]`, so an
#' interval that reaches a boundary is no longer symmetric about the
#' estimate: read the standard error from `$se`, never back from the limits.
#' A truncated limit is also a sign that the normal approximation is poor
#' for that level. A continuous outcome is not truncated.
#'
#' `ci_type = "percentile"` takes the 2.5% and 97.5% quantiles of each
#' column of `$replicates` (R's default quantile definition), using every
#' replicate the standard error uses. It stays inside `[0, 1]` for a
#' proportion without truncation and can be asymmetric.
#'
#' `$se`, `$deff` and `$replicates` do not depend on `ci_type`; only `$ci`
#' does. Interval *coverage* has not been established for either type: what
#' the calibration studies measured is the standard error.
#'
#' **`mean(x$replicates)` will not equal `x$estimate`, and that is correct.**
#' Replicates are drawn from the *fitted* population, so they centre on
#' `E[estimator | fitted population]` rather than on the point estimate. The
#' normal interval is anchored on the point estimate and takes only the
#' *spread* from the bootstrap. The percentile interval is **not** anchored:
#' it sits wherever the replicates sit, so it inherits any offset between
#' their centre and the estimate. When that offset is large enough to leave
#' the estimate outside its own percentile interval, a warning names the
#' levels.
#'
#' **Where replicates come from.** Always an HCG fitted to this estimate's own
#' outcome. An `method = "hcg"` estimate already carries one, so it is used
#' directly; a `method = "ss"` estimate carries no recruitment model, so one is
#' fitted on its outcome and tree at the same population size. To generate from
#' some other fit, use [hcg_replicates()], which takes any fit and an arbitrary
#' `fun`.
#'
#' **Replicate refits are cheaper than the point fit.** Each replicate is
#' refitted at `refit_nodes`, a coarser quadrature than the point fit uses.
#'
#' **The design effect** is the bootstrap variance over the variance a simple
#' random sample of the same size would have given: `p(1-p)/n` for a
#' proportion, `s^2/n` for a mean, with `n` the number of subjects actually
#' contributing, and times the finite-population correction `1 - n/N` when a
#' `population_size` is known.
#'
#' This is the design effect to quote; the `deff_lower` from
#' [rds_homophily()] covers chain mixing only and is a floor on this one.
#'
#' The replicates hold the observed recruitment tree fixed and, by default,
#' hold the seeds at their observed groups. Both are real sources of variance
#' in a study, so this design effect is a lower bound on the full one.
#' @seealso [hcg_replicates()] for the generator layer and an arbitrary `fun`.
#' @examples
#' data(rdsmadrona)
#' est <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)
#' set.seed(1)
#' est <- hcg_bootstrap(est, n_samples = 50)
#' est
#' confint(est)
#' @export
hcg_bootstrap <- function(estimate, n_samples = 500, ...) {
  UseMethod("hcg_bootstrap")
}

#' @export
hcg_bootstrap.default <- function(estimate, n_samples = 500, ...) {
  if (inherits(estimate, "rds_fit")) {
    stop("hcg_bootstrap() takes an ESTIMATE, not a fit. A fit knows the model but not which quantity you are estimating, so it cannot recompute anything. Use rds_estimate() first and bootstrap its result; for replicate samples from a bare fit, the generator layer is hcg_replicates().",
         call. = FALSE)
  }
  stop(sprintf("hcg_bootstrap() has no method for an object of class %s. It takes the result of rds_estimate().",
               paste0("`", class(estimate)[1], "`")), call. = FALSE)
}

#' @rdname hcg_bootstrap
#' @export
hcg_bootstrap.rds_estimate <- function(estimate, n_samples = 500,
                                       parallel = FALSE,
                                       ncores = parallel::detectCores(),
                                       hcg_params = list(),
                                       refit_nodes = NULL,
                                       ci_type = c("normal", "percentile"),
                                       ...) {
  if (!is.numeric(n_samples) || length(n_samples) != 1 || is.na(n_samples) ||
      n_samples < 2) {
    stop("`n_samples` must be a single number of at least 2; a standard error needs a spread to measure.",
         call. = FALSE)
  }
  n_samples <- as.integer(n_samples)
  # Validated and announced before any replicate is paid for.
  ci_type <- match.arg(ci_type)
  .note_percentile_replicates(ci_type, n_samples)
  # Built before the generator on purpose: constructing the refit closure
  # validates `refit_nodes`, and that error should arrive before any
  # generation work is paid for -- R's lazy evaluation would otherwise defer
  # it until hcg_replicates() forces `fun`, several replicates in.
  refit_fun <- .bootstrap_refit(estimate, refit_nodes)
  gen <- .bootstrap_generator(estimate, hcg_params)
  reps <- hcg_replicates(gen, n_samples, fun = refit_fun,
                         parallel = parallel, ncores = ncores, ...)
  .attach_bootstrap(estimate, reps, n_samples, ci_type)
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
  # The generating fit has to split missing from subset-masked exactly as the
  # estimate did, because rds_replicate_weights() matches a replicate unit to
  # an original respondent on (estimand value, degree) and the two reserved
  # levels are distinct values. `raw_outcome` already carries NA where the
  # outcome was missing, so the fit re-derives those itself; only the masked
  # subjects need `subset` to say so. Handing it `!excluded` -- both reasons
  # at once -- labels the missing subjects as masked, and every replicate
  # unit drawn into that group then matches nothing.
  masked <- estimate$masked
  args <- list(
    outcome = estimate$raw_outcome, id = d$id, recruiter_id = d$recruiter_id,
    degree = d$degree, time = estimate$times,
    population_size = estimate$recipe$population_size,
    subset = if (any(masked)) !masked else NULL, weights = TRUE)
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
  # SEEDED estimates: the generating fit carries the estimate's resolved
  # seed weights and declared design (read off the SS fit, which stores
  # them). This is generator parity (invariant 9) on the generating side --
  # it makes the generating population the seeded fit's, and it is the
  # switch (`seed_parametric` in hcg_replicates()) that redraws the seeds
  # per replicate and stamps `seed_weights` on each one for the seeded
  # refit in .replicate_estimator(). Attached AFTER the hcg_params merge:
  # parity is a property of the estimator, not an option to override.
  # estimate$data and fit$seed_weights are both in the user's row order, and
  # .rds_estimate_fit() re-sorts the weights with the frame.
  #
  # THE DECLARATION IS FORWARDED UNCONDITIONALLY, not only when weights
  # exist. Until 2026-08-05 the only unweighted declaration was "fixed", so an
  # unforwarded declaration and the constructed fit's default agreed and the
  # omission was invisible. With "convenience" as the new default they no
  # longer agree: an SS estimate declared `seed_design = "fixed"` produced a
  # generator declaring "convenience", and its seed rows were resampled in
  # every replicate -- silently overriding the user's conditional
  # declaration. Measured before the fix: seed outcomes moved in 6 of 6
  # replicates. This is the AI_LESSONS section 1 shape (a default that
  # changes an estimator's behaviour for a caller who asked for the
  # opposite), and test-seed-channel.R asserts the round trip.
  ha <- args$hcg_args
  if (is.null(ha)) ha <- list()
  decl <- estimate$seed_design_declared
  if (!is.null(decl)) ha$seed_design <- decl
  sw <- estimate$fit$seed_weights
  if (!is.null(sw)) {
    ha$seed_weights <- sw
    # The weighted case keeps its own precedence: the SS fit stores the
    # design SHAPE ("srs"/"ppd"), which is what the generating fit needs.
    ha$seed_design <- estimate$fit$recipe$seed_design
  }
  args$hcg_args <- ha
  do.call(.rds_estimate_fit, args)$fit
}

# --- recomputing the estimator on a replicate -------------------------------

# Rebuild THIS estimator, configured as it was, as a function of a replicate.
#
# Two callers want this: hcg_bootstrap(), which keeps the estimate, and
# rds_replicate_weights(), which keeps the weights. Both must be the estimator
# the user actually ran -- replicate weights from a differently-configured fit
# would be a plausible-looking wrong answer -- so they share one builder.
.replicate_estimator <- function(estimate, weights = TRUE,
                                 refit_nodes = NULL) {
  r <- estimate$recipe
  # Quadrature for the refits. NULL: the estimate's own `nodes` when one was
  # chosen, otherwise 64 -- certified for refit accuracy and ~1.4x faster than
  # the point fit's 128, with calibration under it validated in
  # studies/bootstrap (FRACTION_STUDY2, the pre-registered gate). Estimators
  # without a quadrature refuse the knob rather than ignore it.
  is_hcg <- identical(r$estimator %||% "hcg", "hcg")
  has_quadrature <- if (is_hcg) {
    identical(estimate$fit$estimation_mode, "finite_population")
  } else {
    !identical(r$ss$kind, "vh")
  }
  if (!is.null(refit_nodes) && !has_quadrature) {
    stop(if (is_hcg) {
      "`refit_nodes` does not apply to this estimate: the small-fraction closed form has no quadrature to configure."
    } else {
      "`refit_nodes` does not apply to this estimate: Volz-Heckathorn weights are 1/degree, so there is nothing to integrate."
    }, call. = FALSE)
  }
  hcg_args <- r$hcg_args
  if (has_quadrature && is_hcg) {
    hcg_args$nodes <- refit_nodes %||% hcg_args$nodes %||% 64
  }
  switch(r$estimator %||% "hcg",
    hcg = function(b) {
      # Reconstruct the point estimate's `subset` from the group each
      # replicate unit was drawn into. A categorical replicate carries the
      # reserved level in its VALUE and would be recognised anyway; a
      # continuous one cannot (a numeric has no room for a reason), so the
      # drawn group is the general channel. `outcome_group` is set by
      # hcg_replicates() for every replicate it produces.
      sub <- if (!is.null(b$outcome_group)) {
        as.character(b$outcome_group) != .rds_excluded_subset
      } else NULL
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
      #
      # The replicate carries the seed weights of the seeds it actually
      # holds (stamped by the generator): identical to the recipe's vector
      # under the "srs" redraw, per-replicate drawn tuples under the
      # "tilted" resample. The refit must weight THOSE seeds, so the
      # replicate's column overrides the recipe's original vector. Rows of
      # `b` are in recruitment order and the refit's `time = seq_len(...)`
      # keeps that order, so the column stays aligned through the
      # preparation reorder.
      if (!is.null(b$seed_weights)) {
        hcg_args$seed_weights <- b$seed_weights
      }
      suppressWarnings(suppressMessages(.rds_estimate_fit(
        outcome = b$outcome, id = b$id, recruiter_id = b$recruiter_id,
        degree = b$degree, time = seq_len(nrow(b)),
        population_size = r$population_size, subset = sub,
        small_fraction = r$small_fraction, breaks = r$breaks,
        weights = weights, impute_degree = r$impute_degree,
        transition_combine_rare_groups = r$transition_combine_rare_groups,
        transition_rare_group_count_limit = r$transition_rare_group_count_limit,
        transition_pooling_min_groups = r$transition_pooling_min_groups,
        hcg_args = hcg_args)))
    },
    ss = function(b) {
      ss <- r$ss
      # Rebuild the SAME KIND of degree fit the point estimate used. VH is the
      # N = Inf limit rather than a call ss_fixed_point() can make, so it is
      # reconstructed directly; everything after this line is common.
      # Generator parity (invariant 9): the replicate's fit conditions on
      # the REPLICATE's own seed pattern exactly as the point estimate
      # conditioned on the real one; without this the replicates weight a
      # different estimator and the SE measures the wrong thing.
      b_seeds <- !(b$recruiter_id %in% b$id)
      # The same invariant on the seeded side: a seeded point estimate
      # refits SEEDED, with the design weights the generator stamped on the
      # replicate's seed slots (hcg_replicates holds slot weights fixed
      # across replicates; the slots are the seed rows, so the column is
      # aligned with b_seeds by construction, and the solver re-checks the
      # NA pattern). A seeded estimate whose replicate arrives without the
      # column means the generator and the refit have drifted apart --
      # refuse rather than silently refit the conditioned estimator, which
      # is what this branch did until 2026-08-04.
      seeded <- isTRUE(ss$seeded)
      if (seeded && is.null(b$seed_weights)) {
        stop("internal error: the estimate is seeded but its bootstrap ",
             "replicate carries no seed_weights column; the generator and ",
             "the replicate refit have drifted apart.", call. = FALSE)
      }
      b_sw <- if (seeded) b$seed_weights else NULL
      f <- if (identical(ss$kind, "vh")) {
        .vh_fit(b$degree, ss$population_size, seeds = b_seeds,
                seed_weights = b_sw, seed_design = ss$seed_design)
      } else suppressWarnings(suppressMessages(ss_fixed_point(
        degrees = b$degree, population_size = ss$population_size,
        seeds = b_seeds, seed_weights = b_sw, seed_design = ss$seed_design,
        inclusion = ss$inclusion, tol = ss$tol,
        max_iterations = ss$max_iterations, damping = ss$damping,
        nodes = refit_nodes %||% ss$nodes %||% 64)))
      suppressWarnings(suppressMessages(
        .estimate_ss(b$outcome, b$id, b$recruiter_id, fit = f,
                     subset = if (!is.null(b$outcome_group))
                       as.character(b$outcome_group) != .rds_excluded_subset
                     else NULL)))
    },
    stop(sprintf("no replicate estimator for '%s'", r$estimator),
         call. = FALSE))
}

# The `fun` hcg_replicates() applies for a bootstrap: the replicate's estimate
# plus whether its own fit converged, so a run that quietly failed to converge
# on half its replicates can say so once rather than 500 times.
.bootstrap_refit <- function(estimate, refit_nodes = NULL) {
  # weights = FALSE: only $estimate and $fit$converged are read here, so the
  # refit result should not carry an n-vector nothing reads.
  #
  # It does NOT make the refit faster, and the flag cannot be made to.
  # .rds_estimate_fit() derives the estimate from `fit$weights`, so it calls
  # hcg(weights = TRUE) unconditionally and every replicate computes weights
  # it then discards. Measured cost inside hcg(): 15% of the fit at 128
  # nodes, 5% at the 64 the refits use.
  #
  # Recoverable in principle, for CATEGORICAL outcomes only: the estimate is
  # exactly fit$y renormalised over the non-reserved groups (verified to
  # machine precision with a missing group, with a subset, and with both). It
  # is left alone because the other two consumers are not group-level -- a
  # continuous outcome needs a Hajek mean of the raw values, and
  # `subset_share` splits the excluded mass by weight when rare-group pooling
  # has merged the two reserved levels into one fitted group. Worth ~5% of a
  # bootstrap against the 1.44x already taken by refit_nodes.
  #
  # rds_replicate_weights() is the consumer that needs the weights, and it
  # asks for its own closure.
  est_fun <- .replicate_estimator(estimate, weights = FALSE,
                                  refit_nodes = refit_nodes)
  function(b) {
    e <- est_fun(b)
    list(est = e$estimate, converged = !isFALSE(e$fit$converged))
  }
}

# --- assembling the interval ------------------------------------------------

# THE interval, for every caller: `$ci` from both bootstraps, confint() on an
# estimate, and rds_aggregate() with its confint(). One implementation so that the
# stored interval and the recomputed one cannot disagree about what "normal"
# or "percentile" means.
#
#   normal      est +/- z * se, truncated to [0, 1] when `categorical`
#               (author ruling 2026-12-08). Truncation cannot lose coverage --
#               a proportion is never outside [0, 1] -- but it does make the
#               interval asymmetric, so the se must be read from `$se`.
#   percentile  the (1-level)/2 and 1-(1-level)/2 quantiles of each column of
#               `mat`, type 7. Uses every replicate the se uses. Needs no
#               truncation: replicate proportions are already in [0, 1].
#
# `z` is an override for the STORED interval, which has always used the
# literal 1.96 rather than qnorm(0.975); confint() leaves it NULL so `level`
# works. The two differ in the fifth significant figure and the stored one is
# kept as it was.
#
# Coverage is established for NEITHER type (the studies calibrated the se).
# The percentile type is not anchored on the estimate: replicates centre on
# E[estimator | fitted population], so an offset there moves the whole
# interval. The warning below is the visible symptom, and it is deliberately
# a warning and not a clamp -- pulling a limit to the estimate would hide the
# one diagnostic that says the replicates are off-centre.
.bootstrap_ci <- function(est, se, mat, type = "normal", level = 0.95,
                          categorical = TRUE, z = NULL) {
  nm <- names(est) %||% "mean"
  a <- (1 - level) / 2
  if (identical(type, "percentile")) {
    if (is.null(mat)) {
      stop("a percentile interval needs the bootstrap replicates, and this object does not carry them. Re-run the bootstrap, or use the normal interval.",
           call. = FALSE)
    }
    ci <- t(apply(mat, 2L, stats::quantile, probs = c(a, 1 - a),
                  names = FALSE, type = 7))
    outside <- which(est < ci[, 1L] | est > ci[, 2L])
    if (length(outside)) {
      warning(sprintf("the estimate lies outside its own percentile interval for %s. The bootstrap replicates are not centred on the estimate there, so the percentile interval is not a reliable summary; the normal interval is anchored on the estimate and is not affected.",
                      paste0("`", nm[outside], "`", collapse = ", ")),
              call. = FALSE)
    }
  } else {
    if (is.null(z)) z <- stats::qnorm(1 - a)
    lower <- est - z * se
    upper <- est + z * se
    if (categorical) {
      lower <- pmax(lower, 0)
      upper <- pmin(upper, 1)
    }
    ci <- cbind(lower, upper)
  }
  dimnames(ci) <- list(nm, c("lower", "upper"))
  ci
}

# Tail quantiles are noisier than a standard deviation at the same number of
# replicates. A message, not a warning and not a changed default: it informs
# whoever asked for percentile limits without lengthening anyone else's run.
.note_percentile_replicates <- function(ci_type, n) {
  if (identical(ci_type, "percentile") && n < 1000) {
    message(sprintf("percentile limits from %d replicates are noisy; 1000 or more is suggested.",
                    n))
  }
  invisible(NULL)
}

.is_categorical <- function(x) !identical(x$outcome_type, "continuous")

# A method must keep `...` to match its generic, but it need not swallow what
# lands there. confint(est, ci_type = "percentile") once returned the NORMAL
# interval without a word, because the argument was then called `type` and
# the misnamed one fell into `...` (author, 2026-12-08). Where an ignored
# argument changes the answer, it is an error instead. Not for print():
# callers legitimately pass it things like `digits`.
.check_dots_empty <- function(fn, ...) {
  if (...length() == 0L) return(invisible(NULL))
  nm <- names(list(...))
  if (is.null(nm)) nm <- rep("", ...length())
  shown <- ifelse(nzchar(nm), paste0("`", nm, "`"), "an unnamed value")
  hint <- if ("type" %in% nm) " The interval type is `ci_type`." else ""
  stop(sprintf("%s() was given %s, which it does not use.%s",
               fn, paste(unique(shown), collapse = ", "), hint),
       call. = FALSE)
}

# One line saying which interval the lower/upper columns are.
.ci_footer <- function(ci_type, categorical) {
  if (identical(ci_type, "percentile")) {
    "lower/upper are the 2.5% and 97.5% percentiles of the bootstrap replicates."
  } else if (categorical) {
    "lower/upper are estimate +/- 1.96 se, truncated to [0, 1]."
  } else {
    "lower/upper are estimate +/- 1.96 se."
  }
}

.attach_bootstrap <- function(estimate, reps, n_samples, ci_type = "normal") {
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
      # Aligned BY POSITION, not by name. Name-based subassignment
      # (`row[hit] <- v[hit]`) looks equivalent and is not: R's name matching
      # never matches the empty string, so a group level of "" silently
      # APPENDS an element instead of assigning one, and the row then fails to
      # fit the matrix ("number of items to replace is not a multiple of
      # replacement length"). An empty factor level is unusual but entirely
      # legal user data, and it broke both bootstraps identically.
      # match() has no such special case.
      row <- stats::setNames(numeric(k), nm)
      pos <- match(names(v), nm)
      if (anyNA(pos)) {
        stop(sprintf("a bootstrap replicate produced group(s) %s that the estimate does not have. This should be impossible -- replicates are drawn over the fitted group set -- and means the generator and the estimate disagree about the outcome.",
                     paste0("`", names(v)[is.na(pos)], "`", collapse = ", ")),
             call. = FALSE)
      }
      row[pos] <- as.numeric(v)
      mat[b, ] <- row
    }
  }

  se <- apply(mat, 2L, stats::sd)
  ci <- .bootstrap_ci(est, se, mat, type = ci_type, level = 0.95,
                      categorical = .is_categorical(estimate), z = 1.96)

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
  # Regression-checked in test-hcg-bootstrap.R.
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
  estimate$ci_type <- ci_type
  estimate$deff <- stats::setNames(as.numeric(deff), nm)
  estimate$n_samples <- n_samples
  estimate$replicates <- mat
  estimate$n_unconverged <- sum(!converged)
  estimate$bootstrap_retries <- attr(reps, "retries")
  estimate$reconstruction_fallbacks <- attr(reps, "reconstruction_fallbacks")
  # Seeded fits only: which seed-redraw scheme the generator actually ran
  # ("tilted", or "srs" -- requested or fallen back to; the reason rides
  # along when it was a fallback). NULL on unseeded fits.
  estimate$seed_redraw <- attr(reps, "seed_redraw")
  estimate$seed_redraw_reason <- attr(reps, "seed_redraw_reason")
  estimate
}

# --- methods ----------------------------------------------------------------

#' Confidence intervals for a bootstrapped RDS estimate
#'
#' @param object A bootstrapped estimate from [hcg_bootstrap()] or
#'   [lb_bootstrap()], or an aggregated estimate from [rds_aggregate()].
#' @param parm Levels to return; all of them when missing.
#' @param level Confidence level.
#' @param ci_type `"normal"` or `"percentile"`, as in [hcg_bootstrap()].
#'   Defaults to the type the object was made with. The replicates are stored
#'   on the object, so either type is available at any `level` without
#'   re-running the bootstrap.
#' @param ... Must be empty. An argument that matches nothing is an error
#'   and is not silently ignored, because an ignored `ci_type` or `level`
#'   would return a different interval from the one asked for.
#' @return A two-column matrix of lower and upper limits.
#' @examples
#' data(rdsmadrona)
#' est <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)
#' set.seed(1)
#' est <- hcg_bootstrap(est, n_samples = 50)
#' confint(est)
#' confint(est, ci_type = "percentile", level = 0.9)
#' @export
confint.rds_estimate <- function(object, parm, level = 0.95,
                                 ci_type = object$ci_type %||% "normal",
                                 ...) {
  .check_dots_empty("confint", ...)
  if (is.null(object[["se"]])) {
    stop("this estimate has no standard error yet. Run hcg_bootstrap() on it first.",
         call. = FALSE)
  }
  ci_type <- match.arg(ci_type, c("normal", "percentile"))
  # Recomputed rather than read off `$ci` so that `level` and `ci_type` work.
  # At the default 0.95 the normal one agrees with `$ci` to the rounding in
  # 1.96 vs qnorm(0.975).
  ci <- .bootstrap_ci(object$estimate, object$se, object$replicates,
                      type = ci_type, level = level,
                      categorical = .is_categorical(object))
  a <- (1 - level) / 2
  colnames(ci) <- paste0(format(100 * c(a, 1 - a), trim = TRUE), " %")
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
    subset_label = object$subset_label, subset_share = object$subset_share,
    n_missing = object$n_missing,
    estimator = object$recipe$estimator %||% "hcg",
    pooled_groups = object$pooled_groups,
    # `[["se"]]`, not `$se`: `$` partial-matches, so on an un-bootstrapped
    # estimate `$se` silently returns any other field whose name starts with
    # "se" (it returned `seed_design_declared` on 2026-08-05, making summary
    # and print report a bootstrap that never ran). Exact matching here and at
    # every other presence-sensitive `se` read in the package.
    se = object[["se"]], ci = object$ci,
    ci_type = object$ci_type %||% "normal", deff = object$deff,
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
as.data.frame.summary.rds_estimate <- function(x, ...) {
  .estimate_table(x$estimate, x[["se"]], x$ci, x$deff, x$n_eff)
}

#' @export
print.summary.rds_estimate <- function(x, ...) {
  cat(sprintf("RDS estimate (%s)\n",
              switch(x$estimator, hcg = "homophily configuration graph",
                     ss = "successive sampling", x$estimator)))
  cat(sprintf("  n = %d", x$n))
  n_miss <- x$n_missing %||% x$n_excluded
  if (n_miss) cat(sprintf("  (%d with a missing outcome)", n_miss))
  cat(sprintf("   population size = %s",
              if (is.null(x$population_size)) "Assumed large"
              else format(x$population_size)))
  cat("\n")
  .cat_subset(x)
  if (is.null(x[["se"]])) {
    cat("\nEstimate:\n"); print(round(x$estimate, 4))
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
  cat("\n", .ci_footer(x$ci_type, !identical(x$outcome_type, "continuous")),
      "\n", sep = "")
  cat("deff is bootstrap variance over the SRS variance at the same n;",
      "\nn_eff is n / deff.\n")
  invisible(x)
}
