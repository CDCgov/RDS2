# The latent bottleneck driver: standard errors from the coloured world.
#
# THE CONTRACT IS studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md section 5
# and LB_MIGRATION_PLAN.md sections 1 and 3. This file is to lb_replicates()
# what hcg_bootstrap() is to hcg_replicates(): it knows what the point
# estimate was, recomputes exactly that on each replicate, and turns the
# spread into a standard error.
#
# NO NEW CLASS, NO NEW METHODS. hcg_bootstrap() does not construct a bootstrap
# object -- it writes se/ci/deff/n_samples/replicates back into the
# rds_estimate and returns it. lb_bootstrap() does the same through the same
# .attach_bootstrap(), plus `$lb`. So print, summary, confint and coef work
# unchanged, and return parity is a field-level property rather than a
# parallel hierarchy to keep in step.

#' Latent bottleneck bootstrap standard errors
#'
#' A bootstrap for RDS estimates that corrects the standard HCG bootstrap's
#' tendency to understate uncertainty when recruitment carries correlation
#' beyond one step. Replicates are drawn from the fitted model augmented with
#' a latent "home" layer fitted to the recruitment tree's lag-2 and lag-3 pair
#' correlations; the fitted one-step mixing is reproduced exactly, so the
#' correction acts only at longer lags.
#'
#' @param estimate An estimate from [rds_estimate()], either method.
#' @param n_samples Number of bootstrap replicates.
#' @param parallel Fork the replicates across processes.
#' @param ncores Number of processes when `parallel = TRUE`.
#' @param hcg_params Named list of settings for the generating HCG fit; as
#'   [hcg_bootstrap()], only has an effect where that fit is constructed.
#' @param refit_nodes Quadrature nodes for the replicate refits.
#' @param allow_unidentified Override the identification refusals, exactly as
#'   in [hcg_bootstrap()].
#' @param ci_type `"normal"` (default) or `"percentile"`; exactly as in
#'   [hcg_bootstrap()], including the truncation of the normal interval to
#'   `[0, 1]` for a categorical outcome.
#' @param ... Passed to [hcg_replicates()].
#' @return The estimate object with `$se`, `$ci`, `$ci_type`, `$deff`,
#'   `$n_samples` and `$replicates` added, exactly as [hcg_bootstrap()] returns them, plus
#'   `$lb`: the fitted latent layer, a list of `a` (per-group amplitudes), `r`
#'   (the shared home persistence), `capped`, `all_zero` and `moments`.
#'
#'   `a` and `r` are nuisance parameters of the replicate world, fitted by
#'   minimum distance to the observed pair correlations. They are diagnostics,
#'   not estimates of population quantities, and no standard errors are
#'   defined for them.
#' @details
#' **When it reduces to [hcg_bootstrap()].** Where the sample shows no lag-2
#' correlation beyond what the fitted chain already implies, the latent layer
#' is inert (`$lb$all_zero`) and the replicate world is the standard one.
#' A group with no excess of its own gets amplitude zero regardless of the
#' others.
#'
#' **Refusals match [hcg_bootstrap()] exactly.** A fit whose groups are not
#' identified by the recruitment structure is refused here on the same
#' conditions, with the same `allow_unidentified` override. The latent layer
#' adds tail structure, never identification.
#' @seealso [hcg_bootstrap()] for the standard bootstrap, [lb_replicates()]
#'   for the generator layer.
#' @export
lb_bootstrap <- function(estimate, n_samples = 500, parallel = FALSE,
                         ncores = parallel::detectCores(),
                         hcg_params = list(), refit_nodes = NULL,
                         allow_unidentified = FALSE,
                         ci_type = c("normal", "percentile"), ...) {
  if (!inherits(estimate, "rds_estimate")) {
    stop("lb_bootstrap() takes an ESTIMATE from rds_estimate(); for replicate samples from a bare fit, the generator layer is lb_replicates().",
         call. = FALSE)
  }
  # Same validation, same message shape as hcg_bootstrap().
  if (!is.numeric(n_samples) || length(n_samples) != 1 || is.na(n_samples) ||
      n_samples < 2) {
    stop("`n_samples` must be a single number of at least 2; a standard error needs a spread to measure.",
         call. = FALSE)
  }
  n_samples <- as.integer(n_samples)
  ci_type <- match.arg(ci_type)
  .note_percentile_replicates(ci_type, n_samples)

  # Built before the generator for the same reason hcg_bootstrap() does it:
  # constructing the refit closure validates `refit_nodes`, and that error
  # should arrive before any generation work is paid for.
  refit_fun <- .bootstrap_refit(estimate, refit_nodes)
  gen <- .bootstrap_generator(estimate, hcg_params)

  # REFUSAL PARITY (LB_MIGRATION_PLAN.md section 3). The checks run HERE, on
  # the observed generating fit, through the same .check_identified() the
  # engine uses -- one implementation, so the two bootstraps cannot drift
  # apart. The coloured world lb_replicates() then builds is exempt (kernel
  # (M3) is constructed, not estimated), and that internal exemption must
  # never be read as accepting a fit the standard bootstrap would refuse.
  #
  # Parity here is a CONCLUSION, not a rule: there is no a priori reason to
  # refuse a fit LB could legitimately handle, but the refusals are statements
  # about the FIT's identification and the latent layer adds tail structure,
  # never identification -- so no such fit is known to exist. A demonstrated
  # counterexample reopens this.
  if (!allow_unidentified) {
    .check_fit_identified(gen, caller = "lb_bootstrap")
  }

  reps <- lb_replicates(gen, n_samples, fun = refit_fun,
                        parallel = parallel, ncores = ncores, ...)
  out <- .attach_bootstrap(estimate, reps, n_samples, ci_type)

  # The diagnostics ride alongside; they are deliberately NOT printed (see
  # LB_MIGRATION_PLAN.md decision 4), so print/summary output is identical to
  # the hcg_bootstrap path and T-LB13 pins that as a string comparison.
  out$lb <- attr(reps, "lb")
  out
}
