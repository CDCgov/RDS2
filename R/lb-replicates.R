# The latent bottleneck generator: replicate samples from the m^2-colour world.
#
# THE CONTRACT IS studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md section 5,
# steps B1, B2 and B2-alt. Ported from arma_s_synth_fit / arma_s_bootstrap in
# studies/empirical_calibration/R/arma_boot_s.R.
#
# ONE ENGINE. This layer builds a colour-valued hand-built fit and hands it to
# hcg_replicates(); it does NOT contain any along-tree resampling of its own.
# Everything about depletion, degree tables, seed handling and the RNG
# contract is the engine's, unchanged. What is added here is (i) the latent
# layer that constructs the kernel, (ii) the per-replicate home draw, and
# (iii) the collapse back to the observed groups.

#' Replicate samples from the latent bottleneck world
#'
#' The generator layer of the latent bottleneck bootstrap: draws replicate
#' samples from a fitted HCG augmented with a latent "home" layer, and applies
#' `fun` to each. [lb_bootstrap()] is the driver built on it.
#'
#' @param fit A fitted HCG (or a fit-shaped list, as [hcg_replicates()]
#'   accepts).
#' @param n_samples Number of replicates.
#' @param fun Applied to each replicate data frame, which carries the ORIGINAL
#'   group levels -- the latent home is stripped before `fun` sees it. When
#'   the fit records a pre-recoding outcome (continuous values behind
#'   quantile bins, original labels behind a pooled rare group), replicates
#'   carry reconstructed original values in `outcome` with the fitted group
#'   in `outcome_group`, exactly as [hcg_replicates()] returns them.
#'   `NULL` returns the replicate frames themselves.
#' @param lb A fitted latent layer. `NULL` (default) fits one from `fit`.
#' @param ... Passed to [hcg_replicates()].
#' @return A list of `n_samples` results, with the fitted latent layer
#'   attached as the `"lb"` attribute.
#' @details
#' The replicate world is a chain on `m^2` colours `(group, home)` whose
#' collapsed one-step mixing reproduces the fitted transition matrix exactly,
#' so the latent layer adds correlation at lags 2 and above without disturbing
#' the fit. Where the sample shows no lag-2 excess the layer is inert and this
#' reduces exactly to [hcg_replicates()].
#'
#' Failures are reported, never substituted: a non-convergent fixed point or
#' an infeasible colour construction is an error, not a silent fallback to the
#' uncoloured world.
#' @seealso [hcg_replicates()] for the uncoloured generator.
#' @export
lb_replicates <- function(fit, n_samples, fun = NULL, lb = NULL, ...) {
  if (!is.numeric(n_samples) || length(n_samples) != 1 || is.na(n_samples) ||
      n_samples < 1) {
    stop("`n_samples` must be a single positive number.", call. = FALSE)
  }
  n_samples <- as.integer(n_samples)
  d <- fit$data
  if (is.null(d) || is.null(fit$theta) || is.null(fit$y_hat) ||
      is.null(fit$weights)) {
    stop("lb_replicates() needs a fit carrying `theta`, `y_hat`, `weights` and `data`; see hcg_replicates() for the hand-built fit contract.",
         call. = FALSE)
  }
  levels_g <- levels(factor(d$outcome))
  m <- length(levels_g)
  if (m < 2L) {
    stop("the latent bottleneck needs at least 2 outcome groups; with one group there is no transition structure to correct.",
         call. = FALSE)
  }
  theta <- as.matrix(fit$theta)
  mu <- .lb_stationary(theta)

  if (is.null(lb)) {
    mom <- .lb_moments(d, levels_g, theta, mu)
    lb <- .lb_fit(mom, theta, mu)
    lb$moments <- mom
  }
  if (!isTRUE(lb$ok)) {
    stop(sprintf("the latent bottleneck layer could not be fitted: %s.",
                 lb$reason %||% "unknown reason"), call. = FALSE)
  }

  # NAME THE PER-GROUP DIAGNOSTICS. `theta` carries no dimnames, so the group
  # order is positional throughout the layer -- correct, but it means an
  # unnamed amplitude vector cannot be checked against anything by the person
  # reading it. `$lb$a` is documented as per-group and reaches the user
  # through lb_bootstrap(); handing back a bare numeric there invites the
  # reader to guess the alignment. Named here, once, so every path (fitted or
  # caller-supplied, coloured or nested) returns the same shape.
  nm_g <- function(v) if (length(v) == m) stats::setNames(v, levels_g) else v
  lb$a <- nm_g(lb$a)
  if (!is.null(lb$moments)) {
    for (f in c("rho2", "rho3", "chain2", "chain3", "e2", "e3"))
      lb$moments[[f]] <- nm_g(lb$moments[[f]])
  }

  # B2-alt, the NESTED BRANCH. With every amplitude at zero the colour world
  # IS the theta-hat world, so there is nothing to construct: hand the
  # original fit to the engine unchanged. Taking this shortcut rather than
  # building an m^2 world at a == 0 is what makes the inert case free, and it
  # is exact -- T-LB3 pins theta* == theta-hat there.
  if (isTRUE(lb$all_zero)) {
    # Delegated whole: the engine's own attributes (retries,
    # reconstruction_fallbacks) come back untouched, which is exactly the
    # parity the coloured branch has to reconstruct by hand below.
    out <- hcg_replicates(fit, n_samples, fun = fun, ...)
    attr(out, "lb") <- lb
    return(out)
  }

  # The coloured fit built below carries the colour index as its outcome and
  # cannot carry `outcome_original`, so the ENGINE's reconstruction is inert
  # on this branch. A fit whose outcome was recoded (continuous bins, pooled
  # rare groups) would then return replicates holding bin or bucket LABELS,
  # and a downstream refit would silently estimate label proportions instead
  # of the user's quantity (measured 2026-08-16: lb SE 0.026 against hcg SE
  # 0.534 on a mean age of 31.9, deff 0.0049). So the reconstruction is
  # rebuilt HERE, applied at the collapse step from the same
  # (fitted group, degree) -> original-value table the engine uses -- the
  # home is latent structure of the replicate world, independent of the
  # original value given the fitted group, so collapsing first and then
  # reconstructing is the same operation the engine performs.
  recon_tab <- if (!is.null(d$outcome_original)) {
    .recon_table(d$outcome, d$degree, d$outcome_original)
  } else NULL

  # B1: build the kernel and home posterior from the ALREADY-SOLVED
  # theta-star.
  #
  # `.lb_fit()` solves the (M4) fixed point at the winning (a, r) and returns
  # it. theta-star IS the world -- .lb_build_K() is a pure function of it, and
  # L and W are closed forms of (r, mu) and (a, mu) -- so there is nothing to
  # recompute here. Re-solving from cold was a redundant second solve that
  # could fail where the search's own solve had succeeded: 359 of 28,000 panel
  # sims (2026-08-06), concentrated in cells with extremely skewed margins
  # where mu_g -> 0 makes W[z,g] = sqrt(a_z) delta/mu_g + ... ill-conditioned.
  # Every one of those had a converged solve thrown away.
  #
  # A caller-supplied `lb` need not carry `ts` (nothing stops a hand-built
  # one), so the solve remains available as a fallback.
  if (!is.null(lb$ts)) {
    # VERIFY, DO NOT TRUST. A theta-star that does not collapse onto this
    # fit's theta-hat would break lag-1 exactness -- the method's core claim --
    # SILENTLY, which is worse than the loud failure it replaces. Checked
    # through the same .lb_collapse() the solver uses, so there is one
    # implementation of (M4).
    C <- .lb_collapse(lb$ts, mu, lb$a, lb$r)
    if (is.null(C) || max(abs(C - theta)) > 1e-6) {
      stop("the supplied latent-layer theta-star does not collapse onto this fit's transition matrix; it does not belong to these amplitudes, this rate, or this fit.",
           call. = FALSE)
    }
  }
  kb <- .lb_kernel(lb$a, lb$r, theta, mu, ts = lb$ts)
  if (is.null(kb)) {
    stop("the latent bottleneck fixed point did not converge at the fitted amplitudes; no replicate world exists for this fit.",
         call. = FALSE)
  }
  pzg <- .lb_posterior(lb$a, mu)

  population_size <- sum(as.numeric(fit$group_size))
  y_hat <- as.numeric(fit$y_hat)

  # Colour labels are the colour INDEX, not a composed string.
  #
  # They used to be paste0(group, "|", home), collapsed back by stripping the
  # last "|"-segment. That silently corrupts any fit whose outcome levels
  # themselves contain "|": for levels c("A|low", "A|high"), the colour
  # ("A|high", "A|low") is labelled "A|high|A|low" and the strip yields
  # "A|high|A", which matches no level -- so EVERY row of EVERY replicate
  # came back NA. Measured 2026-08-05: 260 of 260 rows NA on a 3-level fit.
  # Reachable here, not hypothetical: this project's own hidden-block worlds
  # label outcomes "A|low"/"A|high".
  #
  # There is no separator that is safe by construction, so the fix is to stop
  # encoding structure in a string. The index carries it exactly:
  # colour = (g - 1) * m + z, and the group comes back by integer division.
  # Faster too -- no regex per replicate.
  colour <- as.character(seq_len(m * m))

  # Colour node shares and integer population counts. Shares are exact; the
  # counts are rounded with the largest colour absorbing the remainder so they
  # total N. A negative count means the construction is infeasible -- reported,
  # not clamped.
  shares <- numeric(m * m)
  for (g in seq_len(m)) for (z in seq_len(m))
    shares[(g - 1L) * m + z] <- y_hat[g] * pzg[z, g]
  counts <- round(shares * population_size)
  counts[which.max(counts)] <- counts[which.max(counts)] +
    (population_size - sum(counts))
  if (any(counts < 0)) {
    stop("the coloured replicate world has a negative population count; the fit's group shares and the latent posterior are jointly infeasible.",
         call. = FALSE)
  }

  gi <- match(as.character(d$outcome), levels_g)

  # THE HOMES ARE REDRAWN EVERY REPLICATE (B2.2), which is why the coloured
  # fit is rebuilt inside the loop rather than once outside it. Holding the
  # colouring fixed across replicates would condition on one realisation of
  # the latent field and understate the very variance the layer exists to add.
  #
  # Per-replicate seeds are drawn HERE, in the parent, exactly as
  # hcg_replicates() does it: the b-th replicate's stream is then a function
  # of the caller's set.seed() alone, not of the loop order or the core count.
  seeds <- sample.int(.Machine$integer.max, n_samples)

  # The seed declaration rides onto the coloured fit. Without this the
  # constructed fit would inherit the package default rather than the
  # estimate's own declaration, and a conditional analysis would silently
  # start resampling its seeds (the .ss_generator incident, AI_LESSONS 10).
  declared <- fit$seed_design_declared

  one <- function(b) {
    set.seed(seeds[b])
    z <- vapply(gi, function(g) sample.int(m, 1L, prob = pzg[, g]), integer(1))
    cf <- list(
      theta = kb$K,
      y_hat = stats::setNames(shares, colour),
      group_size = stats::setNames(counts, colour),
      weights = fit$weights,
      seed_weights = fit$seed_weights,
      seed_design_declared = declared,
      data = data.frame(
        id = d$id, recruiter_id = d$recruiter_id, degree = d$degree,
        outcome = factor(as.character((gi - 1L) * m + z), levels = colour),
        stringsAsFactors = FALSE))
    # allow_unidentified = TRUE is CONSTRUCTION-SPECIFIC and legitimate here:
    # kernel (M3) is built, not estimated, and has positive cross-colour mass
    # by construction, so the engine's identification checks would be asking
    # whether a matrix we wrote down is identified. The OBSERVED fit's checks
    # are the caller's responsibility (lb_bootstrap runs them at full parity
    # with hcg_bootstrap); this bypass must never be read as accepting a fit
    # the standard bootstrap would refuse.
    recon_fb <- 0L
    r <- hcg_replicates(cf, 1L, fun = function(rd) {
      # Collapse: drop the home by integer division, restore the observed
      # levels, and renumber `time` to the row order the engine emitted.
      # Exact for any level content -- see the colour-label note above.
      ci <- as.integer(as.character(rd$outcome))
      rd$outcome <- factor(levels_g[(ci - 1L) %/% m + 1L], levels = levels_g)
      rd$time <- seq_len(nrow(rd))
      if (!is.null(recon_tab)) {
        # Same output shape as the engine's own reconstruction: the fitted
        # group survives as `outcome_group`, `outcome` carries the drawn
        # original value. The `<<-` accumulator is safe because this inner
        # call is n_samples = 1 and therefore always serial.
        rec <- .recon_draw(rd$outcome, rd$degree, recon_tab)
        recon_fb <<- recon_fb + rec$n_fallback
        rd$outcome_group <- rd$outcome
        rd$outcome <- rec$value
      }
      if (is.null(fun)) rd else fun(rd)
    }, allow_unidentified = TRUE, ...)
    # The engine's per-call diagnostics ride back with the value. Discarding
    # them would silently drop `bootstrap_retries` and
    # `reconstruction_fallbacks` from lb_bootstrap()'s result -- a return-shape
    # divergence from hcg_bootstrap() that T-LB13 exists to catch.
    list(value = r[[1L]],
         retries = attr(r, "retries") %||% 0L,
         # The engine's own counter is inert here (the coloured fit has no
         # `outcome_original`); the collapse-step reconstruction above is
         # what counts.
         fallbacks = (attr(r, "reconstruction_fallbacks") %||% 0L) + recon_fb)
  }

  drawn <- lapply(seq_len(n_samples), one)
  out <- lapply(drawn, `[[`, "value")
  # INTEGER, matching what the engine emits: hcg_bootstrap writes these
  # straight onto the estimate, so a numeric here is a return-type divergence
  # from the standard bootstrap (T-LB13 compares class(), not just presence).
  attr(out, "retries") <-
    as.integer(sum(vapply(drawn, function(x) as.integer(x$retries),
                          integer(1))))
  attr(out, "reconstruction_fallbacks") <-
    as.integer(sum(vapply(drawn, function(x) as.integer(x$fallbacks),
                          integer(1))))
  attr(out, "lb") <- lb
  out
}
