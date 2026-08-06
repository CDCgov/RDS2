# The latent bottleneck bootstrap: the (m + 1)-parameter profile fit.
#
# THE CONTRACT IS studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md section 4,
# steps F1-F4. Ported from arma_s_fit in
# studies/empirical_calibration/R/arma_boot_s.R.
#
# Two tiers, each parameter on the strong side of its identification:
#
#   a_g   per group, solved to match that group's OWN lag-2 excess exactly
#         given r (F-b). Near-linear in the excess; no pooling, no borrowing.
#   r     singular -- one rate shared by all homes -- profiled on the raw,
#         unweighted lag-3 residuals of the live groups.
#
# NO DEBIT, NO PENALTY, NO RESIDUAL WEIGHTING. The frozen configuration is the
# bare identification structure: lag 1 is pinned exactly by the (M4) fixed
# point, lag 2 pins the amplitudes, lag 3 profiles the single rate. That the
# fitted `a` and `r` go to the bootstrap untouched is the design, validated by
# the clean-baseline suite; earlier variants that shrank or debited them are
# in ARMA_BOOTSTRAP.md as history and are NOT to be reintroduced without a
# measurement that kills the clean baseline.

# F1-F4. Inputs are the moment object from .lb_moments (carrying the excess
# targets and the live set), the fit's mixing matrix and its stationary law.
#
# Returns, on success:
#   ok        TRUE
#   a         amplitude vector, length m, in [0, 0.99], 0 off the live set
#   r         the profiled rate, NA under all-zero
#   capped    TRUE iff r landed above 0.949 (the search's upper edge)
#   all_zero  TRUE iff the live set was empty
#   sse3      the achieved lag-3 criterion, NA under all-zero
#
# and on failure list(ok = FALSE, reason = ...). ALL-ZERO IS A SUCCESS, NOT A
# FAILURE: it means the sample shows no lag-2 excess over what the fitted
# chain already predicts, so the method nests to the standard bootstrap. Only
# a mechanical breakdown -- the fixed point failing at every candidate rate --
# is a failure, and it is reported rather than substituted.
# THE AMPLITUDE BUDGET IS 100, RAISED FROM 12 (author's ruling, 2026-08-05),
# and the convergence tolerance is now a parameter rather than a literal.
#
# WHY. At 12 the solve was stopped EARLY, not diverging. Measured on 172
# realistic configurations (m 2-4, homophily 2-8x diagonal dominance,
# r in [0.55, 0.90], exact model moments, no sampling noise): median
# iterations to convergence 20, third quartile 28.5, against a budget of 12.
# 127 of 172 hit the cap. Raising to 100 leaves 5 of 172 still short.
#
#                                  iters = 12    iters = 30   iters = 100
#     moment residual  median        2.2e-4        1.9e-5        1.4e-5
#                      90th pct      1.6e-3        2.2e-4        6.6e-5
#     |a_hat - a_true| median        0.0222        0.0013        0.0006
#
# The cost argument is the author's and it is measured below (see the timing
# note in LB_MIGRATION_PLAN.md section 8): the fit runs ONCE per lb_bootstrap
# call, outside the replicate loop, and the iteration exits on convergence, so
# the typical cost multiple is ~20/12 rather than 100/12.
#
# WHAT RAISING IT DOES NOT FIX: the amplitudes are not point-identified. The
# 90th-percentile amplitude error barely moves with the budget (0.274 ->
# 0.240) while its moment residual falls to ~1e-5 -- different `a` vectors
# reproduce the same lag-2 excesses. That is why `a` is a nuisance parameter
# and is not exported.
#
# TWO CONSTANTS, ONE VALUE, DO NOT MERGE THEM. `tol` below is the CONVERGENCE
# tolerance on the amplitude step. The 1e-4 inside F2's initializer is the
# amplitude FLOOR (the smallest live amplitude the search will start from).
# They are written with the same digits and mean different things; changing
# one must not silently change the other.
.lb_fit <- function(moments, theta, mu, r_grid = seq(0.15, 0.95, by = 0.10),
                    r_refine = 0.02, iters = 100L, tol = 1e-4) {

  m <- nrow(theta)
  tgt2 <- moments$e2
  tgt3 <- moments$e3
  base2 <- moments$chain2
  base3 <- moments$chain3
  live <- moments$live

  # F1. No live group -> nothing for the latent layer to explain.
  if (!length(live)) {
    return(list(ok = TRUE, a = rep(0, m), r = NA_real_, capped = FALSE,
                all_zero = TRUE, sse3 = NA_real_))
  }

  # F2. Amplitude solve at fixed r.
  #
  # Initialize at the small-a approximation a_g ~ e_2,g / r^2 (the latent
  # layer's lag-2 contribution is the amplitude times the home chain's
  # two-step persistence), clamped into [1e-4, 0.99], then iterate the
  # multiplicative correction
  #
  #   a_g <- min(0.99, a_g * clamp(target_g / model_g, 1/3, 3))
  #
  # to convergence (max |delta a| < `tol`) or `iters` passes. The [1/3, 3]
  # clamp bounds a single step when model_g is near zero; the 1e-10 floor on
  # model_g skips the update entirely rather than dividing by it.
  #
  # The 1e-4 in the initializer below is the amplitude FLOOR, not `tol` --
  # see the header note. Do not replace it with `tol`.
  #
  # The fixed point is WARM-STARTED from the previous iterate's theta-star,
  # which is what makes this affordable: 12 amplitude passes x ~15 grid points
  # would otherwise each pay a cold 300-iteration solve.
  fit_at_r <- function(r, warm_ts = NULL) {
    a <- rep(0, m)
    a[live] <- pmin(0.99, pmax(1e-4, tgt2[live] / r^2))
    ts <- warm_ts
    for (it in seq_len(iters)) {
      ca <- .lb_chain_acf(a, r, theta, mu, ts = NULL, warm = ts)
      if (is.null(ca)) return(NULL)
      ts <- ca$ts
      mod2 <- ca$acf[1, ] - base2
      upd <- rep(1, m)
      upd[live] <- ifelse(mod2[live] > 1e-10,
                          pmin(3, pmax(1 / 3, tgt2[live] / mod2[live])), 1)
      a_new <- pmin(0.99, a * upd)
      if (max(abs(a_new - a)) < tol) { a <- a_new; break }
      a <- a_new
    }
    # F3. Score this rate by the raw unweighted lag-3 residuals of the live
    # groups. A minimum-distance criterion, NOT a likelihood: no inference is
    # drawn from its curvature, and nothing downstream reads sse3 except the
    # argmin below and the diagnostics.
    ca <- .lb_chain_acf(a, r, theta, mu, warm = ts)
    if (is.null(ca)) return(NULL)
    mod3 <- ca$acf[2, ] - base3
    sse3 <- sum((tgt3[live] - mod3[live])^2)
    list(a = a, sse3 = sse3, ts = ca$ts)
  }

  # F4. Grid, then refine. The grid walk warm-starts the fixed point from the
  # previous rate's solution (rates are visited in increasing order, so the
  # kernel moves smoothly); the refine pass warm-starts every candidate from
  # the incumbent best. A candidate that fails the fixed point is SKIPPED, not
  # substituted -- only the total absence of a feasible candidate is a failure.
  best <- NULL; best_r <- NA_real_
  ts <- NULL
  for (r in r_grid) {
    f <- fit_at_r(r, warm_ts = ts)
    if (is.null(f)) next
    ts <- f$ts
    if (is.null(best) || f$sse3 < best$sse3) { best <- f; best_r <- r }
  }
  if (is.null(best)) {
    return(list(ok = FALSE, reason = "fixed point failed at every candidate rate"))
  }
  for (r in unique(pmin(0.95, pmax(0.05,
        seq(best_r - 0.08, best_r + 0.08, by = r_refine))))) {
    f <- fit_at_r(r, warm_ts = best$ts)
    if (!is.null(f) && f$sse3 < best$sse3) { best <- f; best_r <- r }
  }

  # `capped` flags that the profile ran into the upper edge of the rate
  # domain: the data wanted more tail persistence than the search allows, so
  # the reported r is a boundary, not an interior optimum. Surfaced as a
  # diagnostic, never acted on automatically.
  # `ts` IS THE SOLVED theta-star AT (a, r) -- returned, not discarded.
  # B1 used to re-solve the fixed point from cold at exactly these
  # parameters, and that redundant second solve failed on 359 of 28,000
  # panel sims (2026-08-06) even though the search's own solve had already
  # converged. There is nothing to recompute: theta-star IS the world, and
  # .lb_build_K() is a pure function of it. `best$ts` comes from the final
  # .lb_chain_acf(a, r, ...) call inside fit_at_r, so it is the theta-star
  # that matches the `a` and `r` returned beside it -- lb_replicates()
  # verifies that against (M4) rather than trusting it.
  list(ok = TRUE, a = best$a, r = best_r, capped = best_r > 0.949,
       all_zero = FALSE, sse3 = best$sse3, ts = best$ts)
}
