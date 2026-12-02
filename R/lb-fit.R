# The latent bottleneck bootstrap: the (m + 1)-parameter profile fit.
#
# THE CONTRACT IS studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md section 4,
# steps F1-F4, revised 2026-10-06. Ported originally from arma_s_fit in
# studies/empirical_calibration/R/arma_boot_s.R.
#
# Two tiers:
#
#   a_g   per group, chosen at fixed r to minimize the lag-2 misfit
#           SSE2(a) = sum_{g in L} (e2_g - e2mod_g(a, r))^2
#         over the box [0, 0.99]^L, L the live set (groups with positive
#         sample excess). The multiplicative step is the primary move; a
#         coordinate sweep is the fallback. See "WHAT CHANGED" below.
#   r     one rate shared by all homes, profiled on the pair-count-weighted
#         combined lag-2 + lag-3 misfit (F-c).
#
# NO DEBIT, NO PENALTY, NO SHRINKAGE. The fitted `a` and `r` go to the
# bootstrap untouched; the only weighting anywhere is the inverse-variance
# weighting of the two lags in the rate score. Earlier variants that shrank
# or debited the parameters are in ARMA_BOOTSTRAP.md as history and are NOT
# to be reintroduced without a measurement that kills the clean baseline.
#
# WHAT CHANGED ON 2026-10-06, AND WHY (measured on 629 real-sample fits from
# the empirical panel, 7 networks x 100 seeds, scratch files lbfit_expB*.rds):
#
#   1. The multiplicative step a_g <- a_g * clamp(e2_g / e2mod_g, 1/3, 3) was
#      ASSUMED to converge. It hit its 100-pass budget in 8.9% of fits, and
#      46 of those 56 were limit cycles (sign of the step flipping on most
#      late passes, SSE2 at pass 100 worse than at pass 50). Its fixed point,
#      every group's OWN ratio equal to one, is also not a minimizer of SSE2
#      when amplitudes interact through theta-star and the stationary law
#      (cross-group effects measured at 0.3-1.7x the own effect): in 22% of
#      fits the step was an ASCENT direction for SSE2 while a descent
#      direction was available. Worked example: email seed 400060056, where
#      the gradient and the step disagree in sign on one group.
#      NOW: a step is accepted only if SSE2 decreases; otherwise it is halved
#      in log space up to 6 times; if no step length descends, one
#      Gauss-Seidel sweep of exact one-dimensional minimizations
#      (stats::optimize over [0, 0.99], each live group in turn, holding the
#      others) replaces it. SSE2 is nonincreasing BY CONSTRUCTION, and every
#      termination is a root (full-step test), a coordinate-wise stationary
#      point (sweep moved nothing), or a reported budget. Non-stationary
#      terminations fell from 47.7% to the tolerance floor (the ~25% still
#      flagged by a 1e-6 gradient floor have SSE2 ~ 1e-9).
#   2. Convergence is judged on the PROPOSED full step, not the accepted one:
#      a 1/64 step accepted by backtracking can be below tol while the ratios
#      are still 1% off.
#   3. When the loop converges with a group at the 0.99 cap (target
#      unreachable) or skipped (model excess <= 1e-10), one TERMINAL sweep
#      checks that the remaining groups are coordinate-wise stationary given
#      the pinned one; it moved something in 16% of fits.
#   4. Rate scoring on lag 3 alone chose rates at which the lag-2 targets were
#      unreachable (the amplitude cap bound in 46% of fits; email seed
#      400060073: target +0.303, model ceiling +0.066 at the chosen r = 0.49
#      against +0.34 at r = 0.95). NOW the score is the pair-count-weighted
#      sum of SSE2 and SSE3 (inverse-variance weights up to a common factor,
#      since a pair correlation near zero has variance ~ 1/n_pairs). Measured:
#      lag-2 miss median 0.0174 -> 0.0095, 90th percentile 0.087 -> 0.048,
#      fits within sampling noise 88% -> 97%, lag-2 miss larger in 2 of 629.
#   5. The refinement window's floor was 0.05, below the 0.15 grid floor, and
#      3.2% of fits selected r in [0.07, 0.15), where the latent layer is
#      inert (its lag-2 contribution scales with r^2) and the lag-3 SSE
#      happened to be small. The floor is now min(r_grid).
#
# What remains, correctly: targets above the model's ceiling at every rate
# (sampling noise in a lag-2 correlation from a few hundred pairs reaches
# 0.3). Those end with a group at the cap and are reported in `diag`, never
# forced.
#
# Returns, on success:
#   ok        TRUE
#   a         amplitude vector, length m, in [0, 0.99], 0 off the live set
#   r         the profiled rate, NA under all-zero
#   capped    TRUE iff r landed above 0.949 (the search's upper edge)
#   all_zero  TRUE iff the live set was empty
#   sse2, sse3, score   the achieved lag-2 misfit, lag-3 misfit and weighted
#             score at (a, r); NA under all-zero
#   w2, w3    the lag weights used in the score
#   ts        the solved theta-star at (a, r)
#   diag      list: passes, loop_state ("full_step", "sweep_converged",
#             "pass_cap", "sweep_cap"), pass_cap, sweep_cap, n_backtracked,
#             n_sweeps, term_sweep_ran, term_sweep_moved, at_cap (live groups
#             at 0.99 with upward pull: target unreachable), skipped (live
#             groups with model excess <= 1e-10 on the final pass), resid2
#             (lag-2 residual over the live set), max_abs_resid2
# and on failure list(ok = FALSE, reason = ...). ALL-ZERO IS A SUCCESS, NOT A
# FAILURE: the sample shows no lag-2 excess over what the fitted chain
# predicts, so the method nests to the standard bootstrap. Only a mechanical
# breakdown, the fixed point failing at every candidate rate, is a failure,
# and it is reported rather than substituted.
#
# The amplitudes are NOT point-identified (different `a` vectors reproduce
# the same lag-2 excesses; measured 2026-08-05); `a` is a nuisance parameter
# of the replicate model, reported as a diagnostic, never as an estimate.
#
# TWO CONSTANTS, ONE VALUE, DO NOT MERGE THEM. `tol` is the convergence
# tolerance on the proposed amplitude step. The 1e-4 inside F2's initializer
# is the amplitude FLOOR. Same digits, different meanings.
.lb_fit <- function(moments, theta, mu, r_grid = seq(0.15, 0.95, by = 0.10),
                    r_refine = 0.02, iters = 100L, tol = 1e-4,
                    max_halvings = 6L, max_sweeps = 20L) {

  m <- nrow(theta)
  tgt2 <- moments$e2
  tgt3 <- moments$e3
  base2 <- moments$chain2
  base3 <- moments$chain3
  live <- moments$live

  # F3's lag weights: pooled pair counts per lag (grandparent + sibling at
  # lag 2, great-grandparent + avuncular at lag 3), normalized. Equal weights
  # when the counts are absent (exact-moment inputs in the tests).
  np <- moments$n_pairs
  n2 <- sum(np[intersect(names(np), c("grandparent", "sibling"))], na.rm = TRUE)
  n3 <- sum(np[intersect(names(np), c("ggp", "avuncular"))], na.rm = TRUE)
  if (!is.finite(n2 + n3) || n2 + n3 <= 0) { n2 <- 1; n3 <- 1 }
  w2 <- n2 / (n2 + n3); w3 <- n3 / (n2 + n3)

  # F1. No live group -> nothing for the latent layer to explain.
  if (!length(live)) {
    return(list(ok = TRUE, a = rep(0, m), r = NA_real_, capped = FALSE,
                all_zero = TRUE, sse2 = NA_real_, sse3 = NA_real_,
                score = NA_real_, w2 = w2, w3 = w3, diag = NULL))
  }

  sse2_of <- function(mod2) sum((tgt2[live] - mod2[live])^2)
  model2 <- function(a, r, ts) {
    ca <- .lb_chain_acf(a, r, theta, mu, ts = NULL, warm = ts)
    if (is.null(ca)) return(NULL)
    list(ts = ca$ts, mod2 = ca$acf[1, ] - base2)
  }

  # F2. Amplitude solve at fixed r: minimize SSE2 over the box.
  fit_at_r <- function(r, warm_ts = NULL) {
    a <- rep(0, m)
    a[live] <- pmin(0.99, pmax(1e-4, tgt2[live] / r^2))   # 1e-4 is the FLOOR
    cur <- model2(a, r, warm_ts)
    if (is.null(cur)) return(NULL)
    ts <- cur$ts; mod2 <- cur$mod2; sse <- sse2_of(mod2)
    passes <- 0L; n_bt <- 0L; n_sweeps <- 0L
    exit <- NA_character_; term_sweep_ran <- FALSE; term_sweep_moved <- FALSE
    skipped <- integer(0); upd <- rep(1, m)

    # One Gauss-Seidel sweep: exact 1-D minimization of SSE2 over each live
    # a_k in [0, 0.99], the others held at their current values and each
    # result applied immediately. A coordinate result is accepted only if it
    # does not increase SSE2 (optimize's local minimum can sit marginally
    # above the incumbent through the warm start), so the sweep is monotone.
    sweep <- function(a, ts, sse) {
      a0 <- a
      for (k in live) {
        obj <- function(v) {
          aa <- a; aa[k] <- v
          mm <- model2(aa, r, ts)
          # a failed kernel solve is a large finite penalty, not Inf: optimize()
          # warns on Inf and SSE2 itself is bounded by 4 * |live|
          if (is.null(mm)) 1e6 else sse2_of(mm$mod2)
        }
        o <- stats::optimize(obj, c(0, 0.99), tol = 1e-6)
        if (o$objective < 1e6 && o$objective <= sse) {
          a[k] <- min(0.99, max(0, o$minimum))
          mm <- model2(a, r, ts)
          if (!is.null(mm)) { ts <- mm$ts; sse <- sse2_of(mm$mod2) }
        }
      }
      list(a = a, ts = ts, sse = sse, moved = max(abs(a - a0)))
    }

    for (it in seq_len(iters)) {
      passes <- it
      skipped <- live[!(mod2[live] > 1e-10)]
      upd <- rep(1, m)
      upd[live] <- ifelse(mod2[live] > 1e-10,
                          pmin(3, pmax(1 / 3, tgt2[live] / mod2[live])), 1)
      a_prop <- pmin(0.99, a * upd)

      # Convergence on the PROPOSED full step (change 2). A group at the cap
      # with upward pull, or a skipped group, contributes a zero step; the
      # terminal sweep (change 3) then asks whether the others are stationary
      # given it.
      if (max(abs(a_prop[live] - a[live])) < tol) {
        if (any(a[live] >= 0.99 - 1e-9) || length(skipped)) {
          term_sweep_ran <- TRUE
          if (n_sweeps >= max_sweeps) { exit <- "sweep_cap"; break }
          sw <- sweep(a, ts, sse); n_sweeps <- n_sweeps + 1L
          if (sw$moved > tol) {
            term_sweep_moved <- TRUE
            a <- sw$a; ts <- sw$ts; sse <- sw$sse
            cur <- model2(a, r, ts); if (is.null(cur)) return(NULL)
            ts <- cur$ts; mod2 <- cur$mod2
            next
          }
        }
        exit <- "full_step"; break
      }

      # Backtracking along the multiplicative direction (change 1): accept
      # the first of the full step and up to max_halvings log-space halvings
      # that lowers SSE2. A live amplitude driven to exactly 0 by a sweep has
      # ratio 1 (it cannot move multiplicatively) rather than 0/0.
      ratio <- rep(1, m)
      ratio[live] <- ifelse(a[live] > 0, a_prop[live] / a[live], 1)
      accepted <- FALSE
      for (h in 0:max_halvings) {
        # h = 0 is a_prop itself; the halvings are clamped back into the box,
        # since a * (a_prop / a) can land a rounding error above 0.99
        a_try <- if (h == 0) a_prop else pmin(0.99, pmax(0, a * ratio^(1 / 2^h)))
        a_try[-live] <- 0
        tr <- model2(a_try, r, ts)
        if (is.null(tr)) next
        sse_try <- sse2_of(tr$mod2)
        if (sse_try < sse - 1e-12) {
          if (h >= 1) n_bt <- n_bt + 1L
          a <- a_try; ts <- tr$ts; mod2 <- tr$mod2; sse <- sse_try; accepted <- TRUE
          break
        }
      }
      if (!accepted) {
        # No step length descends: the direction is wrong (cross-group
        # coupling) or the point is already a constrained minimum. One sweep
        # settles which.
        if (n_sweeps >= max_sweeps) { exit <- "sweep_cap"; break }
        sw <- sweep(a, ts, sse); n_sweeps <- n_sweeps + 1L
        a <- sw$a; ts <- sw$ts; sse <- sw$sse
        cur <- model2(a, r, ts); if (is.null(cur)) return(NULL)
        ts <- cur$ts; mod2 <- cur$mod2
        if (sw$moved < tol) { exit <- "sweep_converged"; break }
      }
    }
    if (is.na(exit)) exit <- "pass_cap"

    # F3. Score this rate (change 4): pair-count-weighted lag-2 + lag-3
    # misfit over the live set. A minimum-distance criterion, not a
    # likelihood; no inference is drawn from its curvature.
    ca <- .lb_chain_acf(a, r, theta, mu, warm = ts)
    if (is.null(ca)) return(NULL)
    mod2f <- ca$acf[1, ] - base2
    mod3 <- ca$acf[2, ] - base3
    sse2 <- sse2_of(mod2f)
    sse3 <- sum((tgt3[live] - mod3[live])^2)
    resid2 <- tgt2[live] - mod2f[live]
    list(a = a, sse2 = sse2, sse3 = sse3, score = w2 * sse2 + w3 * sse3, ts = ca$ts,
         diag = list(r = r, passes = passes, loop_state = exit,
                     pass_cap = exit == "pass_cap", sweep_cap = exit == "sweep_cap",
                     n_backtracked = n_bt, n_sweeps = n_sweeps,
                     term_sweep_ran = term_sweep_ran, term_sweep_moved = term_sweep_moved,
                     at_cap = live[a[live] >= 0.99 - 1e-12 & upd[live] >= 1],
                     skipped = skipped,
                     resid2 = resid2, max_abs_resid2 = max(abs(resid2))))
  }

  # F4. Grid, then refine. The grid walk warm-starts theta-star from the
  # previous rate's solution (rates visited in increasing order); the refine
  # pass warm-starts every candidate from the incumbent. A candidate that
  # fails the fixed point is SKIPPED, not substituted; only the total absence
  # of a feasible candidate is a failure. The refinement floor is the grid
  # minimum (change 5).
  best <- NULL; best_r <- NA_real_
  ts <- NULL
  for (r in r_grid) {
    f <- fit_at_r(r, warm_ts = ts)
    if (is.null(f)) next
    ts <- f$ts
    if (is.null(best) || f$score < best$score) { best <- f; best_r <- r }
  }
  if (is.null(best)) {
    return(list(ok = FALSE, reason = "fixed point failed at every candidate rate"))
  }
  for (r in unique(pmin(max(r_grid), pmax(min(r_grid),
        seq(best_r - 0.08, best_r + 0.08, by = r_refine))))) {
    f <- fit_at_r(r, warm_ts = best$ts)
    if (!is.null(f) && f$score < best$score) { best <- f; best_r <- r }
  }

  # `capped` flags that the profile ran into the upper edge of the rate
  # domain: the data wanted more tail persistence than the search allows.
  # `ts` IS THE SOLVED theta-star AT (a, r) -- returned, not discarded (a
  # redundant cold re-solve failed on 359 of 28,000 panel sims in 2026-08).
  list(ok = TRUE, a = best$a, r = best_r, capped = best_r > 0.949,
       all_zero = FALSE, sse2 = best$sse2, sse3 = best$sse3, score = best$score,
       w2 = w2, w3 = w3, ts = best$ts, diag = best$diag)
}
