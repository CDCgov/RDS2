# T-LB7 and the fit procedure's contracts. LB_MIGRATION_PLAN.md section 5a;
# steps F1-F4 of studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md.
#
# ------------------------------------------------------------------------
# T-LB7 IS NOT THE TEST THE PLAN ORIGINALLY SPECIFIED, and the difference is
# deliberate. The plan asked for "moments generated FROM the model are
# recovered by F2 (amplitudes at fixed r, to iteration tolerance)". Measured
# 2026-08-05 on 172 realistic configurations (m 2-4, homophily 2-8x diagonal
# dominance, r in [0.55, 0.90], exact model moments, no sampling noise):
#
#                                   iters = 12    iters = 30   iters = 100
#     moment residual   median        2.2e-4        1.9e-5        1.4e-5
#                       90th pct      1.6e-3        2.2e-4        6.6e-5
#     |a_hat - a_true|  median        0.0222        0.0013        0.0006
#                       90th pct      0.2744        0.2381        0.2403
#     hit the iteration cap          127 / 172                    5 / 172
#
# Two separate things are going on, and only one is a budget question:
#
#   1. The frozen budget of 12 passes is about half the median requirement
#      (20; third quartile 28). At 12 the solve is stopped early, not
#      diverging -- raising the budget collapses the median moment residual
#      by ~16x and the median amplitude error by ~35x.
#   2. The amplitudes are NOT point-identified. The 90th-percentile amplitude
#      error barely moves with the budget (0.274 -> 0.240) while its moment
#      residual falls to ~1e-5: extra iterations match the targets better
#      WITHOUT pinning `a`. Different amplitude vectors reproduce the same
#      lag-2 excesses.
#
# So "F2 recovers a_true" is false, for two independent reasons, and writing
# a loose tolerance to make it pass would assert something untrue about the
# method. What IS exactly true is the fixed-point property below: at the
# truth, the model excess equals the target and the update multiplier is
# exactly 1 (measured 96/96, worst deviation 0.0000). That is the sharp
# reading of (F-b) and it is what T-LB7a asserts.
#
# RESOLVED (author's ruling, 2026-08-05): the budget was RAISED from 12 to
# 100 and the convergence tolerance became a parameter. Effect 1 above is
# therefore largely gone; effect 2 (non-identifiability) is untouched by any
# budget and remains the reason a_true is not asserted. Measured cost of the
# change, medians over 12 fits per m:
#
#     m        iters=12   iters=100   ratio    residual 12 -> 100
#     2          0.268s      0.281s    1.0x    9.9e-07 -> 9.9e-07
#     3          1.335s      2.764s    2.1x    2.2e-04 -> 2.5e-05
#     4          2.014s      2.883s    1.4x    1.6e-04 -> 1.5e-05
#     6          6.797s      9.284s    1.4x    1.4e-04 -> 2.7e-05
#
# -- far below the 100/12 the raw budget suggests, because the iteration
# exits on convergence. The fit runs once per bootstrap call, outside the
# replicate loop.
#
# THE PANEL AND ACCEPTANCE SUITE PREDATE THIS and were produced at 12; they
# must be re-pinned before their numbers are compared against current code
# (LBB_PANEL_RESULTS.md, R-LB2/R-LB3).
# ------------------------------------------------------------------------

rand_theta <- function(m, diag_boost = 3) {
  th <- matrix(runif(m * m, 0.05, 1), m, m)
  diag(th) <- diag(th) + runif(m, 0, diag_boost)
  th / rowSums(th)
}

# A moments object carrying the model's OWN exact excesses at (a, r) -- no
# sampling, no Monte Carlo. This is what "generated from the model" means.
exact_moments <- function(a, r, th, mu) {
  m <- nrow(th)
  bs <- RDS2:::.lb_chain_acf(rep(0, m), 0.5, th, mu)$acf
  ac <- RDS2:::.lb_chain_acf(a, r, th, mu)$acf
  e2 <- ac[1, ] - bs[1, ]
  list(rho2 = ac[1, ], rho3 = ac[2, ], chain2 = bs[1, ], chain3 = bs[2, ],
       e2 = e2, e3 = ac[2, ] - bs[2, ],
       live = which(is.finite(e2) & e2 > 0))
}

test_that("T-LB7a the true amplitudes are an exact fixed point of (F-b)", {
  set.seed(909)
  n_checked <- 0L
  for (trial in 1:40) {
    m <- sample(2:4, 1)
    th <- rand_theta(m)
    mu <- RDS2:::.lb_stationary(th)
    a <- round(runif(m, 0.05, 0.85), 2)
    r <- round(runif(1, 0.25, 0.90), 2)
    mom <- exact_moments(a, r, th, mu)
    live <- mom$live
    if (!length(live) || !all(a[live] > 0)) next
    n_checked <- n_checked + 1L

    # The F2 update at a == a_true: model excess equals the target, so the
    # multiplicative correction is exactly 1 and the iterate does not move.
    ca <- RDS2:::.lb_chain_acf(a, r, th, mu)
    mod2 <- ca$acf[1, ] - mom$chain2
    expect_equal(mod2[live], mom$e2[live], tolerance = 1e-9)
    ratio <- mom$e2[live] / mod2[live]
    expect_equal(unname(ratio), rep(1, length(live)), tolerance = 1e-6)
  }
  expect_gt(n_checked, 20L)          # precondition: the loop did real work
})

test_that("T-LB7b F4 recovers the rate from exact moments", {
  # The rate IS well identified by the lag-3 residuals even where the
  # amplitudes are not. Tolerance is the search's own resolution: a 0.10 grid
  # refined at 0.02.
  set.seed(1010)
  errs <- c()
  for (trial in 1:12) {
    m <- 3L
    th <- rand_theta(m)
    mu <- RDS2:::.lb_stationary(th)
    a <- round(runif(m, 0.20, 0.80), 2)
    r <- round(runif(1, 0.35, 0.85), 2)
    mom <- exact_moments(a, r, th, mu)
    if (length(mom$live) < 2L || !all(a[mom$live] > 0)) next
    fit <- RDS2:::.lb_fit(mom, th, mu)
    expect_true(fit$ok)
    if (isTRUE(fit$all_zero)) next
    errs <- c(errs, abs(fit$r - r))
  }
  expect_gt(length(errs), 5L)        # precondition
  expect_lt(stats::median(errs), 0.06)
})

test_that("T-LB7c the fitted world matches the lag-2 targets", {
  # Characterization, not aspiration: the bounds are the measured ones with
  # headroom, so a regression that degrades the solve fails here. Tightened
  # when the budget rose from 12 to 100 -- leaving the old, looser bounds in
  # place would have let the solve silently regress back to 12-iteration
  # quality while still passing.
  set.seed(1111)
  resids <- c()
  for (trial in 1:30) {
    m <- sample(2:4, 1)
    th <- rand_theta(m)
    mu <- RDS2:::.lb_stationary(th)
    a <- round(runif(m, 0.05, 0.85), 2)
    r <- round(runif(1, 0.55, 0.90), 2)
    mom <- exact_moments(a, r, th, mu)
    if (!length(mom$live) || !all(a[mom$live] > 0)) next
    fit <- RDS2:::.lb_fit(mom, th, mu, r_grid = r)
    if (!isTRUE(fit$ok) || isTRUE(fit$all_zero)) next
    ca <- RDS2:::.lb_chain_acf(fit$a, fit$r, th, mu)
    resids <- c(resids, max(abs((ca$acf[1, ] - mom$chain2)[mom$live] -
                                  mom$e2[mom$live])))
  }
  expect_gt(length(resids), 10L)     # precondition
  # measured at iters = 100 on this exact loop and seed (n = 27):
  #   median 9.0e-06   90th 4.7e-05   max 8.4e-03
  # The max is the non-identified tail that no budget closes, so it keeps a
  # loose bound; the median is bounded ~50x tighter than the old 12-iteration
  # value of 2.2e-4, which is what makes a regression to that behaviour fail.
  expect_lt(stats::median(resids), 5e-5)
  expect_lt(max(resids), 0.05)
})

test_that("F1 all-zero nesting is a normal output, not a failure", {
  set.seed(1212)
  th <- rand_theta(3L)
  mu <- RDS2:::.lb_stationary(th)
  # every excess non-positive -> empty live set
  mom <- list(rho2 = c(0, 0, 0), rho3 = c(0, 0, 0),
              chain2 = c(0.1, 0.1, 0.1), chain3 = c(0.05, 0.05, 0.05),
              e2 = c(-0.1, -0.1, -0.1), e3 = c(-0.05, -0.05, -0.05),
              live = integer(0))
  fit <- RDS2:::.lb_fit(mom, th, mu)
  expect_true(fit$ok)
  expect_true(fit$all_zero)
  expect_equal(fit$a, rep(0, 3))
  expect_true(is.na(fit$r))          # the rate is unidentified, not defaulted
  expect_false(fit$capped)

  # a single non-positive excess only zeroes THAT group (per-group autonomy)
  mom2 <- mom
  mom2$e2 <- c(0.05, -0.1, 0.03)
  mom2$live <- c(1L, 3L)
  fit2 <- RDS2:::.lb_fit(mom2, th, mu)
  expect_true(fit2$ok)
  expect_false(fit2$all_zero)
  expect_equal(fit2$a[2], 0)
  expect_true(all(fit2$a[c(1, 3)] >= 0))
})

test_that("amplitudes stay inside their domain and `capped` flags the edge", {
  set.seed(1313)
  for (trial in 1:10) {
    m <- sample(2:4, 1)
    th <- rand_theta(m)
    mu <- RDS2:::.lb_stationary(th)
    a <- round(runif(m, 0.10, 0.90), 2)
    r <- round(runif(1, 0.20, 0.90), 2)
    mom <- exact_moments(a, r, th, mu)
    if (!length(mom$live)) next
    fit <- RDS2:::.lb_fit(mom, th, mu)
    if (!isTRUE(fit$ok) || isTRUE(fit$all_zero)) next
    expect_true(all(fit$a >= 0 & fit$a <= 0.99))
    expect_equal(fit$a[setdiff(seq_len(m), mom$live)],
                 rep(0, m - length(mom$live)))
    expect_true(fit$r >= 0.15 && fit$r <= 0.95)   # refinement floor is the grid minimum (2026-10-06)
    expect_equal(fit$capped, fit$r > 0.949)
  }
})

test_that("a fit that cannot solve the fixed point anywhere is reported", {
  # Not substituted, not silently nested: ok = FALSE with a reason.
  th <- matrix(c(0.5, 0.5, 0.5, 0.5), 2, 2)
  mu <- RDS2:::.lb_stationary(th)
  mom <- list(chain2 = c(0, 0), chain3 = c(0, 0),
              e2 = c(0.2, 0.2), e3 = c(0.1, 0.1), live = 1:2)
  # a degenerate mu component makes W non-finite, so every candidate fails
  bad_mu <- c(0, 1)
  fit <- RDS2:::.lb_fit(mom, th, bad_mu)
  expect_false(isTRUE(fit$ok))
  expect_true(is.character(fit$reason))
  expect_match(fit$reason, "fixed point")
})


# ------------------------------------------------------------------------
# 2026-10-06 revision of F2-F4: backtracking, coordinate sweeps, full-step
# convergence, weighted lag-2 + lag-3 rate score, grid-floor refinement.
# ------------------------------------------------------------------------

test_that("the amplitude solve never increases the lag-2 misfit and reports how it ended", {
  set.seed(2024)
  n_checked <- 0L
  for (trial in 1:12) {
    m <- sample(2:4, 1)
    th <- rand_theta(m); mu <- RDS2:::.lb_stationary(th)
    a <- round(runif(m, 0.10, 0.90), 2); r <- round(runif(1, 0.30, 0.90), 2)
    mom <- exact_moments(a, r, th, mu)
    if (!length(mom$live)) next
    # perturb the targets so the exact root need not exist: the solve must
    # still end at a root, a coordinate-wise stationary point, or a budget
    mom$e2[mom$live] <- mom$e2[mom$live] * runif(length(mom$live), 0.5, 2)
    fit <- RDS2:::.lb_fit(mom, th, mu)
    if (!isTRUE(fit$ok) || isTRUE(fit$all_zero)) next
    n_checked <- n_checked + 1L
    expect_true(fit$diag$loop_state %in% c("full_step", "sweep_converged", "pass_cap", "sweep_cap"))
    expect_true(all(fit$a >= 0 & fit$a <= 0.99))
    # the misfit at the returned point is no worse than at the initializer
    a0 <- rep(0, m); a0[mom$live] <- pmin(0.99, pmax(1e-4, mom$e2[mom$live] / fit$r^2))
    ca0 <- RDS2:::.lb_chain_acf(a0, fit$r, th, mu)
    sse0 <- sum((mom$e2[mom$live] - (ca0$acf[1, ] - mom$chain2)[mom$live])^2)
    expect_lte(fit$sse2, sse0 + 1e-12)
    expect_equal(fit$score, fit$w2 * fit$sse2 + fit$w3 * fit$sse3, tolerance = 1e-12)
    expect_true(fit$r >= 0.15 - 1e-12)
  }
  expect_gt(n_checked, 6L)
})

test_that("the rate score weights the two lags by their pair counts", {
  set.seed(2025)
  th <- rand_theta(3L); mu <- RDS2:::.lb_stationary(th)
  mom <- exact_moments(c(0.4, 0.3, 0.5), 0.6, th, mu)
  skip_if(length(mom$live) < 2L)
  mom$n_pairs <- c(grandparent = 300, sibling = 100, ggp = 200, avuncular = 400)
  fit <- RDS2:::.lb_fit(mom, th, mu)
  expect_equal(fit$w2, 400 / 1000); expect_equal(fit$w3, 600 / 1000)
  mom$n_pairs <- NULL                              # exact-moment inputs: equal weights
  fit0 <- RDS2:::.lb_fit(mom, th, mu)
  expect_equal(fit0$w2, 0.5)
})

test_that("a target above the model's ceiling ends at the cap and is reported, not forced", {
  set.seed(2026)
  th <- rand_theta(3L); mu <- RDS2:::.lb_stationary(th)
  mom <- exact_moments(c(0.5, 0.5, 0.5), 0.5, th, mu)
  skip_if(length(mom$live) < 1L)
  mom$e2[mom$live] <- 0.9                          # unreachable lag-2 excess for every live group
  fit <- RDS2:::.lb_fit(mom, th, mu)
  expect_true(fit$ok)
  expect_true(length(fit$diag$at_cap) >= 1L)
  expect_true(all(fit$a[fit$diag$at_cap] >= 0.99 - 1e-9))
  expect_gt(fit$diag$max_abs_resid2, 0.1)
})
