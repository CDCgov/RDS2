# The latent bottleneck bootstrap: the m^2-color replicate world.
#
# THE CONTRACT IS studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md, sections
# 1-2, equations (M1)-(M7) and (B-a). This file implements exactly that and
# nothing else; any change to the METHOD changes that document first. The
# research implementation it was ported from
# (studies/empirical_calibration/R/arma_boot_s.R, with .stationary from
# arma_boot_m.R) stays where it is as history.
#
# PORT FIDELITY. The arithmetic below is deliberately in the research code's
# operation order -- same loop nesting, same kronecker assembly, same update
# form -- because R-LB1 (LB_MIGRATION_PLAN.md section 5d) asserts that the
# package reproduces the research code's estimates. Reordering an arithmetic
# expression here can flip a sample.int draw downstream through a 1-ulp
# change in a probability, exactly as the degree-table QUIRK note in
# hcg-replicates.R records. Refactor for clarity only with that gate green.
#
# Everything here is a pure function of small (m x m or m^2 x m^2) matrices.
# The collapse map (.lb_collapse) is in C++ (src/lb_collapse.cpp) since
# 2026-10-06: profiling showed it at 97% of .lb_fit's runtime. The R version
# is kept as .lb_collapse_r, the test oracle, and is not called in production.
#
# Colors are indexed (g - 1) * m + z throughout: group-major, home-minor.
# `gidx <- rep(1:m, each = m)` is the color -> group map and appears at every
# site that collapses the color chain back to groups.

# Stationary law of a finite irreducible chain, by a direct linear solve:
# pi^T (I - P) = 0 with sum(pi) = 1 (last equation replaced by the
# normalization). Used for BOTH the m x m theta-hat chain (giving mu-hat) and
# the m^2 x m^2 color chain (giving pi_K), so it lives here rather than in
# either caller.
#
# Until 2026-10-06 this was 150 power-iteration steps, defended as a "frozen
# constant". That rationale was wrong: a fixed step count is not a convergence
# criterion. The color chain has eigenvalue r (the latent retention), so the
# error after 150 steps is r^150: 1e-15 at r = 0.8, 3e-8 at r = 0.9, 9e-5 at
# r = 0.95, and the 1e-8 fixed-point tolerance downstream was then enforced
# against a target wrong in the fourth decimal exactly where the rate search
# ends up on homophilous networks. The solve is exact (agreement with R's
# solve() to 1e-16 at every rate) and 3x faster. Canonical doc section 9 and
# M4/M6 were updated first; AI_LESSONS section 19 records the trap.
#
# A singular system means the chain is not irreducible, which the callers'
# contracts exclude (the color chain is irreducible iff theta-hat is); that is
# an error here, never a substituted answer.
.lb_stationary <- function(P) {
  n <- nrow(P)
  A <- t(diag(n) - P)
  A[n, ] <- 1
  p <- tryCatch(solve(A, c(rep(0, n - 1), 1)), error = function(e) NULL)
  if (is.null(p) || any(!is.finite(p))) {
    stop(".lb_stationary: the chain has no unique stationary law (not irreducible)",
         call. = FALSE)
  }
  as.numeric(p)
}

# (M2) the emission tilt. W[z, g] = sqrt(a_z) * delta_gz / mu_g + 1 - sqrt(a_z),
# the likelihood-ratio form of "a home-z node shows group z with probability
# sqrt(a_z), else draws a fresh group from mu".
#
# Rows are homes, columns are groups. At a_z = 0 the row is all ones (home z
# tilts nothing); at a_z = 1 it is the point mass on g = z rescaled by 1/mu_z.
.lb_W <- function(a, mu) {
  m <- length(mu)
  sa <- sqrt(a)
  W <- matrix(rep(1 - sa, m), m, m)          # rows z: (1 - sqrt(a_z))
  diag(W) <- diag(W) + sa / mu
  W
}

# (B-a) the home posterior P(z | g) = mu_z W[z, g] / sum_z' mu_z' W[z', g].
# Columns are groups and sum to 1: column g is the distribution of a node's
# home given that it shows group g. This is what colors the observed sample.
.lb_posterior <- function(a, mu) {
  W <- .lb_W(a, mu)
  P <- W * mu                                # mu_z W[z, g]
  sweep(P, 2, colSums(P), "/")
}

# (M3) one recruitment step from color (g, z) to (g', z').
#
#   K[(g,z) -> (g',z')] = L(z,z') * ts[g,g'] * W[z',g'] / norm(g,z'),
#   norm(g, z') = sum_h ts[g,h] W[z',h] = (ts %*% t(W))[g, z']
#
# The normalizer is computed from W itself rather than from a scalar-fidelity
# shortcut: with heterogeneous amplitudes the shortcut is simply wrong, and
# the research code carries the same note.
#
# Row-stochasticity holds by construction (T-LB1): summing a row over (g',z')
# factors into sum_z' L(z,z') = 1 times sum_g' ts[g,g'] W[z',g'] / norm(g,z')
# = 1, the second by the definition of norm.
.lb_build_K <- function(ts, L, W) {
  m <- nrow(ts)
  norm <- ts %*% t(W)
  K <- matrix(0, m * m, m * m)
  for (gp in 1:m) for (zp in 1:m)
    K[, (gp - 1) * m + zp] <-
      W[zp, gp] * kronecker(ts[, gp] / norm[, zp], L[, zp])
  K
}

# (M4)-(M5) the collapse constraint: find the row-stochastic base kernel
# theta-star whose color chain, collapsed at stationarity, reproduces
# theta-hat exactly.
#
#   C(ts)[g,h] = sum_z (pi_K(g,z) / sum_z'' pi_K(g,z'')) *
#                sum_z' K[(g,z) -> (h,z')]   =!=   theta-hat[g,h]
#
# solved by the multiplicative iteration ts <- rownorm(ts * theta-hat / C(ts)),
# started at theta-hat or a warm start, tol 1e-8, at most 2000 iterations.
#
# THE BUDGET WAS 300 UNTIL 2026-10-07. A 12,816-probe synthetic sweep (canonical
# doc M5) found 133 misses of 300 and no non-convergence: every miss converged,
# the slowest in-box case at 2,026 passes, all with amplitudes at the 0.99
# ceiling. The misses were being SKIPPED by .lb_fit's rate search (a null
# candidate is dropped, only all-null is a failure), so the search was
# silently losing candidate rates. 2000 clears every in-box miss seen; the
# extra passes cost nothing except in the slow cases that need them.
#
# THIS IS WHERE LAG-1 EXACTNESS COMES FROM. Every world the amplitude search
# visits satisfies (M4) to 1e-8, so the latent layer moves lags >= 2 and
# leaves the fitted one-step mixing alone (canonical doc section 8).
#
# FAILURE IS RETURNED, NEVER SUBSTITUTED (AI_LESSONS section 1): a non-finite
# iterate, a non-positive row sum, or exhausting maxit all return NULL and the
# caller reports a method failure. There is deliberately no "fall back to
# theta-hat" branch -- that would silently swap the replicate world for a
# different one and report a latent-layer SE computed from a world without a
# latent layer.
#
# THE C > 0 GUARD (`ifelse(C > 0, theta / C, 1)`) is inherited verbatim from
# the research code and is load-bearing only where theta-hat has a structural
# zero: there C[g,h] is 0, theta/C is 0/0 = NaN, and the guard holds that
# entry of ts fixed instead. Its trigger is exactly "the collapsed chain puts
# no mass on a transition", which for a positive theta-hat[g,h] would be a
# genuine pathology -- A-LB4 (structural zeros, near-reducible theta-hat)
# exists to measure how often that second case fires. Preserved as-is for
# R-LB1; do not "clean up" into a plain division.
# (M4) the collapse map C(theta-star): the colour chain's own
# stationary-collapsed one-step mixing. Extracted so the SOLVER and any
# VERIFIER share one implementation -- a second copy of this equation would
# drift the moment either is touched (AI_LESSONS section 4). Returns NULL on
# a non-finite kernel or a non-irreducible chain, which the solver treats as
# failure.
#
# Implemented in C++ (src/lb_collapse.cpp) with an exact stationary law; see
# the header note. The R implementation below, .lb_collapse_r, is the test
# oracle that the C++ is checked against (test-lb-kernel.R) and is the only
# sanctioned second copy.
.lb_collapse <- function(ts, mu, a, r) {
  out <- lb_collapse_cpp(ts, mu, a, r, want_kernel = FALSE)
  if (!isTRUE(out$ok) || any(!is.finite(out$C))) return(NULL)
  out$C
}

.lb_collapse_r <- function(ts, mu, a, r) {
  m <- nrow(ts)
  L <- r * diag(m) + (1 - r) * matrix(mu, m, m, byrow = TRUE)   # (M1)
  W <- .lb_W(a, mu)
  gidx <- rep(1:m, each = m)
  K <- .lb_build_K(ts, L, W)
  if (any(!is.finite(K))) return(NULL)
  piK <- .lb_stationary(K)
  C <- matrix(0, m, m)
  for (g in 1:m) {
    i <- which(gidx == g)
    wgt <- piK[i] / sum(piK[i])
    for (h in 1:m)
      C[g, h] <- sum(wgt * rowSums(K[i, which(gidx == h), drop = FALSE]))
  }
  if (any(!is.finite(C))) return(NULL)
  C
}

.lb_theta_star <- function(theta, mu, a, r, tol = 1e-8, maxit = 2000L,
                           warm = NULL) {
  ts <- if (is.null(warm)) theta else warm
  for (it in seq_len(maxit)) {
    C <- .lb_collapse(ts, mu, a, r)
    if (is.null(C)) return(NULL)
    if (max(abs(C - theta)) < tol) return(ts)
    ts <- ts * ifelse(C > 0, theta / C, 1)
    rs <- rowSums(ts)
    if (any(!is.finite(rs)) || any(rs <= 0)) return(NULL)
    ts <- ts / rs
  }
  NULL
}

# Solve the fixed point (unless a solved `ts` is handed in) and assemble the
# kernel. Returns NULL on fixed-point failure, propagating it upward.
.lb_kernel <- function(a, r, theta, mu, ts = NULL, warm = NULL) {
  m <- nrow(theta)
  if (is.null(ts)) ts <- .lb_theta_star(theta, mu, a, r, warm = warm)
  if (is.null(ts)) return(NULL)
  L <- r * diag(m) + (1 - r) * matrix(mu, m, m, byrow = TRUE)   # (M1)
  W <- .lb_W(a, mu)
  list(K = .lb_build_K(ts, L, W), ts = ts, W = W)
}

# (M6) per-group standardized indicator autocorrelation of the constructed
# chain, one row per requested lag, one column per group:
#
#   rho_k(g) = (P^(k)_gg - pi_g^2) / (pi_g (1 - pi_g)),
#   P^(k)_gg = sum_{z,z'} pi_K(g,z) K^k[(g,z) -> (g,z')],  pi_g = sum_z pi_K(g,z).
#
# (M7) NESTING: at max(a) < 1e-8 the homes are invisible, theta-star is
# theta-hat, and this reduces to the closed form on the theta-hat chain,
#
#   rho_k(g) = (mu_g (theta^k)_gg - mu_g^2) / (mu_g (1 - mu_g)).
#
# The a == 0 branch below computes that closed form DIRECTLY rather than by
# running the m^2 machinery at a = 0. The two agree (T-LB3 asserts it), and
# taking the shortcut is what makes the all-zero branch cheap -- but note it
# also means the nested path never touches .lb_theta_star, so a fixed-point
# bug cannot hide behind the nesting test alone.
.lb_chain_acf <- function(a, r, theta, mu, lags = c(2L, 3L),
                          ts = NULL, warm = NULL) {
  m <- nrow(theta)
  if (max(a) < 1e-8) {
    piG <- mu; Pk <- theta
    out <- matrix(NA_real_, length(lags), m); li <- 1L
    for (k in seq_len(max(lags))) {
      if (k > 1) Pk <- Pk %*% theta
      if (k %in% lags) {
        out[li, ] <- (diag(Pk) * piG - piG^2) / (piG * (1 - piG)); li <- li + 1L
      }
    }
    return(list(acf = out, ts = theta))
  }
  kb <- .lb_kernel(a, r, theta, mu, ts = ts, warm = warm)
  if (is.null(kb)) return(NULL)
  K <- kb$K
  piK <- .lb_stationary(K)
  gidx <- rep(1:m, each = m)
  piG <- as.numeric(tapply(piK, gidx, sum))
  Pk <- K
  out <- matrix(NA_real_, length(lags), m); li <- 1L
  for (k in seq_len(max(lags))) {
    if (k > 1) Pk <- Pk %*% K
    if (k %in% lags) {
      Pgg <- vapply(1:m, function(g) {
        i <- which(gidx == g)
        sum(piK[i] * rowSums(Pk[i, i, drop = FALSE]))
      }, numeric(1))
      out[li, ] <- (Pgg - piG^2) / (piG * (1 - piG)); li <- li + 1L
    }
  }
  list(acf = out, ts = kb$ts)
}
