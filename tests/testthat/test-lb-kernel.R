# T-LB1..T-LB5: the latent bottleneck's replicate world, tested as math.
# LB_MIGRATION_PLAN.md section 5a; the equations are
# studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md (M1)-(M7).
#
# Nothing here consumes RNG except the construction of random inputs, so every
# assertion is exact up to floating point -- tolerances below are numerical,
# never statistical, with the single exception of T-LB4 which is a Monte Carlo
# check and says so.

rand_theta <- function(m, diag_boost = 3) {
  th <- matrix(runif(m * m, 0.05, 1), m, m)
  diag(th) <- diag(th) + runif(m, 0, diag_boost)
  th / rowSums(th)
}

# The collapse map C(theta*) of (M4), recomputed independently of the solver
# so the fixed-point test is not checking the solver against itself.
collapse_of <- function(ts, mu, a, r) {
  m <- nrow(ts)
  L <- r * diag(m) + (1 - r) * matrix(mu, m, m, byrow = TRUE)
  W <- RDS2:::.lb_W(a, mu)
  K <- RDS2:::.lb_build_K(ts, L, W)
  piK <- RDS2:::.lb_stationary(K)
  gidx <- rep(1:m, each = m)
  C <- matrix(0, m, m)
  for (g in 1:m) {
    i <- which(gidx == g)
    wgt <- piK[i] / sum(piK[i])
    for (h in 1:m) C[g, h] <- sum(wgt * rowSums(K[i, which(gidx == h), drop = FALSE]))
  }
  C
}

test_that("T-LB1 the constructed kernel is row-stochastic", {
  set.seed(101)
  for (m in c(2L, 3L, 4L, 6L)) {
    for (rep in 1:5) {
      th <- rand_theta(m)
      mu <- RDS2:::.lb_stationary(th)
      a <- runif(m, 0, 0.99)
      a[sample.int(m, 1)] <- 0          # heterogeneous, including zeros
      r <- runif(1, 0.05, 0.95)
      L <- r * diag(m) + (1 - r) * matrix(mu, m, m, byrow = TRUE)
      W <- RDS2:::.lb_W(a, mu)
      K <- RDS2:::.lb_build_K(th, L, W)

      expect_equal(dim(K), c(m * m, m * m))
      expect_true(all(K >= 0))
      expect_equal(rowSums(K), rep(1, m * m), tolerance = 1e-12)
      # (M1) is itself a stochastic matrix -- the home marginal of the step
      expect_equal(rowSums(L), rep(1, m), tolerance = 1e-12)
    }
  }
})

test_that("T-LB2 the fixed point collapses onto theta-hat, from cold or warm", {
  set.seed(202)
  for (m in c(2L, 3L, 4L)) {
    th <- rand_theta(m)
    mu <- RDS2:::.lb_stationary(th)
    a <- runif(m, 0.1, 0.8)
    r <- 0.7

    cold <- RDS2:::.lb_theta_star(th, mu, a, r)
    expect_false(is.null(cold))
    expect_equal(rowSums(cold), rep(1, m), tolerance = 1e-10)

    # (M4) to the frozen tolerance -- this is where lag-1 exactness lives
    expect_lt(max(abs(collapse_of(cold, mu, a, r) - th)), 1e-8)

    # a warm start from a perturbed matrix reaches the same solution
    warm_from <- (cold + 0.15 * rand_theta(m))
    warm_from <- warm_from / rowSums(warm_from)
    warm <- RDS2:::.lb_theta_star(th, mu, a, r, warm = warm_from)
    expect_false(is.null(warm))
    expect_lt(max(abs(collapse_of(warm, mu, a, r) - th)), 1e-8)
    # both satisfy (M4); they agree far more tightly than the amplitude grid
    # ever resolves, which is the property the warm-started search relies on
    expect_lt(max(abs(warm - cold)), 1e-5)
  }
})

test_that("T-LB3 nesting: a == 0 gives theta* = theta-hat and the (M7) ACF", {
  set.seed(303)
  for (m in c(2L, 3L, 4L)) {
    th <- rand_theta(m)
    mu <- RDS2:::.lb_stationary(th)
    zero <- rep(0, m)

    # (M5) converges immediately: W is all ones, so C(theta-hat) == theta-hat
    expect_lt(max(abs(collapse_of(th, mu, zero, 0.5) - th)), 1e-8)
    ts <- RDS2:::.lb_theta_star(th, mu, zero, 0.5)
    expect_equal(ts, th)

    # (M7): the nested branch equals the closed form on the theta-hat chain
    got <- RDS2:::.lb_chain_acf(zero, 0.5, th, mu, lags = c(2L, 3L))$acf
    th2 <- th %*% th
    th3 <- th2 %*% th
    want <- rbind((diag(th2) * mu - mu^2) / (mu * (1 - mu)),
                  (diag(th3) * mu - mu^2) / (mu * (1 - mu)))
    expect_equal(got, want, tolerance = 1e-12)

    # and the rate is irrelevant when the homes are invisible
    expect_equal(RDS2:::.lb_chain_acf(zero, 0.05, th, mu)$acf, got)
    expect_equal(RDS2:::.lb_chain_acf(zero, 0.95, th, mu)$acf, got)
  }
})

test_that("T-LB4 the model ACF (M6) matches a brute-force chain simulation", {
  # The ONLY Monte Carlo assertion in this file. A long realization of the
  # colour chain is generated from K, the group indicator's lag-2/3
  # autocorrelation is measured directly, and (M6) must reproduce it.
  set.seed(404)
  m <- 3L
  th <- rand_theta(m)
  mu <- RDS2:::.lb_stationary(th)
  a <- c(0.6, 0.25, 0.0)
  r <- 0.75

  kb <- RDS2:::.lb_kernel(a, r, th, mu)
  expect_false(is.null(kb))
  K <- kb$K
  piK <- RDS2:::.lb_stationary(K)

  n <- 400000L
  s <- integer(n)
  s[1] <- sample.int(m * m, 1L, prob = piK)
  cum <- t(apply(K, 1, cumsum))
  u <- runif(n)
  for (i in 2:n) s[i] <- findInterval(u[i], cum[s[i - 1], ]) + 1L
  grp <- (s - 1L) %/% m + 1L

  model <- RDS2:::.lb_chain_acf(a, r, th, mu, lags = c(2L, 3L))$acf
  for (g in seq_len(m)) {
    y <- as.numeric(grp == g)
    for (k in c(2L, 3L)) {
      emp <- stats::cor(y[1:(n - k)], y[(k + 1):n])
      # MC standard error at this length is ~2e-3; 0.01 is ~5 sigma
      expect_equal(emp, model[if (k == 2L) 1 else 2, g], tolerance = 0.01)
    }
  }
})

test_that("T-LB5 reductions: the pure-latent base reproduces the binary kernel", {
  # The hidden-block parameters (studies/empirical_calibration/R/hidden_block.R):
  # a 50/50 latent context with P(outcome A | context low) = 0.9 and context
  # persistence 0.8. With no group structure in the base kernel -- every row
  # of theta* equal to mu, the PURE-LATENT world -- the emission solves as
  #
  #   P(show z | home z) = sqrt(a) + (1 - sqrt(a)) * mu_z = 0.9
  #   at mu_z = 0.5  =>  sqrt(a) = 0.8  =>  a = 0.64
  #
  # and the colour kernel's first row is exactly (.81, .01, .09, .09):
  # colours are (g - 1) * m + z, so (A,low) -> {(A,low), (A,high), (B,low),
  # (B,high)}. Each factor is checkable by hand:
  #   K[(A,low) -> (A,low)]  = L(low,low) * mu_A W[low,A] / norm = .9 * .9
  #   K[(A,low) -> (A,high)] = L(low,high) * mu_A W[high,A] / norm = .1 * .1
  m <- 2L
  mu <- c(0.5, 0.5)
  a <- c(0.64, 0.64)
  r <- 0.8
  ts <- matrix(mu, m, m, byrow = TRUE)          # pure latent: theta* == mu
  L <- r * diag(m) + (1 - r) * matrix(mu, m, m, byrow = TRUE)
  W <- RDS2:::.lb_W(a, mu)

  expect_equal(W, matrix(c(1.8, 0.2, 0.2, 1.8), 2, 2), tolerance = 1e-12)

  K <- RDS2:::.lb_build_K(ts, L, W)
  expect_equal(K[1, ], c(0.81, 0.01, 0.09, 0.09), tolerance = 1e-12)
  expect_equal(rowSums(K), rep(1, 4), tolerance = 1e-12)

  # Emission and posterior normalization identities, at general parameters.
  set.seed(505)
  for (mm in c(2L, 3L, 4L)) {
    th <- rand_theta(mm)
    muu <- RDS2:::.lb_stationary(th)
    aa <- runif(mm, 0, 0.99)
    Ww <- RDS2:::.lb_W(aa, muu)
    # each home's emission is a probability distribution over groups once
    # weighted by mu: sum_g mu_g W[z,g] = 1
    expect_equal(as.numeric(Ww %*% muu), rep(1, mm), tolerance = 1e-12)
    # (B-a) columns are the home posterior given the shown group
    P <- RDS2:::.lb_posterior(aa, muu)
    expect_equal(colSums(P), rep(1, mm), tolerance = 1e-12)
    expect_true(all(P >= 0))
    # at a == 0 the posterior is just mu, independent of the group shown
    P0 <- RDS2:::.lb_posterior(rep(0, mm), muu)
    expect_equal(P0, matrix(muu, mm, mm), tolerance = 1e-12)
  }
})

test_that("the stationary law solves pi P = pi exactly, including at high persistence", {
  # Replaced the frozen 150-step power iteration (2026-10-06): its error is
  # r^150, which is 9e-5 at r = 0.95. The direct solve must be exact at every
  # rate, for the m x m theta-hat chain and for the m^2 x m^2 color chain.
  set.seed(606)
  th <- rand_theta(4L)
  p <- RDS2:::.lb_stationary(th)
  expect_equal(sum(p), 1, tolerance = 1e-12)
  expect_equal(as.numeric(p %*% th), p, tolerance = 1e-12)
  mu <- p
  for (r in c(0.5, 0.95)) {
    a <- c(0.9, 0.3, 0.6, 0.8)
    L <- r * diag(4) + (1 - r) * matrix(mu, 4, 4, byrow = TRUE)
    K <- RDS2:::.lb_build_K(th, L, RDS2:::.lb_W(a, mu))
    piK <- RDS2:::.lb_stationary(K)
    expect_equal(sum(piK), 1, tolerance = 1e-12)
    expect_equal(as.numeric(piK %*% K), piK, tolerance = 1e-12)
  }
})

test_that("the C++ collapse matches the R reference implementation", {
  set.seed(607)
  for (m in 2:5) for (r in c(0.3, 0.6, 0.95)) {
    th <- rand_theta(m); mu <- RDS2:::.lb_stationary(th); a <- runif(m, 0, 0.97)
    expect_equal(RDS2:::.lb_collapse(th, mu, a, r), RDS2:::.lb_collapse_r(th, mu, a, r),
                 tolerance = 1e-12)
    ts <- matrix(runif(m * m), m); ts <- ts / rowSums(ts)
    expect_equal(RDS2:::.lb_collapse(ts, mu, a, r), RDS2:::.lb_collapse_r(ts, mu, a, r),
                 tolerance = 1e-12)
  }
})
