# Ported from prototypes/test_weights.R -- the successive-sampling weight
# machinery (ss_inclusion_mc / ss_inclusion_exact / ss_inclusion_normal /
# ss_inclusion_weights). No RDS dependency; no blocks dropped.
#
# check() is defined in helper-battery.R and turns each assertion into one
# named testthat test.

cat("=== W1: analytic 3-unit example (2 x deg 1, 1 x deg 2), n = 2 ===\n")
# Enumeration: pi(deg1) = 7/12, pi(deg2) = 5/6 (see file header / hand check).
ex <- ss_inclusion_exact(c(1, 2), c(2L, 1L), 2)
check("W1 exact matches closed-form 7/12, 5/6",
      max(abs(ex - c(7 / 12, 5 / 6))) < 1e-4,
      sprintf("%.6f %.6f", ex[1], ex[2]))
check("W1 inclusion probabilities sum to n (sum pi_d * K_d = 2)",
      abs(sum(ex * c(2, 1)) - 2) < 1e-3)

cat("\n=== W2: exact vs Monte Carlo across sampling fractions ===\n")
set.seed(1)
deg <- 1:15
base <- as.integer(round(300 * dexp(deg, 0.15) / sum(dexp(deg, 0.15))))
base[base < 1] <- 1L
scenarios <- list(
  list(K = base * 100L, n = 50L),   # n/N ~ 0.002
  list(K = base * 3L,   n = 200L),  # n/N ~ 0.07
  list(K = base,        n = 200L),  # n/N ~ 0.22
  list(K = base,        n = 240L)   # n/N ~ 0.80
)
reps <- 40000L
for (s in scenarios) {
  ex <- ss_inclusion_exact(deg, s$K, s$n)
  set.seed(7)
  mc <- ss_inclusion_mc(deg, s$K, s$n, reps)
  mc_se <- max(sqrt(pmax(mc * (1 - mc), 0) / reps))
  frac <- s$n / sum(s$K)
  check(sprintf("W2 n/N=%.3f: exact sums to n (%.3f)", frac, sum(ex * s$K)),
        abs(sum(ex * s$K) - s$n) < 1e-3 * s$n)
  check(sprintf("W2 n/N=%.3f: exact within MC noise of MC", frac),
        max(abs(ex - mc)) < 5 * mc_se + 1e-4,
        sprintf("max|ex-MC|=%.4f, 5*MC_se=%.4f", max(abs(ex - mc)), 5 * mc_se))
}

cat("\n=== W3: determinism (exact) vs Monte Carlo noise ===\n")
e1 <- ss_inclusion_exact(deg, base, 200L)
e2 <- ss_inclusion_exact(deg, base, 200L)
set.seed(1); m1 <- ss_inclusion_mc(deg, base, 200L, 20000L)
set.seed(2); m2 <- ss_inclusion_mc(deg, base, 200L, 20000L)
check("W3 exact is bit-for-bit reproducible", max(abs(e1 - e2)) == 0)
check("W3 Monte Carlo varies run to run", max(abs(m1 - m2)) > 0,
      sprintf("MC run-to-run diff %.2e", max(abs(m1 - m2))))

cat("\n=== W4: monotonicity and census limit ===\n")
ex <- ss_inclusion_exact(deg, base, 200L)
check("W4 inclusion probability increases with degree", all(diff(ex) >= -1e-9))
census <- ss_inclusion_exact(deg, base, sum(base))
check("W4 n = N gives inclusion probability 1 for every class",
      all(abs(census - 1) < 1e-9))

cat("\n=== W5: ss_inclusion_weights end to end, from a fitted degree distribution ===\n")
# Fit K with ss_degree_mle, then weights from it.
set.seed(3)
population <- rep(deg, base)
draw_ppswor <- function(pop, n) {
  avail <- rep(TRUE, length(pop)); out <- integer(n)
  for (i in seq_len(n)) {
    j <- sample.int(length(pop), 1, prob = ifelse(avail, pop, 0))
    out[i] <- pop[j]; avail[j] <- FALSE
  }
  out
}
sample_deg <- draw_ppswor(population, 150L)
# RETARGETED from ss_degree_mle (removed with the NPMLE in Phase 0) to
# ss_fixed_point. The block only needs a fitted population degree table to
# feed ss_inclusion_weights, and both estimators return degree_value/population_count.
fit <- ss_fixed_point(sample_deg, population_size = sum(base))
w_exact <- ss_inclusion_weights(sample_deg, fit$degree_value, fit$population_count,
                      method = "exact")
w_mc <- ss_inclusion_weights(sample_deg, fit$degree_value, fit$population_count,
                   method = "mc", replicates = 40000L)
check("W5 weights are positive and finite",
      all(is.finite(w_exact$weights)) && all(w_exact$weights > 0))
check("W5 exact and MC weights agree",
      max(abs(w_exact$weights - w_mc$weights) / w_mc$weights) < 0.02,
      sprintf("max rel diff %.3f",
              max(abs(w_exact$weights - w_mc$weights) / w_mc$weights)))
# Higher degree -> higher inclusion -> lower weight.
check("W5 weight decreases with degree",
      cor(sample_deg, w_exact$weights) < 0)

cat("\n=== W6: fast Normal/Edgeworth method (bootstrap-ready) ===\n")
# The Normal/Edgeworth error is a CLT error ~ O(1/N): sub-1e-6 for N >~ 1500,
# but a small-N high-fraction resonance can reach ~1e-2 (SS_WEIGHTS.md section 7).
# Tolerance reflects that: tight for large N, looser for small-N high fraction.
for (s in scenarios) {
  nm <- ss_inclusion_normal(deg, s$K, s$n)
  exq <- ss_inclusion_exact(deg, s$K, s$n)
  frac <- s$n / sum(s$K)
  tol <- if (sum(s$K) >= 1500 || frac <= 0.6) 1e-4 else 1.5e-2
  check(sprintf("W6 n/N=%.3f N=%d: normal matches exact (tol %.0e)",
                frac, sum(s$K), tol),
        max(abs(nm - exq)) < tol,
        sprintf("max|normal-exact| = %.6f", max(abs(nm - exq))))
}
# Large-population sanity: uniformly excellent across all fractions.
K_ok <- as.integer(round(4000 * dexp(deg, 0.2) / sum(dexp(deg, 0.2)))) + 1L
big_err <- max(sapply(c(0.1, 0.5, 0.8), function(f) {
  n <- round(f * sum(K_ok))
  max(abs(ss_inclusion_normal(deg, K_ok, n) - ss_inclusion_exact(deg, K_ok, n)))
}))
check("W6 N>=1500: normal matches exact to <1e-5 at all fractions",
      big_err < 1e-5, sprintf("max = %.2e", big_err))
# Sub-millisecond, constant in n (use a valid n < N, here n/N = 0.3).
K_big <- base * 20L
n_big <- as.integer(round(0.3 * sum(K_big)))
per_call_ms <- as.numeric(system.time(
  for (i in 1:1000) ss_inclusion_normal(deg, K_big, n_big)
)[3]) / 1000 * 1000
check("W6 sub-millisecond per call (bootstrap-ready)", per_call_ms < 1.0,
      sprintf("%.3f ms/call, n=%d, N=%d", per_call_ms, n_big, sum(K_big)))
