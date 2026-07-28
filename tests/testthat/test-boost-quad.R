# Ported from prototypes/test_boost_quad.R -- the adaptive Gauss-Kronrod
# (BH/Boost.Math) exact inclusion integrator.
#
# The original compared against a RETIRED fixed 800-node Simpson version
# compiled on the fly from prototypes/ss_exact_fixed_grid.cpp. That file is
# deleted in Phase 0 and sourceCpp() at test time would need a compiler, so
# its outputs are pinned in fixtures/rds-oracle.rds and asserted against as
# constants (marked PINNED). Only the wall-clock speed assertion is dropped.
#
# check() is defined in helper-battery.R.

oracle <- rds_oracle()


cat("=== B1: closed-form 3-unit example (truth 7/12, 5/6) ===\n")
bq <- ss_inclusion_exact(c(1, 2), c(2L, 1L), 2)
check("B1 boost matches closed form",
      max(abs(bq - c(7 / 12, 5 / 6))) < 1e-8,
      sprintf("%.8f %.8f, GK max_error %.1e",
              bq[1], bq[2], attr(bq, "max_error")))

cat("\n=== B2: agreement with fixed-grid exact + the sum identity ===\n")
deg <- 1:15
base <- as.integer(round(300 * dexp(deg, 0.15) / sum(dexp(deg, 0.15))))
base[base < 1] <- 1L
scenarios <- list(
  list(K = base * 100L, n = 50L,   label = "n/N~0.002"),
  list(K = base * 3L,   n = 200L,  label = "n/N~0.07"),
  list(K = base,        n = 200L,  label = "n/N~0.22"),
  list(K = base,        n = 240L,  label = "n/N~0.80"),
  list(K = base,        n = 295L,  label = "n/N~0.98 near census")
)
# Agreement tolerance 5e-5, not 1e-6: at high fraction the FIXED grid's own
# Simpson error is ~1e-5 (its sum identity deviates ~7e-4 absolute at
# n/N=0.8), while boost holds the identity to ~1e-10 -- adjudicated against
# 400k-rep Monte Carlo, boost is the more accurate of the two there.
for (s in scenarios) {
  bq <- ss_inclusion_exact(deg, s$K, s$n)
  ex <- oracle$fixed_b2[[s$label]]          # PINNED retired fixed grid
  sum_dev <- abs(sum(bq * s$K) - s$n) / s$n
  check(sprintf("B2 %s: boost agrees with fixed-grid exact", s$label),
        max(abs(bq - ex)) < 5e-5,
        sprintf("max diff %.2e", max(abs(bq - ex))))
  check(sprintf("B2 %s: sum identity", s$label),
        sum_dev < 1e-6,
        sprintf("rel dev %.1e, GK err %.1e, unique_t %d",
                sum_dev, attr(bq, "max_error"), attr(bq, "unique_t")))
}
# The identity check that separates them: boost's quadrature error should be
# no worse than the fixed grid's everywhere, and strictly better at high
# fraction.
sum_dev_of <- function(pi_hat, K, n) abs(sum(pi_hat * K) - n)
high <- scenarios[[4]]
check("B2 boost sum-identity error <= fixed-grid's at n/N~0.80",
      sum_dev_of(ss_inclusion_exact(deg, high$K, high$n), high$K, high$n) <
        sum_dev_of(oracle$fixed_b2[[high$label]], high$K, high$n),  # PINNED
      "boost ~1e-10 vs fixed ~7e-4 absolute")

cat("\n=== B3: evaluation counts -- does adaptivity + memoization pay? ===\n")
K2 <- base * 3L
n2 <- 200L
bq <- ss_inclusion_exact(deg, K2, n2)
cat(sprintf("  integrand calls: %d | unique t (shared convolutions): %d | fixed grid: 801\n",
            as.integer(attr(bq, "evaluations")),
            as.integer(attr(bq, "unique_t"))))
check("B3 shared-t memoization works (unique_t << integrand calls)",
      attr(bq, "unique_t") < 0.2 * attr(bq, "evaluations"),
      sprintf("sharing factor %.1fx",
              attr(bq, "evaluations") / attr(bq, "unique_t")))
check("B3 fewer convolutions than the 801-node fixed grid",
      attr(bq, "unique_t") < 801)

cat("\n=== B4: accuracy at large n (n = 2000) ===\n")
# The original block also timed boost against the fixed grid and asserted a
# speedup. That check is dropped: it needed the retired implementation live,
# and a wall-clock assertion is not a sound regression test. The accuracy
# comparison is kept against the pinned fixed-grid values.
sh <- dexp(1:20, 0.2) / sum(dexp(1:20, 0.2))
n <- 2000
N <- round(n / 0.2)
K <- as.integer(round(N * sh)); K[K < 1] <- 1L
bq <- ss_inclusion_exact(1:20, K, n)
check("B4 boost still matches fixed grid at n=2000",
      max(abs(bq - oracle$fixed_b4_2000)) < 1e-6,           # PINNED
      sprintf("max diff %.2e", max(abs(bq - oracle$fixed_b4_2000))))

cat("\n=== B5: agreement with Monte Carlo (independent ground truth) ===\n")
set.seed(9)
K3 <- base
n3 <- 200L
mc <- ss_inclusion_mc(deg, K3, n3, 60000L)
bq <- ss_inclusion_exact(deg, K3, n3)
mc_se <- max(sqrt(pmax(mc * (1 - mc), 0) / 60000))
check("B5 boost within MC noise of Monte Carlo",
      max(abs(bq - mc)) < 5 * mc_se + 1e-4,
      sprintf("max|boost-MC| %.4f, 5*MC_se %.4f", max(abs(bq - mc)), 5 * mc_se))
