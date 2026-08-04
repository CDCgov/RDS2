# The joint dual-frame solver: regimes, invariants, and the limit ladder
# (SEED_CONDITIONING_PLAN2.md sections 5 and 7).

# A fixed heavy-ish sample with known seeds. Degrees include a seed at a
# degree no recruit shares (30), which is the constructed case for the
# add-one-back invariant.
sc_rec <- c(2, 2, 3, 3, 3, 4, 4, 5, 5, 6, 6, 7, 8, 9, 10, 12, 2, 3, 4, 5)
sc_seed <- c(4, 8, 30)
sc_deg <- c(sc_seed, sc_rec)
sc_is_seed <- c(rep(TRUE, 3), rep(FALSE, length(sc_rec)))
sc_N <- 400

test_that("argument regimes: the table in plan 2 section 1.2", {
  expect_error(
    ss_fixed_point(sc_deg, population_size = sc_N,
                   seed_weights = ifelse(sc_is_seed, 1, NA)),
    "without `seeds`")
  # seeds with no TRUE rows is legal (a group can be all recruits) and
  # degrades to the historical equation with the new fields; only the seeded
  # regime requires at least one seed.
  f_noseed <- ss_fixed_point(sc_deg, population_size = sc_N,
                             seeds = rep(FALSE, length(sc_deg)))
  expect_true(f_noseed$recipe$seeds_aware)
  expect_equal(sum(f_noseed$seed_count), 0)
  expect_equal(sum(f_noseed$population_count), sc_N)
  expect_error(
    ss_fixed_point(sc_deg, population_size = sc_N,
                   seeds = rep(FALSE, length(sc_deg)),
                   seed_weights = rep(NA_real_, length(sc_deg))),
    "marks no rows")
  expect_error(
    ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed,
                   seed_weights = rep(1, length(sc_deg))),
    "NA on every non-seed row")
  expect_error(
    ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed[-1]),
    "one entry per degree")
})

test_that("seeded engine at m = 0: legal exactly when the channel is pinned", {
  # Unpinned (the user-facing single-population call), the seeds' Hajek
  # numerator comes from the slice's own seeds and there are none: refuse.
  expect_error(
    ss_fixed_point(sc_deg, population_size = sc_N,
                   seeds = rep(FALSE, length(sc_deg)),
                   seed_weights = rep(NA_real_, length(sc_deg))),
    "marks no rows")
  # Pinned (block B handing over a group of a seeded fit that happens to
  # hold no seeds), m = 0 is well-defined: S = 0, every row is a recruit,
  # and the recruits still carry the imputed seed channel at the pinned
  # global rate. This crashed whole seeded hcg_exact fits until 2026-08-03.
  rate <- 0.02
  f <- ss_fixed_point(sc_deg, population_size = sc_N,
                      seeds = rep(FALSE, length(sc_deg)),
                      seed_weights = rep(NA_real_, length(sc_deg)),
                      seed_rate = rate, seed_scale = 0.05)
  expect_true(f$converged)
  expect_true(f$recipe$seeded)
  expect_equal(sum(f$seed_count), 0)
  expect_equal(sum(f$population_count), sc_N)
  expect_equal(sum(f$weights), sc_N)
  # The imputed seed channel is the pinned flat rate on every row -- the
  # reason a seedless group of a seeded fit must NOT fall back to the
  # conditioned regime, which would zero it.
  expect_equal(f$pi_T, rep(rate, length(sc_deg)))
  expect_true(all(f$pi > f$pi_T))
})

test_that("seeded hcg_exact runs when a group holds no seeds", {
  # Both seeds sit in group a; group b exists only among recruits. Block B
  # hands the seeded engine group b as an all-recruits slice with all-NA
  # weights and the globally pinned channel -- before the m = 0 pin this
  # crashed the whole fit ("seed_weights supplied but `seeds` marks no rows
  # as seeds").
  n <- 40
  id <- as.character(seq_len(n))
  rid <- c("x", "x", as.character(seq_len(n - 2) + 1L))   # chain: i <- i - 1
  outcome <- c("a", "a", rep(c("a", "b"), length.out = n - 2))
  degree <- rep(c(3, 5, 4, 6, 2), length.out = n)
  sw <- c(0.8, 1.2, rep(NA_real_, n - 2))
  # PRECONDITIONS: the configuration this test exists for. Group b is
  # sampled but seedless; both seeds are in group a.
  is_seed <- !(rid %in% id)
  expect_equal(which(is_seed), 1:2)
  expect_true(any(outcome == "b"))
  expect_true(all(outcome[is_seed] == "a"))
  fp <- hcg_exact(outcome = outcome, id = id, recruiter_id = rid,
                  degree = degree, time = seq_len(n),
                  population_size = 400, seed_weights = sw)
  expect_equal(sum(fp$y_hat), 1)
  expect_true(all(fp$y_hat > 0))
  db <- fp$degree_fits[["b"]]
  expect_true(db$recipe$seeded)
  expect_equal(sum(db$seed_count), 0)
  # Per-subject channels are on the group fit, aligned to its members in
  # row order (rds_weights reads them off), and the seedless group's
  # recruits carry a nonzero imputed seed channel at the global rate.
  expect_equal(length(db$pi_recruit), sum(outcome == "b"))
  expect_true(all(db$pi_T > 0))
})

test_that("conditioned solver: K = K' + S, floors, sums, pinned seeds", {
  f <- ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed)
  expect_true(f$converged)
  expect_equal(sum(f$population_count), sc_N)
  # Invariant 3: never below the observed combined distribution.
  nd_all <- as.numeric(table(factor(sc_deg, levels = f$degree_value)))
  expect_true(all(f$population_count >= nd_all - 1e-8))
  # Seed occupancy is carried exactly; a seed-only class (degree 30) holds
  # exactly its seed, since no recruit testifies to more.
  expect_equal(sum(f$seed_count), 3)
  expect_equal(f$population_count[f$degree_value == 30],
               f$seed_count[f$degree_value == 30])
  # E1: certainty units. Combined inclusion 1, weight exactly 1.
  expect_equal(f$pi[sc_is_seed], rep(1, 3))
  expect_equal(f$weights[sc_is_seed], rep(1, 3))
  # Weight total is N with no rescale, and recruit class sums reproduce the
  # pool.
  expect_equal(sum(f$weights), sc_N)
  # The seed at the unique degree still has a REAL recruitment channel.
  expect_gt(f$pi_recruit[sc_deg == 30][1], 0)
  expect_lt(f$pi_recruit[sc_deg == 30][1], 1)
})

test_that("mean degree is the edge-end identity over pool + seeds", {
  f <- ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed)
  Kp <- f$population_count - f$seed_count
  expect_equal(f$mean_degree,
               (sum(f$degree_value * Kp) + sum(sc_seed)) / sc_N)
})

test_that("ladder rung 1: conditioned solver tends to conditioned VH", {
  err <- vapply(c(2e3, 2e4, 2e5), function(N) {
    f <- ss_fixed_point(sc_deg, population_size = N, seeds = sc_is_seed)
    vw <- vh_weights(sc_deg, population_size = N, seeds = sc_is_seed)
    # Compare recruit weights up to normalization (the solver's recruits
    # carry N - m, the VH recruits carry N; both shapes must agree), and the
    # mean degree against the recruit harmonic mean.
    wr_s <- f$weights[!sc_is_seed] / sum(f$weights[!sc_is_seed])
    wr_v <- vw[!sc_is_seed] / sum(vw[!sc_is_seed])
    h <- length(sc_rec) / sum(1 / sc_rec)
    max(max(abs(wr_s / wr_v - 1)), abs(f$mean_degree / h - 1))
  }, numeric(1))
  expect_lt(err[2], err[1] + 1e-10)
  expect_lt(err[3], 5e-3)
})

test_that("ladder rung 2: seeded solver linearizes to the VH seeded combine", {
  sw <- ifelse(sc_is_seed, c(1, 1, 1)[cumsum(sc_is_seed)], NA)
  err <- vapply(c(2e4, 2e5), function(N) {
    f <- ss_fixed_point(sc_deg, population_size = N, seeds = sc_is_seed,
                        seed_weights = sw, seed_design = "srs")
    # The N-scaled limit: a = m for recruits (srs, equal weights: each
    # seed's channel is sum(w)/w = m), b = n_B d / dbar_rec, combined a + b.
    m <- 3; n_B <- length(sc_rec)
    dbar <- length(sc_rec) / sum(1 / sc_rec)
    a <- ifelse(sc_is_seed, m, m)
    b <- n_B * sc_deg / dbar
    w_lim <- 1 / (a + b); w_lim <- w_lim / sum(w_lim)
    w_fit <- f$weights / sum(f$weights)
    max(abs(w_fit / w_lim - 1))
  }, numeric(1))
  expect_lt(err[2], err[1] + 1e-10)
  expect_lt(err[2], 0.05)
})

test_that("seeded solver: contracts and the joint table floor", {
  sw <- ifelse(sc_is_seed, 1, NA)
  f <- suppressWarnings(
    ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed,
                   seed_weights = sw))
  expect_true(f$converged)
  expect_equal(sum(f$population_count), sc_N)
  nd_all <- as.numeric(table(factor(sc_deg, levels = f$degree_value)))
  expect_true(all(f$population_count >= nd_all - 1e-8))
  expect_equal(sum(f$weights), sc_N)
  # Seeds carry positive, finite mass through the combined channel.
  expect_true(all(is.finite(f$weights)) && all(f$weights > 0))
})

test_that("E2: NULL design is srs, silently -- identical numbers, no warning", {
  sw <- ifelse(sc_is_seed, 1, NA)
  # The default assumption IS srs (settled 2026-08-02), so NULL and "srs"
  # must agree exactly and neither may emit anything.
  f_null <- expect_no_warning(
    ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed,
                   seed_weights = sw))
  f_srs <- expect_no_warning(
    ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed,
                   seed_weights = sw, seed_design = "srs"))
  expect_equal(f_null$weights, f_srs$weights)
  expect_equal(f_null$population_count, f_srs$population_count)
})

test_that("E2: ppd shapes the recruits' seed channel by degree", {
  sw <- ifelse(sc_is_seed, 1 / sc_deg, NA)
  f_flat <- ss_fixed_point(sc_deg, population_size = sc_N,
                           seeds = sc_is_seed, seed_weights = sw,
                           seed_design = "srs")
  f_ppd <- ss_fixed_point(sc_deg, population_size = sc_N,
                          seeds = sc_is_seed, seed_weights = sw,
                          seed_design = "ppd")
  rec <- !sc_is_seed
  expect_equal(length(unique(round(f_flat$pi_T[rec], 12))), 1L)
  # ppd: pi_T proportional to degree across recruits.
  r <- f_ppd$pi_T[rec] / sc_deg[rec]
  expect_equal(length(unique(round(r, 12))), 1L)
})

test_that("add-one-back agrees across kernel methods at the unique degree", {
  # normal vs exact on the same conditioned fit: the seed at degree 30 must
  # get essentially the same recruitment channel from both (the old 1e-9
  # floor broke exactly here on the integer paths).
  fn <- ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed,
                       inclusion = "normal")
  fe <- ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed,
                       inclusion = "exact")
  p30n <- fn$pi_recruit[sc_deg == 30][1]
  p30e <- fe$pi_recruit[sc_deg == 30][1]
  expect_gt(p30e, 0)
  expect_lt(abs(p30n - p30e), 0.02)
})

test_that("degenerate cases: no recruits, and a single class", {
  f1 <- ss_fixed_point(c(5, 7), population_size = 100,
                       seeds = c(TRUE, TRUE))
  expect_equal(f1$mean_degree, 6)
  expect_true(isTRUE(f1$recipe$degenerate))
  # SEEDED degenerate: the n_B -> 0 limit of the joint HT step, so the
  # table is the seeds' design-weighted Hajek estimate, not their raw
  # tally. ppd-style weights w = 1/d on seeds at degrees 5 and 10 give
  # K_5 : K_10 = 2 : 1 and weighted mean (1*5 + 1*10... ) i.e.
  # sum(w d)/sum(w) = 2/0.3 = 20/3, against the raw arithmetic 7.5.
  fw <- ss_fixed_point(c(5, 10), population_size = 90,
                       seeds = c(TRUE, TRUE),
                       seed_weights = c(1 / 5, 1 / 10),
                       seed_design = "ppd")
  expect_true(isTRUE(fw$recipe$degenerate))
  expect_equal(sum(fw$population_count), 90)
  expect_equal(fw$population_count[1] / fw$population_count[2], 2)
  expect_equal(fw$mean_degree, 20 / 3)
  f2 <- ss_fixed_point(rep(4, 10), population_size = 100,
                       seeds = c(TRUE, rep(FALSE, 9)))
  expect_equal(f2$mean_degree, 4)
  expect_equal(sum(f2$weights), 100)
  expect_equal(f2$weights[1], 1)
})

test_that("kernel guard: fractional counts below one are rejected", {
  expect_error(
    ss_inclusion_weights(c(2, 5), c(2, 5), c(10, 1e-9), n = 4),
    "strictly between 0 and 1")
  expect_error(
    ss_inclusion_weights(c(2, 5), c(2, 5), c(10, 0.5), n = 4,
                         method = "exact"),
    "strictly between 0 and 1")
  # Zero and >= 1 both remain legal.
  expect_silent(ss_inclusion_weights(c(2), c(2, 5), c(60, 0), n = 4))
  expect_silent(ss_inclusion_weights(c(2, 5), c(2, 5), c(60, 1.5), n = 4))
})

test_that("kernel: small populations are a documented limitation, no noise", {
  # Deliberately NO warning and NO auto-switch at small N: the exact path
  # integerizes counts, which on real-valued tables is percent-level noise,
  # and a warning here would fire inside solver loops. Documented on
  # ss_inclusion_weights() and in ss_fixed_point()'s comments instead.
  expect_no_warning(
    ss_inclusion_weights(c(1, 2, 10), c(1, 2, 10), c(2, 5, 2), n = 4))
  f <- ss_fixed_point(c(1, 2, 2, 10), population_size = 10)
  expect_equal(f$recipe$inclusion, "normal")
})

test_that("ladder rung 3: the engine at m = 0 equals the legacy solver", {
  # The two implementations of the unseeded estimating equation (the legacy
  # body at seeds = NULL, the joint engine at seeds = all-FALSE) must agree
  # on every shared numeric field. Measured at or near machine epsilon; the
  # tolerance below is far tighter than any statistical use and exists so a
  # future divergence -- an edit applied to one body and not the other --
  # fails loudly. This is also the standing gate for consolidating the two
  # bodies into one (SEED_CONDITIONING_PLAN2.md section 10).
  set.seed(7)
  shapes <- list(
    list(n = 240L, N = 1600L),   # block-B-like
    list(n = 400L, N = 800L),    # near census
    list(n = 400L, N = 20000L),  # small fraction
    list(n = 50L,  N = 200L)     # small everything
  )
  for (sh in shapes) {
    d <- pmin(1L + rpois(sh$n, rlnorm(sh$n, log(5.5), 0.9)), 40L)
    legacy <- ss_fixed_point(d, population_size = sh$N)
    engine <- ss_fixed_point(d, population_size = sh$N,
                             seeds = rep(FALSE, sh$n))
    expect_equal(engine$degree_value, legacy$degree_value)
    expect_equal(engine$population_count, legacy$population_count,
                 tolerance = 1e-12)
    expect_equal(engine$mean_degree, legacy$mean_degree, tolerance = 1e-12)
    expect_equal(engine$weights, legacy$weights, tolerance = 1e-12)
    expect_equal(as.numeric(engine$inclusion), as.numeric(legacy$inclusion),
                 tolerance = 1e-12)
    expect_equal(engine$iterations, legacy$iterations)
    expect_true(engine$converged == legacy$converged)
  }
})

test_that("recipe carries the conditioning contract", {
  f0 <- ss_fixed_point(sc_deg, population_size = sc_N)
  expect_false(f0$recipe$seeds_aware)
  f1 <- ss_fixed_point(sc_deg, population_size = sc_N, seeds = sc_is_seed)
  expect_true(f1$recipe$seeds_aware)
  expect_true(f1$recipe$seeds_conditioned)
  expect_false(f1$recipe$seeded)
  expect_equal(f1$recipe$n_seeds, 3L)
})

test_that("vh_weights conditions on seeds and .vh_fit matches", {
  vw <- vh_weights(sc_deg, population_size = sc_N, seeds = sc_is_seed)
  expect_equal(vw[sc_is_seed], rep(0, 3))
  expect_equal(sum(vw), sc_N)
  vf <- RDS2:::.vh_fit(sc_deg, population_size = sc_N, seeds = sc_is_seed)
  expect_equal(vf$mean_degree, length(sc_rec) / sum(1 / sc_rec))
  expect_equal(vf$weights, vw)
  expect_error(vh_weights(c(2, 3), seeds = c(TRUE, TRUE)), "every row")
})

# ---------------------------------------------------------------------------
# Ladder rung 4: the two HCG ESTIMATORS against each other.
#
# Rungs 1-3 all compare ss_fixed_point() to a hand-written limit. That left a
# hole: hcg_exact() and hcg_small_fraction() are supposed to be the same
# estimator at finite N and at N -> Inf, and nothing checked it. The hole was
# real -- hcg_small_fraction froze dbar at the recruit harmonic mean it
# initialised with, while hcg_exact adopts the per-group solver's dbar, so the
# two disagreed whenever seeds carried weights.
#
# Weights are compared as ABSOLUTE gaps between normalized vectors, not
# ratios: in the small-fraction limit a conditioned seed has weight exactly
# 0, so a ratio is undefined there however well the two agree.
#
# NOTE ON WHAT AN ASSERTION HERE MUST SAY. Rung 2 asserted only that the error
# did not GROW with N and sat under 5%, which a plateau satisfies -- and a
# plateau is exactly what a non-vanishing limit gap looks like. A limit test
# must require the gap to go to ZERO AT A RATE.
# ---------------------------------------------------------------------------

lr4_data <- local({
  set.seed(707)
  n <- 240L; m <- 24L
  rid <- c(rep("seed", m), as.character(sample.int(m, n - m, replace = TRUE)))
  data.frame(id = as.character(seq_len(n)), recruiter_id = rid,
             degree = sample(3:25, n, TRUE),
             outcome = factor(sample(c("a", "b"), n, TRUE)),
             time = seq_len(n), stringsAsFactors = FALSE)
})

lr4_gap <- function(seed_weights = NULL, seed_design = NULL) {
  q <- function(e) suppressWarnings(suppressMessages(e))
  sf <- q(hcg_small_fraction(outcome = lr4_data$outcome, id = lr4_data$id,
                             recruiter_id = lr4_data$recruiter_id,
                             degree = lr4_data$degree,
                             seed_weights = seed_weights,
                             seed_design = seed_design))
  wsf <- rds_weights(sf)$weights
  wsf <- wsf / sum(wsf)
  vapply(c(1e5, 1e6, 1e7), function(N) {
    fp <- q(hcg_exact(outcome = lr4_data$outcome, id = lr4_data$id,
                      recruiter_id = lr4_data$recruiter_id,
                      degree = lr4_data$degree, time = lr4_data$time,
                      population_size = N, seed_weights = seed_weights,
                      seed_design = seed_design))
    w <- rds_weights(fp)$weights
    max(abs(w / sum(w) - wsf))
  }, numeric(1))
}

test_that("ladder rung 4: unseeded hcg_exact tends to hcg_small_fraction", {
  g <- lr4_gap()
  expect_lt(g[3], 1e-3)
  expect_gt(g[1] / g[3], 20)          # vanishing, not merely bounded
})

test_that("ladder rung 4: seeded hcg_exact tends to hcg_small_fraction", {
  is_seed <- lr4_data$recruiter_id == "seed"
  for (design in c("srs", "ppd")) {
    sw <- RDS2:::.seed_weights_from_design(NULL, lr4_data$degree, is_seed,
                                           design, NULL)
    g <- lr4_gap(seed_weights = sw, seed_design = design)
    expect_lt(g[3], 1e-3)
    expect_lte(g[3], g[1] * 1.05)          # and not growing
    # A RATE check only where a rate is meaningful. A plateau is the
    # signature of a wrong limit -- rung 2 sat at 1.2e-2 for exactly that
    # reason -- so where the gap is still large, demand real decay. Once it
    # is at 1e-5 there is nothing left to shrink and the ratio measures
    # numerical noise, not convergence.
    if (g[1] > 1e-4) expect_gt(g[1] / g[3], 5)
  }
})

test_that("ladder rung 4: a declared design alone tends to the same place", {
  g <- lr4_gap(seed_design = "ppd")
  expect_lt(g[3], 1e-3)
  expect_gt(g[1] / g[3], 20)
})

# The skewed configuration slice-vs-global normalization is visible in.
# lr4_data is BLIND to it by construction: prevalence is balanced, seeds
# split evenly, and degrees are iid across groups, so the group-slice Hajek
# numerator sum(w_g)/w_s coincides with the global pin y_g * n_eff / w_s and
# the group dbar with the overall one. That coincidence is how the
# 2026-08-03 slice-normalization defect passed this gate. Here prevalence is
# ~0.87/0.13 while the 48 seeds (a 20% share, so the seed channel is
# material) split 24/24, and the groups' degree scales differ ~5x, so the
# slice pin, the ppd shape divisor, and the global pin all separate.
#
# THE METRIC IS y_hat AND mean_degree, NOT THE WEIGHTS. rds_weights
# calibrates group masses to N * y_hat[k], which absorbs most of a
# normalization error: the defect above sat at a 2e-4 y_hat / 7e-3 dbar
# plateau here while moving the normalized weights by only ~3e-6 -- inside
# the weight-metric gates. Estimator agreement is asserted on the fitted
# quantities themselves.
lr4_skew <- local({
  set.seed(2308)
  n <- 240L; m <- 48L
  rid <- c(rep("seed", m), as.character(sample.int(m, n - m, replace = TRUE)))
  outcome <- factor(c(rep(c("a", "b"), m / 2),
                      sample(c("a", "b"), n - m, TRUE, prob = c(0.85, 0.15))))
  degree <- ifelse(outcome == "a", sample(3:6, n, TRUE),
                   sample(15:30, n, TRUE))
  data.frame(id = as.character(seq_len(n)), recruiter_id = rid,
             degree = degree, outcome = outcome,
             time = seq_len(n), stringsAsFactors = FALSE)
})

test_that("ladder rung 4: seeded agreement survives skew", {
  is_seed <- lr4_skew$recruiter_id == "seed"
  # PRECONDITIONS: the power this configuration exists for. The seeds' group
  # shares sit far from the prevalences, and the group degree scales differ.
  expect_gt(abs(mean(lr4_skew$outcome[!is_seed] == "a") -
                  mean(lr4_skew$outcome[is_seed] == "a")), 0.2)
  dbars <- tapply(lr4_skew$degree, lr4_skew$outcome, mean)
  expect_gt(max(dbars) / min(dbars), 3)
  q <- function(e) suppressWarnings(suppressMessages(e))
  for (design in c("srs", "ppd")) {
    sw <- RDS2:::.seed_weights_from_design(NULL, lr4_skew$degree, is_seed,
                                           design, NULL)
    sf <- q(hcg_small_fraction(outcome = lr4_skew$outcome, id = lr4_skew$id,
                               recruiter_id = lr4_skew$recruiter_id,
                               degree = lr4_skew$degree,
                               seed_weights = sw, seed_design = design))
    Ns <- c(1e5, 1e6, 1e7)
    gy <- numeric(3); gd <- numeric(3)
    for (k in seq_along(Ns)) {
      fp <- q(hcg_exact(outcome = lr4_skew$outcome, id = lr4_skew$id,
                        recruiter_id = lr4_skew$recruiter_id,
                        degree = lr4_skew$degree, time = lr4_skew$time,
                        population_size = Ns[k],
                        seed_weights = sw, seed_design = design))
      gy[k] <- max(abs(sf$y_hat - fp$y_hat))
      gd[k] <- max(abs(sf$mean_degree / fp$mean_degree - 1))
    }
    # Slice normalization plateaued at gy ~ 2e-4, gd ~ 2e-3 (srs) / 7e-3
    # (ppd) at every N on these data; the global pin decays ~ 1/N to
    # gy ~ 1-2e-6 and gd ~ 2-6e-6 by N = 1e7. Thresholds sit ~10x above
    # the fixed values and ~10x below the defect's.
    expect_lt(gy[3], 2e-5)
    expect_lt(gd[3], 1e-4)
    expect_gt(gy[1] / gy[3], 5)          # vanishing, not merely bounded
  }
})

test_that("seeded small-fraction: a seeds-only group's mean degree is its design-weighted seed mean", {
  # Group c holds two seeds and no recruits. Its mean degree is the
  # n_B -> 0 limit of block B's degenerate exit: the design-weighted mean
  # of the group's OWN seed degrees (the overall recruit mean -- the
  # pre-2026-08-03 fallback -- answers a different question). ppd weights
  # (1/degree) make the two distinguishable: the limit is the harmonic mean
  # of the seed degrees, 2 / (1/5 + 1/20) = 8.
  n_rec <- 26
  d <- data.frame(
    id = as.character(seq_len(4 + n_rec)),
    recruiter_id = c(rep("x", 4), rep(c("1", "2"), length.out = n_rec)),
    degree = c(4, 6, 5, 20, rep(c(3, 7, 9, 11), length.out = n_rec)),
    outcome = c("a", "a", "c", "c", rep(c("a", "b"), length.out = n_rec)),
    stringsAsFactors = FALSE)
  is_seed <- !(d$recruiter_id %in% d$id)
  # PRECONDITION: c is seeds-only.
  expect_true(all(is_seed[d$outcome == "c"]))
  expect_equal(sum(d$outcome == "c"), 2)
  sw <- RDS2:::.seed_weights_from_design(NULL, d$degree, is_seed, "ppd", NULL)
  fp <- suppressWarnings(
    hcg_small_fraction(outcome = d$outcome, id = d$id,
                       recruiter_id = d$recruiter_id, degree = d$degree,
                       seed_weights = sw, seed_design = "ppd"))
  expect_equal(fp$mean_degree[["c"]], 2 / (1 / 5 + 1 / 20))
})
