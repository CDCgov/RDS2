# seed_design as a weight-generating convenience form.
# SEED_CONDITIONING_PLAN2.md section 11; invariants 15-20 of section 7.

make_seeded <- function(n = 220L, m = 12L, seed = 4L) {
  set.seed(seed)
  id <- as.character(seq_len(n))
  recruiter_id <- character(n)
  recruiter_id[seq_len(m)] <- "seed"
  for (i in (m + 1L):n) recruiter_id[i] <- id[sample.int(i - 1L, 1L)]
  data.frame(
    id = id, recruiter_id = recruiter_id,
    degree = sample(3:30, n, TRUE),
    outcome = factor(sample(c("a", "b"), n, TRUE)),
    time = seq_len(n), stringsAsFactors = FALSE
  )
}

# Invariant 16: the default is bit-identical to the pre-feature behaviour,
# and "fixed" said out loud is the same thing.
test_that("the convenience default estimates identically to conditioning", {
  # This test used to pin the default at "fixed". The default is now
  # "convenience" (author's ruling, 2026-08-05), and the assertion it was
  # really making is MORE valuable under the new default than under the old
  # one: it is the proof of the ruling's central claim, that estimation is
  # unchanged by the new level. "convenience" and "fixed" both generate no
  # seed weights, so neither touches the inclusion channel or the (S1)
  # likelihood augmentation; they differ only in what the BOOTSTRAPS do with
  # the seed rows (R/seed-channel.R). tolerance = 0 -- bit-identical, not
  # close.
  d <- make_seeded()
  a <- hcg(outcome, id, recruiter_id, degree, time, data = d,
           population_size = 4000)
  b <- hcg(outcome, id, recruiter_id, degree, time, data = d,
           population_size = 4000, seed_design = "fixed")
  cv <- hcg(outcome, id, recruiter_id, degree, time, data = d,
            population_size = 4000, seed_design = "convenience")
  expect_equal(coef(a), coef(b), tolerance = 0)
  expect_equal(weights(a), weights(b), tolerance = 0)
  expect_equal(coef(cv), coef(b), tolerance = 0)
  expect_equal(weights(cv), weights(b), tolerance = 0)

  expect_identical(a$seed_design_declared, "convenience")
  expect_null(a$seed_weights)
  expect_null(cv$seed_weights)
})

# Invariant 15: "srs" is the equal-weight case, not a separate rule.
test_that("seed_design = 'srs' equals hand-supplied equal weights", {
  d <- make_seeded()
  is_seed <- !(d$recruiter_id %in% d$id)
  sw <- ifelse(is_seed, 1, NA_real_)
  a <- hcg(outcome, id, recruiter_id, degree, time, data = d,
           population_size = 4000, seed_design = "srs")
  b <- hcg(outcome, id, recruiter_id, degree, time, data = d,
           population_size = 4000, seed_weights = sw)
  expect_equal(coef(a), coef(b), tolerance = 0)
  expect_equal(a$seed_weights, b$seed_weights, tolerance = 0)
  # PRECONDITION: srs must actually differ from conditioning, or the test
  # above would pass on a no-op.
  cond <- hcg(outcome, id, recruiter_id, degree, time, data = d,
              population_size = 4000)
  expect_false(isTRUE(all.equal(unname(coef(a)), unname(coef(cond)))))
})

# Invariant 17: generated weights survive normalize_seed_weights() untouched
# and silently. This is the regression test for the trap in 11.2 -- raw 1/d
# sums into the band that function accepts without rescaling, so an
# unscaled generation would silently under-weight the seed tally.
test_that("generated weights are already Kish-normalized", {
  d <- make_seeded()
  is_seed <- !(d$recruiter_id %in% d$id)
  for (design in c("srs", "ppd")) {
    w <- RDS2:::.seed_weights_from_design(NULL, d$degree, is_seed, design, 4000)
    ws <- w[is_seed]
    n_eff <- sum(ws)^2 / sum(ws^2)
    expect_equal(sum(ws), n_eff, tolerance = 1e-10)
    expect_gte(sum(ws), 1)
    expect_lte(sum(ws), sum(is_seed) + 1e-8)
    expect_silent(RDS2:::normalize_seed_weights(w, is_seed, d$outcome))
    norm <- RDS2:::normalize_seed_weights(w, is_seed, d$outcome)
    expect_equal(norm$weights, ws, tolerance = 1e-12)   # untouched
  }
  # ppd must actually be unequal, else this proves nothing about the rescale.
  wp <- RDS2:::.seed_weights_from_design(NULL, d$degree, is_seed, "ppd", 4000)
  expect_gt(stats::sd(wp[is_seed]), 0)
})

test_that("raw 1/d would NOT be rescaled by normalize_seed_weights", {
  # The reason generation must Kish-scale itself: unscaled 1/d lands inside
  # the accepted band, so the corrective branch never fires.
  d <- make_seeded()
  is_seed <- !(d$recruiter_id %in% d$id)
  raw <- ifelse(is_seed, 1 / d$degree, NA_real_)
  tot <- sum(raw[is_seed])
  expect_gt(tot, 1)                       # not "looks relative"
  expect_lt(tot, sum(is_seed))            # not "looks like expansion"
  norm <- RDS2:::normalize_seed_weights(raw, is_seed, d$outcome)
  expect_equal(sum(norm$weights), tot, tolerance = 1e-10)  # passed through
  n_eff <- tot^2 / sum(raw[is_seed]^2)
  expect_gt(n_eff / tot, 2)               # and it is badly wrong: >2x off
})

# Invariant 19.
test_that("seed_design = 'fixed' with seed_weights is an error", {
  d <- make_seeded()
  is_seed <- !(d$recruiter_id %in% d$id)
  sw <- ifelse(is_seed, 1, NA_real_)
  expect_error(
    hcg(outcome, id, recruiter_id, degree, time, data = d,
        population_size = 4000, seed_weights = sw, seed_design = "fixed"),
    "contradict"
  )
  # and the same through rds_estimate()'s dots
  expect_error(
    rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                 method = "hcg", population_size = 4000,
                 seed_weights = sw, seed_design = "fixed"),
    "contradict"
  )
})

test_that("a NULL seed_design resolves by the VALUES, not by match.arg", {
  # match.arg(NULL, choices) returns choices[1]; if that leaked through, a
  # legacy caller forwarding seed_design = NULL alongside weights would hit
  # the contradiction error. rds_weights.default does exactly this.
  #
  # The hazard did not go away when the declaration space grew -- it changed
  # identity. choices[1] is now "convenience" rather than "fixed", and
  # "convenience" contradicts supplied weights just as "fixed" did, so the
  # second assertion is still the one guarding the leak.
  expect_identical(RDS2:::.check_seed_design(NULL, NULL), "convenience")
  expect_identical(RDS2:::.check_seed_design(NULL, c(1, NA)), "srs")
  # and the leak itself, stated directly
  expect_error(RDS2:::.check_seed_design("convenience", c(1, NA)),
               "contradict")
})

test_that("the small-fraction path takes the declaration too", {
  d <- make_seeded()
  a <- hcg(outcome, id, recruiter_id, degree, time, data = d,
           population_size = 4000, small_fraction = TRUE, seed_design = "ppd")
  b <- hcg(outcome, id, recruiter_id, degree, time, data = d,
           population_size = 4000, small_fraction = TRUE)
  expect_false(isTRUE(all.equal(unname(coef(a)), unname(coef(b)))))
  expect_identical(a$seed_design_declared, "ppd")
})

# Invariant 21: the seeded SS estimator through the front door. The seed
# set comes from the tree, so there is no seed-indicator argument anywhere.
test_that("method = 'ss' takes the seed design, srs == equal weights", {
  d <- make_seeded()
  is_seed <- !(d$recruiter_id %in% d$id)
  sw <- ifelse(is_seed, 1, NA_real_)
  ss <- function(...) rds_estimate(outcome, id, recruiter_id, degree,
                                   data = d, method = "ss",
                                   population_size = 4000, ...)
  a <- ss(seed_design = "srs")
  b <- ss(seed_weights = sw)
  expect_equal(coef(a), coef(b), tolerance = 1e-10)
  expect_equal(a$fit$weights, b$fit$weights, tolerance = 1e-10)
  cond <- ss()
  expect_false(isTRUE(all.equal(unname(coef(a)), unname(coef(cond)))))
  p <- ss(seed_design = "ppd")
  expect_false(isTRUE(all.equal(unname(coef(p)), unname(coef(a)))))
  expect_equal(sum(p$fit$weights), 4000, tolerance = 1e-6)
})

# Invariant 22: seeded VH is the N -> Inf limit of the seeded solver, not a
# parallel formula. Before this was tested the VH branch plugged in the
# recruit harmonic mean and left a degree-correlated tilt that did NOT
# vanish with N; dbar is a fixed point once a seed channel exists.
test_that("seeded VH is the large-N limit of the seeded solver", {
  set.seed(9)
  n <- 200L; m <- 20L
  deg <- sample(3:30, n, TRUE)
  seeds <- rep(c(TRUE, FALSE), c(m, n - m))
  for (design in c("srs", "ppd")) {
    sw <- RDS2:::.seed_weights_from_design(NULL, deg, seeds, design, NULL)
    v <- RDS2:::.vh_fit(deg, seeds = seeds, seed_weights = sw,
                        seed_design = design)$weights
    v <- v / sum(v)
    gap <- vapply(c(1e5, 1e6, 1e7), function(N) {
      s <- ss_fixed_point(deg, population_size = N, seeds = seeds,
                          seed_weights = sw, seed_design = design)$weights
      max(abs(log((s / sum(s)) / v)))
    }, numeric(1))
    # Converging, and at the O(1/N) rate the finite-population correction
    # implies: each tenfold N cuts the gap about tenfold.
    expect_lt(gap[3], 1e-4)
    expect_gt(gap[1] / gap[3], 50)
  }
})

# Invariant 20: the 1% crossing is a deliberate, measured discontinuity
# (3.6% of the weights on heavy tails). Pinned here so it cannot move
# silently -- if the rule changes, this test says so.
test_that("ppd switches to successive sampling at a 1% seed fraction", {
  set.seed(3)
  m <- 60L
  d <- pmin(pmax(as.integer(3 * runif(m)^(-1/2)), 1L), 400L)
  is_seed <- rep(TRUE, m)
  ref_1d <- RDS2:::.seed_weights_from_design(NULL, d, is_seed, "ppd", NULL)
  below <- RDS2:::.seed_weights_from_design(NULL, d, is_seed, "ppd", m / 0.009)
  above <- RDS2:::.seed_weights_from_design(NULL, d, is_seed, "ppd", m / 0.011)
  # below the threshold the successive-sampling refinement is not used
  expect_equal(below, ref_1d, tolerance = 1e-12)
  # above it, it is -- and the gap is the documented discontinuity
  expect_false(isTRUE(all.equal(above, ref_1d, tolerance = 1e-6)))
  gap <- max(abs(above / ref_1d - 1))
  expect_gt(gap, 0.005)     # materially different: this is not rounding
  expect_lt(gap, 0.10)      # but the documented size, not a blow-up
  # no N at all always means 1/d, since the refinement is undefined there
  expect_equal(RDS2:::.seed_weights_from_design(NULL, d, is_seed, "ppd", NULL),
               ref_1d, tolerance = 0)
})

# Invariant 18: round trip against the simulator, which draws ppd seeds and
# emits their exact successive-sampling weights. The estimator sees only the
# seeds' degrees, so agreement is approximate by construction.
test_that("declared ppd approximates the simulator's own seed weights", {
  set.seed(11)
  pop <- rds_population(generate_hcg(rep(c("a", "b"), c(3000L, 2000L)),
                                     sample(3:40, 5000L, TRUE), lambda = 0.4))
  samp <- sample_rds(pop, n = 300L, n_seeds = 30L, seed_design = "ppd",
                     coupons = 3L)
  is_seed <- samp$recruiter_id == "seed"
  gen <- RDS2:::.seed_weights_from_design(NULL, samp$degree, is_seed, "ppd",
                                          5000)
  truth <- samp$seed_weight[is_seed]
  # Compare SHAPES: the Kish scale is a convention, the relative weights are
  # the claim.
  r_gen <- gen[is_seed] / mean(gen[is_seed])
  r_true <- truth / mean(truth)
  expect_equal(r_gen, r_true, tolerance = 0.05)
})
