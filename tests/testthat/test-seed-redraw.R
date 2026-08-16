# The seed-redraw scheme choice: tilted (calibrated) resample by default,
# the srs parametric redraw as an option and as the recorded fallback.
# Derivations, measurements and the fallback ruling: SEED_BOOTSTRAP.md.

test_that(".seed_tilt: closed form, calibration, and the 5-seed floor", {
  # Equal weights, two groups: the exact tilt is group mass y_hat_g,
  # uniform within group.
  t <- RDS2:::.seed_tilt(rep(1:2, each = 5L), rep(1, 10), c(0.7, 0.3), 2L)
  expect_null(t$fail)
  expect_equal(sum(t$p[1:5]), 0.7, tolerance = 1e-6)
  expect_equal(max(t$p[1:5]) - min(t$p[1:5]), 0, tolerance = 1e-9)
  # Unequal weights: the calibration equations hold at the solution.
  set.seed(7)
  g <- rep(1:2, c(6L, 7L))
  w <- runif(13, 0.2, 3)
  yh <- c(0.55, 0.45)
  t2 <- RDS2:::.seed_tilt(g, w, yh, 2L)
  expect_null(t2$fail)
  expect_lt(abs(sum(t2$p * w * ((g == 1L) - yh[1]))), 1e-8 * mean(w))
  # The floor: any fitted group under 5 seeds refuses, including an
  # unseeded group (count 0).
  expect_match(RDS2:::.seed_tilt(rep(1:2, c(4L, 8L)), rep(1, 12),
                                 c(0.5, 0.5), 2L)$fail, "at least 5")
  expect_match(RDS2:::.seed_tilt(rep(1L, 8L), rep(1, 8),
                                 c(0.6, 0.4), 2L)$fail, "at least 5")
})

# A seeded small-fraction fit with 6 seeds in each group and ppd-style
# weights (w = 1/degree), so weight and degree are coupled and the tilted
# tuple contract (drawn weight matches drawn degree) is checkable exactly.
sr_d <- local({
  set.seed(3001)
  n <- 120L; m <- 12L
  rid <- character(n); rid[1:m] <- "s0"
  for (i in (m + 1):n) rid[i] <- as.character(sample.int(i - 1L, 1L))
  outcome <- c(rep(c("a", "b"), 6), sample(c("a", "b"), n - m, TRUE,
                                           prob = c(0.7, 0.3)))
  degree <- ifelse(outcome == "a", sample(3:7, n, TRUE),
                   sample(8:20, n, TRUE))
  sw <- rep(NA_real_, n); sw[1:m] <- 1 / degree[1:m]
  data.frame(id = as.character(seq_len(n)), recruiter_id = rid,
             degree = degree, outcome = outcome, sw = sw,
             stringsAsFactors = FALSE)
})
sr_fit <- suppressWarnings(
  hcg(outcome = sr_d$outcome, id = sr_d$id, recruiter_id = sr_d$recruiter_id,
      degree = sr_d$degree, population_size = 1e5, small_fraction = TRUE,
      seed_weights = sr_d$sw, weights = TRUE))

test_that("tilted redraw: tuples ride intact, weights vary, both engines", {
  for (eng in c("cpp", "r")) {
    set.seed(41)
    reps <- hcg_replicates(sr_fit, n_samples = 15, fun = identity,
                           engine = eng)
    expect_identical(attr(reps, "seed_redraw"), "tilted")
    expect_null(attr(reps, "seed_redraw_reason"))
    sig <- vapply(reps, function(b) {
      sp <- !(b$recruiter_id %in% b$id)
      # PAIR INTEGRITY, the property frozen slots violate: a drawn seed's
      # weight is its own tuple's weight, here exactly 1/degree.
      expect_true(all(abs(b$seed_weights[sp] * b$degree[sp] - 1) < 1e-12))
      expect_true(all(is.na(b$seed_weights[!sp])))
      paste(signif(b$seed_weights[sp], 12), collapse = ",")
    }, character(1))
    # The slots genuinely resample: weights differ across replicates.
    expect_gt(length(unique(sig)), 1L)
  }
})

test_that("seed_redraw = 'srs' keeps the frozen-slot contract", {
  set.seed(42)
  reps <- hcg_replicates(sr_fit, n_samples = 10, fun = identity,
                         seed_redraw = "srs")
  expect_identical(attr(reps, "seed_redraw"), "srs")
  expect_null(attr(reps, "seed_redraw_reason"))
  for (b in reps) {
    sp <- !(b$recruiter_id %in% b$id)
    expect_identical(b$seed_weights[sp], sr_d$sw[1:12])
  }
})

test_that("tilted falls back to srs below the 5-seed floor, recorded", {
  d <- sr_d
  d$outcome[1:12] <- c(rep("a", 3), rep("b", 9))   # smallest group: 3 seeds
  fit <- suppressWarnings(
    hcg(outcome = d$outcome, id = d$id, recruiter_id = d$recruiter_id,
        degree = d$degree, population_size = 1e5, small_fraction = TRUE,
        seed_weights = d$sw, weights = TRUE))
  expect_message(
    reps <- hcg_replicates(fit, n_samples = 3, fun = identity),
    "falling back")
  expect_identical(attr(reps, "seed_redraw"), "srs")
  expect_match(attr(reps, "seed_redraw_reason"), "at least 5")
})

test_that("the hcg replicate refit weights the seeds the replicate carries", {
  est <- suppressWarnings(suppressMessages(
    rds_estimate(outcome, id, recruiter_id, degree, data = sr_d,
                 seed_weights = sw)))
  est_fun <- RDS2:::.replicate_estimator(est, weights = FALSE)
  set.seed(43)
  b <- hcg_replicates(est$fit, n_samples = 1, fun = identity,
                      seed_redraw = "srs")[[1]]
  sp <- which(!(b$recruiter_id %in% b$id))
  b2 <- b
  b2$seed_weights[sp] <- rev(b$seed_weights[sp])   # same multiset, moved
  # PRECONDITION: the permutation actually moves weight across seeds.
  expect_false(all(b2$seed_weights[sp] == b$seed_weights[sp]))
  e1 <- est_fun(b)$estimate
  e2 <- est_fun(b2)$estimate
  expect_false(isTRUE(all.equal(e1, e2, tolerance = 1e-10)))
})

test_that("hcg_bootstrap records the scheme that ran", {
  est <- suppressWarnings(suppressMessages(
    rds_estimate(outcome, id, recruiter_id, degree, data = sr_d,
                 seed_weights = sw)))
  set.seed(44)
  bs <- suppressWarnings(hcg_bootstrap(est, n_samples = 8))
  expect_identical(bs$seed_redraw, "tilted")
  expect_null(bs$seed_redraw_reason)
  expect_true(all(is.finite(bs$se)))
})
