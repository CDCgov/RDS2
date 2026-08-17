# The live latent layer and recoded outcomes (continuous bins, pooled rare
# groups). The coloured fit lb_replicates() builds cannot carry
# `outcome_original`, so the engine's reconstruction is inert on that
# branch; the collapse step reconstructs instead. Before that fix the
# replicates held bin LABELS and the refit silently estimated label
# proportions -- the 2026-08-16 defect: lb SE 0.026 against hcg SE 0.534 on
# a weighted mean age of 31.9, deff 0.0049. An interim refusal guarded the
# path and was verified by this file's history before the reconstruction
# landed.

test_that("a live latent layer reconstructs a continuous outcome", {
  data(rdscascade10000)
  d <- rdscascade10000
  est <- rds_estimate(age, data = d, population_size = 10000,
                      small_fraction = TRUE)
  gen <- RDS2:::.bootstrap_generator(est)
  expect_false(is.null(gen$data$outcome_original))  # precondition: recoded

  set.seed(41)
  reps <- lb_replicates(gen, 3, fun = NULL)
  lbf <- attr(reps, "lb")
  expect_false(isTRUE(lbf$all_zero))                # precondition: layer live

  for (b in reps) {
    # Replicates carry reconstructed raw values, not bin labels, and the
    # fitted group survives alongside -- the engine's own output shape.
    expect_true(is.numeric(b$outcome))
    expect_true(all(b$outcome %in% d$age))
    expect_true(is.factor(b$outcome_group))
    expect_identical(levels(b$outcome_group),
                     levels(factor(gen$data$outcome)))
  }
})

test_that("lb SE for a continuous outcome is on the hcg bootstrap's scale", {
  data(rdscascade10000)
  d <- rdscascade10000
  est <- rds_estimate(age, data = d, population_size = 10000,
                      small_fraction = TRUE)

  set.seed(42)
  lb <- lb_bootstrap(est, n_samples = 30)
  set.seed(42)
  hb <- hcg_bootstrap(est, n_samples = 30)

  expect_false(isTRUE(lb$lb$all_zero))              # precondition: layer live
  # The defect produced a ratio of ~0.05 (proportion-scale SE against an
  # age-scale one). The two bootstraps measure the same quantity, so the
  # ratio must be order one; the bounds are loose because B = 30.
  expect_gt(lb$se / hb$se, 1 / 3)
  expect_lt(lb$se / hb$se, 3)
  # And the interval is anchored on the same point estimate.
  expect_equal(unname(lb$estimate), unname(hb$estimate))
})

# The pooled-rare-group recoding rides the same `outcome_original` mechanism
# as continuous bins, so the pre-fix defect broke it identically: replicates
# from a live layer carried the pooled bucket, not the original groups.

test_that("a live latent layer reconstructs pooled rare groups", {
  data(rdscascade10000)
  d <- rdscascade10000
  lv <- as.character(d$hiv)
  set.seed(9)
  lv[sample(which(lv == "Negative"), 7)] <- "Rare"
  d$hiv3 <- factor(lv)

  est <- suppressMessages(
    rds_estimate(hiv3, data = d, population_size = 10000,
                 small_fraction = TRUE))
  gen <- RDS2:::.bootstrap_generator(est)
  expect_false(is.null(gen$data$outcome_original))  # precondition: pooled

  set.seed(31)
  reps <- lb_replicates(gen, 3, fun = NULL)
  expect_false(isTRUE(attr(reps, "lb")$all_zero))   # precondition: layer live
  for (b in reps) {
    # Original groups, never the internal pooled bucket.
    expect_false(RDS2:::.rds_pooled %in% as.character(b$outcome))
    expect_true(all(as.character(b$outcome) %in% levels(d$hiv3)))
  }

  set.seed(32)
  lb <- suppressMessages(lb_bootstrap(est, n_samples = 12))
  set.seed(32)
  hb <- suppressMessages(hcg_bootstrap(est, n_samples = 12))
  expect_identical(names(lb$se), names(hb$se))
  # Order-one SE on every group including the rare one; the defect gave the
  # bucket's proportions instead.
  expect_true(all(lb$se / hb$se > 1 / 4 & lb$se / hb$se < 4))
})

test_that("a live latent layer carries missing outcomes as the excluded group", {
  data(rdscascade10000)
  d <- rdscascade10000
  d$hiv[c(20, 50, 90)] <- NA

  est <- suppressWarnings(
    rds_estimate(hiv, data = d, population_size = 10000,
                 small_fraction = TRUE))
  set.seed(41)
  lb <- suppressWarnings(lb_bootstrap(est, n_samples = 10))
  set.seed(41)
  hb <- suppressWarnings(hcg_bootstrap(est, n_samples = 10))
  expect_false(isTRUE(lb$lb$all_zero))              # precondition: layer live
  # The excluded level never reaches the report, and the SEs are on the
  # standard bootstrap's scale.
  expect_identical(names(lb$estimate), levels(factor(rdscascade10000$hiv)))
  expect_true(all(lb$se / hb$se > 1 / 3 & lb$se / hb$se < 3))
})

test_that("a live latent layer respects a subset estimand", {
  data(rdscascade10000)
  d <- rdscascade10000
  est <- rds_estimate(diagnosed, data = d, population_size = 10000,
                      small_fraction = TRUE, subset = hiv == "Positive")
  set.seed(51)
  lb <- lb_bootstrap(est, n_samples = 10)
  set.seed(51)
  hb <- hcg_bootstrap(est, n_samples = 10)
  expect_false(isTRUE(lb$lb$all_zero))              # precondition: layer live
  expect_identical(names(lb$estimate), c("No", "Yes"))
  expect_equal(unname(lb$estimate), unname(hb$estimate))
  expect_true(all(lb$se / hb$se > 1 / 3 & lb$se / hb$se < 3))
})

test_that("a live latent layer handles a continuous outcome under subset", {
  data(rdscascade10000)
  d <- rdscascade10000
  est <- rds_estimate(age, data = d, population_size = 10000,
                      small_fraction = TRUE, subset = hiv == "Positive")
  set.seed(61)
  lb <- lb_bootstrap(est, n_samples = 10)
  set.seed(61)
  hb <- hcg_bootstrap(est, n_samples = 10)
  expect_false(isTRUE(lb$lb$all_zero))              # precondition: layer live
  expect_gt(lb$se / hb$se, 1 / 3)
  expect_lt(lb$se / hb$se, 3)
})
