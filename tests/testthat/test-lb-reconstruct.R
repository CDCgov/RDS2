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
