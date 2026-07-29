# ss_estimate(): the successive-sampling estimator as an estimate object.
#
# The design claim being tested is that SS and HCG differ in their ESTIMATOR
# and in nothing else -- same missing-data rule, same subset rule, same
# declared-type rule for what the estimand is. Several tests below assert that
# by comparing the two entry points directly rather than by re-checking each
# rule in isolation.

data(rdsmadrona, package = "RDS2")

ss_fit <- ss_fixed_point(degree, data = rdsmadrona, population_size = 3000)

# ---- the estimate itself ---------------------------------------------------

test_that("ss_estimate is the Hajek mean under the successive-sampling weights", {
  e <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  expect_equal(e$estimate,
               wtd_mean(factor(rdsmadrona$disease), ss_fit$weights))
})

test_that("a numeric outcome gives a weighted mean, a factor gives proportions", {
  num <- ss_estimate(todiseased, ss_fit, data = rdsmadrona)
  fac <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  expect_equal(num$outcome_type, "continuous")
  expect_length(num$estimate, 1L)
  expect_equal(fac$outcome_type, "categorical")
  expect_length(fac$estimate, 2L)
})

test_that("a 0/1 numeric outcome's mean is the proportion of 1", {
  num <- ss_estimate(disease, ss_fit, data = rdsmadrona)
  fac <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  expect_equal(unname(num$estimate), unname(fac$estimate[["1"]]))
})

test_that("weights are returned in the input row order and untouched", {
  e <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  expect_equal(e$weights, as.numeric(ss_fit$weights))
  expect_equal(e$order, seq_len(nrow(rdsmadrona)))
})

test_that("the estimate object is an rds_estimate and prints", {
  e <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  expect_s3_class(e, "ss_estimate")
  expect_s3_class(e, "rds_estimate")
  out <- paste(capture.output(print(e)), collapse = " ")
  expect_true(grepl("successive sampling", out))
  # This estimator never sorts, so it must not claim a recruitment order.
  expect_false(grepl("recruitment order", out))
})

# ---- missing data and subset: identical semantics to rds_estimate ----------

test_that("a missing outcome is dropped and the rest renormalised", {
  d <- rdsmadrona
  set.seed(3); d$disease[sample.int(nrow(d), 40)] <- NA
  e <- ss_estimate(factor(disease), ss_fit, data = d)
  expect_equal(e$n_excluded, 40L)
  expect_equal(sum(e$estimate), 1)
  expect_false(RDS2:::.rds_excluded %in% names(e$estimate))
  # excluded subjects carry no weight
  expect_true(all(e$weights[e$excluded] == 0))
})

test_that("subset excludes exactly what rds_estimate's subset excludes", {
  keep <- rdsmadrona$degree > 3
  a <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona, subset = keep)
  b <- rds_estimate(factor(disease), data = rdsmadrona,
                    population_size = 3000, subset = keep)
  expect_identical(a$excluded, b$excluded)
  expect_identical(a$n_excluded, b$n_excluded)
})

test_that("the declared-type rule matches rds_estimate under a narrowing subset", {
  # The Likert case: a subset leaving few distinct values must NOT flip a
  # mean into a proportion, on either entry point.
  keep <- rdsmadrona$todiseased %in% c(2, 4)
  a <- ss_estimate(todiseased, ss_fit, data = rdsmadrona, subset = keep)
  b <- rds_estimate(todiseased, data = rdsmadrona, population_size = 3000,
                    subset = keep)
  expect_equal(a$outcome_type, "continuous")
  expect_equal(b$outcome_type, "continuous")
})

test_that("an empty subset is refused with the same message as rds_estimate", {
  expect_error(ss_estimate(factor(disease), ss_fit, data = rdsmadrona,
                           subset = rep(FALSE, nrow(rdsmadrona))),
               "no subjects remain")
})

# ---- validation ------------------------------------------------------------

test_that("a misaligned fit is caught rather than silently recycled", {
  small <- ss_fixed_point(rdsmadrona$degree[1:100], population_size = 3000)
  expect_error(ss_estimate(factor(disease), small, data = rdsmadrona),
               "built on 100 subject")
  expect_error(ss_estimate(factor(disease), small, data = rdsmadrona),
               "same data in the same order")
})

test_that("an HCG fit passed where an SS fit belongs is refused", {
  f <- rds_estimate(factor(disease), data = rdsmadrona,
                    population_size = 3000)$fit
  expect_error(ss_estimate(factor(disease), f, data = rdsmadrona),
               "ss_fixed_point")
})

test_that("the recruitment tree is validated even though the estimate ignores it", {
  d <- rdsmadrona
  d$id[5] <- d$id[4]                       # duplicate id
  expect_error(ss_estimate(factor(disease), ss_fit, data = d), "not unique")
})

test_that("id and recruiter_id resolve by convention from data", {
  a <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  b <- ss_estimate(factor(rdsmadrona$disease), ss_fit, rdsmadrona$id,
                   rdsmadrona$recruiter_id)
  expect_equal(a$estimate, b$estimate)
})

# ---- the recipe ------------------------------------------------------------

test_that("ss_fixed_point records what it was called with", {
  f <- ss_fixed_point(degree, data = rdsmadrona, population_size = 3000,
                      method = "normal", nodes = 64)
  expect_equal(f$population_size, 3000)
  expect_equal(f$recipe$method, "normal")
  expect_equal(f$recipe$nodes, 64)
  expect_equal(f$degrees, rdsmadrona$degree)
})

test_that("the single-degree-class branch records the same recipe fields", {
  f <- ss_fixed_point(rep(4, 20), population_size = 500)
  expect_equal(f$population_size, 500)
  expect_false(is.null(f$recipe))
  expect_equal(f$degrees, rep(4, 20))
})

test_that("the estimate carries the recipe the bootstrap needs", {
  e <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  expect_equal(e$recipe$estimator, "ss")
  expect_equal(e$recipe$population_size, 3000)
  expect_equal(nrow(e$data), nrow(rdsmadrona))
  expect_equal(e$data$degree, rdsmadrona$degree)
})

# ---- bootstrap -------------------------------------------------------------

test_that("bootstrapping an SS estimate builds its own HCG generator", {
  e <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  set.seed(51); e <- rds_bootstrap(e, n_samples = 20)
  expect_equal(dim(e$replicates), c(20L, 2L))
  expect_equal(unname(rowSums(e$replicates)), rep(1, 20), tolerance = 1e-8)
  expect_true(all(is.finite(e$se)))
  expect_true(all(e$se > 0))
  # centred near the point estimate, which is what says the refit recomputed
  # THIS estimator and not some other one
  expect_lt(abs(mean(e$replicates[, "1"]) - e$estimate[["1"]]),
            4 * e$se[["1"]])
})

test_that("the SS bootstrap refits the SS estimator, not the HCG one", {
  e_ss <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  set.seed(52); e_ss <- rds_bootstrap(e_ss, n_samples = 20)
  e_hcg <- rds_estimate(factor(disease), data = rdsmadrona,
                        population_size = 3000)
  set.seed(52); e_hcg <- rds_bootstrap(e_hcg, n_samples = 20)
  # Same generator seed, same tree -- but different estimators, so the
  # replicate estimates must not coincide.
  expect_false(isTRUE(all.equal(e_ss$replicates, e_hcg$replicates)))
})

test_that("an SS bootstrap is reproducible and parallel-invariant", {
  skip_on_os("windows")
  e <- ss_estimate(factor(disease), ss_fit, data = rdsmadrona)
  set.seed(53); a <- rds_bootstrap(e, n_samples = 6)
  set.seed(53); b <- rds_bootstrap(e, n_samples = 6, parallel = TRUE,
                                   ncores = 2L)
  expect_identical(a$replicates, b$replicates)
})

test_that("a continuous SS estimate bootstraps", {
  e <- ss_estimate(todiseased, ss_fit, data = rdsmadrona)
  set.seed(54); e <- rds_bootstrap(e, n_samples = 15)
  expect_equal(dim(e$replicates), c(15L, 1L))
  expect_true(is.finite(e$deff))
})

# ---- internals -------------------------------------------------------------

test_that(".prepare_outcome with groups = FALSE forms no groups", {
  po <- RDS2:::.prepare_outcome(rdsmadrona$todiseased, groups = FALSE)
  expect_null(po$group)
  expect_null(po$fit_group)
  expect_true(po$is_continuous)
  expect_equal(po$pooled_groups, character(0))
})

test_that(".prepare_outcome shares its mask and type rule with both callers", {
  y <- factor(rdsmadrona$disease)
  sub <- rdsmadrona$degree > 3
  a <- RDS2:::.prepare_outcome(y, subset = sub, groups = FALSE)
  b <- RDS2:::.prepare_outcome(y, subset = sub, groups = TRUE)
  expect_identical(a$mask, b$mask)
  expect_identical(a$is_continuous, b$is_continuous)
})

test_that(".prepare_outcome enforces the too-few-observations guards", {
  y <- factor(c("a", "b", "a", "b", "a"))
  expect_error(RDS2:::.prepare_outcome(y, subset = rep(FALSE, 5)),
               "no subjects remain")
  expect_error(RDS2:::.prepare_outcome(y, subset = c(TRUE, TRUE, FALSE, FALSE,
                                                     FALSE)),
               "only 2 subject")
})
