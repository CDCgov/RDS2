# rds_pool() and rds_pool_weights(): combining disjoint RDS samples.
#
# (test-pooling.R is a different subject entirely -- pooling RARE GROUPS inside
# one fit's transition matrix. This file is about pooling SITES.)
#
# Everything here is checkable in closed form, so it is checked in closed form
# rather than against a regression value: the point estimate against the
# N_h-weighted average computed by hand, and the analytic standard error
# against sqrt(sum (N_h/N)^2 se_h^2). The one Monte Carlo assertion -- that
# the independent-draw interval agrees with the analytic one -- is the claim
# that the draw construction is right, so it is run at enough draws to be a
# real test.

data(rdsmadrona, package = "RDS2")

# Two genuinely disjoint sites: split by SEED, so each side is a complete
# forest. Splitting on row number would cut trees in half and leave recruits
# whose recruiter is in the other site.
pool_sid <- rds_seed_id(id, recruiter_id, data = rdsmadrona)
pool_north <- pool_sid %in% unique(pool_sid)[c(TRUE, FALSE)]

pool_a <- rds_estimate(factor(disease), data = rdsmadrona[pool_north, ], time = seq_len(nrow(rdsmadrona[pool_north, ])),
                       population_size = 600)
pool_b <- rds_estimate(factor(disease), data = rdsmadrona[!pool_north, ], time = seq_len(nrow(rdsmadrona[!pool_north, ])),
                       population_size = 400)
set.seed(61)
pool_ab <- rds_bootstrap(pool_a, n_samples = 40)
pool_bb <- rds_bootstrap(pool_b, n_samples = 40)

# ---- the point estimate ----------------------------------------------------

test_that("the pooled estimate is the N-weighted average, exactly", {
  p <- rds_pool(north = pool_a, south = pool_b)
  expect_equal(unname(p$estimate[["1"]]),
               (600 * pool_a$estimate[["1"]] +
                400 * pool_b$estimate[["1"]]) / 1000)
  expect_equal(sum(p$estimate), 1)
  expect_equal(p$population_size, 1000)
})

test_that("site shares and sizes are reported", {
  p <- rds_pool(north = pool_a, south = pool_b)
  expect_equal(p$sites$share, c(0.6, 0.4))
  expect_equal(p$sites$site, c("north", "south"))
  expect_equal(sum(p$sites$n), nrow(rdsmadrona))
})

test_that("population_size can be given explicitly and overrides the fits", {
  p <- rds_pool(pool_a, pool_b, population_size = c(500, 500))
  expect_equal(unname(p$estimate[["1"]]),
               mean(c(pool_a$estimate[["1"]], pool_b$estimate[["1"]])))
})

test_that("estimates can be passed as a list, named or not", {
  a <- rds_pool(north = pool_a, south = pool_b)
  b <- rds_pool(list(north = pool_a, south = pool_b))
  expect_equal(a$estimate, b$estimate)
  unnamed <- rds_pool(list(pool_a, pool_b))
  expect_equal(unnamed$sites$site, c("site1", "site2"))
})

# ---- the interval ----------------------------------------------------------

test_that("the analytic standard error is the independence formula", {
  a2 <- pool_ab; a2$replicates <- NULL       # force the analytic branch
  b2 <- pool_bb; b2$replicates <- NULL
  p <- rds_pool(north = a2, south = b2)
  expect_equal(p$variance_source, "analytic (site standard errors combined)")
  expect_equal(unname(p$se[["1"]]),
               sqrt((0.6 * pool_ab$se[["1"]])^2 +
                    (0.4 * pool_bb$se[["1"]])^2))
})

test_that("the independent-draw interval agrees with the analytic one", {
  set.seed(62)
  p_draw <- rds_pool(north = pool_ab, south = pool_bb, n_draws = 20000)
  a2 <- pool_ab; a2$replicates <- NULL
  b2 <- pool_bb; b2$replicates <- NULL
  p_an <- rds_pool(north = a2, south = b2)
  expect_equal(p_draw$variance_source, "pooled replicate draws")
  # Both estimate the same variance; at 20000 draws the Monte Carlo error in
  # the draw version is small next to the 40-replicate error already in both.
  expect_equal(unname(p_draw$se[["1"]]), unname(p_an$se[["1"]]),
               tolerance = 0.05)
})

test_that("the pooled draws are centred on the pooled estimate", {
  set.seed(63)
  p <- rds_pool(north = pool_ab, south = pool_bb, n_draws = 5000)
  expect_lt(abs(mean(p$replicates[, "1"]) -
                mean(0.6 * pool_ab$replicates[, "1"] +
                     0.4 * pool_bb$replicates[, "1"])),
            4 * p$se[["1"]] / sqrt(5000) + 0.01)
  expect_equal(dim(p$replicates), c(5000L, 2L))
  expect_equal(unname(rowSums(p$replicates)), rep(1, 5000), tolerance = 1e-8)
})

test_that("unequal replicate counts are handled without discarding any", {
  set.seed(64)
  few <- rds_bootstrap(pool_b, n_samples = 11)
  p <- rds_pool(north = pool_ab, south = few, n_draws = 500)
  expect_equal(nrow(p$replicates), 500L)
  expect_true(is.finite(p$se[["1"]]))
})

test_that("the interval is estimate +/- 1.96 se and confint honours level", {
  set.seed(65)
  p <- rds_pool(north = pool_ab, south = pool_bb, n_draws = 1000)
  expect_equal(unname(p$ci[, 1]), unname(p$estimate - 1.96 * p$se))
  expect_equal(unname(confint(p)), unname(p$ci), tolerance = 1e-3)
  expect_true(all(confint(p, level = 0.99)[, 2] > confint(p)[, 2]))
  expect_equal(coef(p), p$estimate)
})

test_that("pooling with no bootstrap gives a point estimate and says so", {
  p <- rds_pool(north = pool_a, south = pool_b)
  expect_true(all(is.na(p$se)))
  expect_equal(p$variance_source, "none (no site was bootstrapped)")
  out <- paste(capture.output(print(p)), collapse = " ")
  expect_true(grepl("no confidence interval", out))
})

test_that("bootstrapping only some sites is refused rather than half-counted", {
  expect_error(rds_pool(north = pool_ab, south = pool_b),
               "Bootstrap all of them or none")
})

# ---- continuous outcomes ---------------------------------------------------

test_that("continuous estimates pool to a scalar", {
  ca <- rds_estimate(todiseased, data = rdsmadrona[pool_north, ], time = seq_len(nrow(rdsmadrona[pool_north, ])),
                     population_size = 600)
  cb <- rds_estimate(todiseased, data = rdsmadrona[!pool_north, ], time = seq_len(nrow(rdsmadrona[!pool_north, ])),
                     population_size = 400)
  p <- rds_pool(north = ca, south = cb)
  expect_equal(unname(p$estimate),
               (600 * ca$estimate + 400 * cb$estimate) / 1000)
  expect_equal(rownames(p$ci), "mean")
  expect_true(grepl("estimate", paste(capture.output(print(p)),
                                      collapse = " ")))
})

# ---- level alignment -------------------------------------------------------

test_that("a level missing from one site is treated as zero prevalence there", {
  # Site b never observes level "1".
  fake <- pool_b
  fake$estimate <- c("0" = 1)
  p <- rds_pool(north = pool_a, south = fake)
  expect_equal(names(p$estimate), c("0", "1"))
  expect_equal(unname(p$estimate[["1"]]), 0.6 * pool_a$estimate[["1"]])
})

# ---- validation ------------------------------------------------------------

test_that("pooling needs at least two estimates", {
  expect_error(rds_pool(pool_a), "at least two")
})

test_that("non-estimates are refused", {
  expect_error(rds_pool(pool_a, data.frame(x = 1)), "not estimates")
})

test_that("a site with no population size is refused by name", {
  no_n <- rds_estimate(factor(disease), data = rdsmadrona[!pool_north, ])
  expect_error(rds_pool(north = pool_a, south = no_n), "`south`")
  expect_error(rds_pool(north = pool_a, south = no_n), "population size")
})

test_that("mixing a continuous and a categorical estimate is refused", {
  cb <- rds_estimate(todiseased, data = rdsmadrona[!pool_north, ], time = seq_len(nrow(rdsmadrona[!pool_north, ])),
                     population_size = 400)
  expect_error(rds_pool(north = pool_a, south = cb), "not the same quantity")
})

test_that("a mismatched population_size length is refused", {
  expect_error(rds_pool(pool_a, pool_b, population_size = c(1, 2, 3)),
               "3 value")
})

# ---- rds_pool_weights ------------------------------------------------------

set.seed(71)
pw_a <- rds_replicate_weights(pool_a, n_samples = 6)
pw_b <- rds_replicate_weights(pool_b, n_samples = 6)

test_that("stacking gives one row per subject and one column per replicate", {
  st <- rds_pool_weights(north = pw_a, south = pw_b)
  expect_equal(nrow(st), nrow(rdsmadrona))
  expect_equal(ncol(st), 7L)
  expect_equal(names(st), c("weights", paste0("rep_", 1:6)))
  expect_equal(attr(st, "sites")$population_size, c(600, 400))
})

test_that("each site's rows carry its own population size", {
  st <- rds_pool_weights(north = pw_a, south = pw_b)
  na <- nrow(pw_a)
  expect_equal(sum(st$weights[seq_len(na)]), 600, tolerance = 1e-6)
  expect_equal(sum(st$weights[-seq_len(na)]), 400, tolerance = 1e-6)
  expect_equal(unname(colSums(st)), rep(1000, 7), tolerance = 1e-6)
})

test_that("rows are the sites stacked in the order given", {
  st <- rds_pool_weights(north = pw_a, south = pw_b)
  expect_equal(st$weights[seq_len(nrow(pw_a))], pw_a$weights)
})

test_that("population_size can be overridden", {
  st <- rds_pool_weights(pw_a, pw_b, population_size = c(100, 900))
  expect_equal(sum(st$weights[seq_len(nrow(pw_a))]), 100, tolerance = 1e-6)
  expect_equal(sum(st$weights), 1000, tolerance = 1e-6)
})

test_that("sites with different replicate counts are refused", {
  set.seed(72); short <- rds_replicate_weights(pool_b, n_samples = 3)
  expect_error(rds_pool_weights(north = pw_a, south = short),
               "different numbers of replicate columns")
})

test_that("mixing frames with and without a weights column is refused", {
  set.seed(73)
  bare <- rds_replicate_weights(pool_b, n_samples = 6,
                                include_sample_weights = FALSE)
  expect_error(rds_pool_weights(north = pw_a, south = bare),
               "include_sample_weights")
})

test_that("frames without a weights column stack too", {
  set.seed(74)
  a <- rds_replicate_weights(pool_a, n_samples = 4,
                             include_sample_weights = FALSE)
  b <- rds_replicate_weights(pool_b, n_samples = 4,
                             include_sample_weights = FALSE)
  st <- rds_pool_weights(a, b, population_size = c(600, 400))
  expect_equal(ncol(st), 4L)
  expect_equal(unname(colSums(st)), rep(1000, 4), tolerance = 1e-6)
})

test_that("fewer than two sites, or non-frames, are refused", {
  expect_error(rds_pool_weights(pw_a), "at least two")
  expect_error(rds_pool_weights(pw_a, 1:5), "data frames")
})

test_that("the stacked design reproduces the pooled estimate in survey", {
  skip_if_not_installed("survey")
  st <- rds_pool_weights(north = pw_a, south = pw_b)
  dd <- rbind(rdsmadrona[pool_north, ], rdsmadrona[!pool_north, ])
  d <- survey::svrepdesign(data = dd, weights = st$weights,
                           repweights = st[-1], type = "bootstrap",
                           combined.weights = TRUE)
  m <- survey::svymean(~ factor(disease), d)
  p <- rds_pool(north = pool_a, south = pool_b)
  expect_equal(unname(stats::coef(m)[["factor(disease)1"]]),
               unname(p$estimate[["1"]]), tolerance = 1e-8)
})

# ---- internals -------------------------------------------------------------

test_that(".pool_collect names unnamed sites and unwraps a list", {
  got <- RDS2:::.pool_collect(pool_a, pool_b)
  expect_equal(names(got), c("site1", "site2"))
  got2 <- RDS2:::.pool_collect(list(a = pool_a, pool_b))
  expect_equal(names(got2), c("a", "site2"))
})
