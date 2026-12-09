# rds_aggregate() and rds_aggregate_weights(): combining disjoint RDS samples.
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
pool_ab <- hcg_bootstrap(pool_a, n_samples = 40)
pool_bb <- hcg_bootstrap(pool_b, n_samples = 40)

# ---- the point estimate ----------------------------------------------------

test_that("the pooled estimate is the N-weighted average, exactly", {
  p <- rds_aggregate(north = pool_a, south = pool_b)
  expect_equal(unname(p$estimate[["1"]]),
               (600 * pool_a$estimate[["1"]] +
                400 * pool_b$estimate[["1"]]) / 1000)
  expect_equal(sum(p$estimate), 1)
  expect_equal(p$population_size, 1000)
})

test_that("site shares and sizes are reported", {
  p <- rds_aggregate(north = pool_a, south = pool_b)
  expect_equal(p$sites$share, c(0.6, 0.4))
  expect_equal(p$sites$site, c("north", "south"))
  expect_equal(sum(p$sites$n), nrow(rdsmadrona))
})

test_that("population_size can be given explicitly and overrides the fits", {
  p <- rds_aggregate(pool_a, pool_b, population_size = c(500, 500))
  expect_equal(unname(p$estimate[["1"]]),
               mean(c(pool_a$estimate[["1"]], pool_b$estimate[["1"]])))
})

test_that("estimates can be passed as a list, named or not", {
  a <- rds_aggregate(north = pool_a, south = pool_b)
  b <- rds_aggregate(list(north = pool_a, south = pool_b))
  expect_equal(a$estimate, b$estimate)
  unnamed <- rds_aggregate(list(pool_a, pool_b))
  expect_equal(unnamed$sites$site, c("site1", "site2"))
})

# ---- the interval ----------------------------------------------------------

test_that("the standard error is the independence formula", {
  # Now the only route, replicates present or not.
  p <- rds_aggregate(north = pool_ab, south = pool_bb)
  expect_equal(p$variance_source, "site standard errors combined analytically")
  expect_equal(unname(p$se[["1"]]),
               sqrt((0.6 * pool_ab$se[["1"]])^2 +
                    (0.4 * pool_bb$se[["1"]])^2))
})

test_that("removing the replicates does not change the interval", {
  # The se never came from their spread, so dropping them is inert.
  a2 <- pool_ab; a2$replicates <- NULL
  b2 <- pool_bb; b2$replicates <- NULL
  expect_equal(rds_aggregate(north = a2, south = b2)$se,
               rds_aggregate(north = pool_ab, south = pool_bb)$se)
})

test_that("pooled replicates pair by index and are proportions", {
  p <- rds_aggregate(north = pool_ab, south = pool_bb)
  expect_equal(unname(p$replicates[3, "1"]),
               unname(0.6 * pool_ab$replicates[3, "1"] +
                        0.4 * pool_bb$replicates[3, "1"]))
  expect_equal(unname(rowSums(p$replicates)),
               rep(1, nrow(p$replicates)), tolerance = 1e-8)
})

test_that("unequal replicate counts truncate to the shortest site", {
  set.seed(64)
  few <- hcg_bootstrap(pool_b, n_samples = 11)
  p <- rds_aggregate(north = pool_ab, south = few)
  expect_equal(nrow(p$replicates), 11L)
  # The se is unaffected by the truncation: it never reads the replicates.
  expect_equal(unname(p$se[["1"]]),
               sqrt((0.6 * pool_ab$se[["1"]])^2 + (0.4 * few$se[["1"]])^2))
})

test_that("the interval is estimate +/- 1.96 se and confint honours level", {
  set.seed(65)
  p <- rds_aggregate(north = pool_ab, south = pool_bb)
  expect_equal(unname(p$ci[, 1]), unname(p$estimate - 1.96 * p$se))
  expect_equal(unname(confint(p)), unname(p$ci), tolerance = 1e-3)
  expect_true(all(confint(p, level = 0.99)[, 2] > confint(p)[, 2]))
  expect_equal(coef(p), p$estimate)
})

test_that("pooling with no bootstrap gives a point estimate and says so", {
  p <- rds_aggregate(north = pool_a, south = pool_b)
  expect_true(all(is.na(p$se)))
  expect_equal(p$variance_source, "none (no site was bootstrapped)")
  out <- paste(capture.output(print(p)), collapse = " ")
  expect_true(grepl("no confidence interval", out))
})

test_that("bootstrapping only some sites is refused rather than half-counted", {
  expect_error(rds_aggregate(north = pool_ab, south = pool_b),
               "Bootstrap all of them or none")
})

# ---- continuous outcomes ---------------------------------------------------

test_that("continuous estimates pool to a scalar", {
  ca <- rds_estimate(todiseased, data = rdsmadrona[pool_north, ], time = seq_len(nrow(rdsmadrona[pool_north, ])),
                     population_size = 600)
  cb <- rds_estimate(todiseased, data = rdsmadrona[!pool_north, ], time = seq_len(nrow(rdsmadrona[!pool_north, ])),
                     population_size = 400)
  p <- rds_aggregate(north = ca, south = cb)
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
  p <- rds_aggregate(north = pool_a, south = fake)
  expect_equal(names(p$estimate), c("0", "1"))
  expect_equal(unname(p$estimate[["1"]]), 0.6 * pool_a$estimate[["1"]])
})

# ---- validation ------------------------------------------------------------

test_that("pooling needs at least two estimates", {
  expect_error(rds_aggregate(pool_a), "at least two")
})

test_that("non-estimates are refused", {
  expect_error(rds_aggregate(pool_a, data.frame(x = 1)), "not estimates")
})

test_that("a site with no population size is refused by name", {
  no_n <- rds_estimate(factor(disease), data = rdsmadrona[!pool_north, ])
  expect_error(rds_aggregate(north = pool_a, south = no_n), "`south`")
  expect_error(rds_aggregate(north = pool_a, south = no_n), "population size")
})

test_that("mixing a continuous and a categorical estimate is refused", {
  cb <- rds_estimate(todiseased, data = rdsmadrona[!pool_north, ], time = seq_len(nrow(rdsmadrona[!pool_north, ])),
                     population_size = 400)
  expect_error(rds_aggregate(north = pool_a, south = cb), "not the same quantity")
})

test_that("a mismatched population_size length is refused", {
  expect_error(rds_aggregate(pool_a, pool_b, population_size = c(1, 2, 3)),
               "3 value")
})

# ---- rds_aggregate_weights ------------------------------------------------------

set.seed(71)
pw_a <- rds_replicate_weights(pool_a, n_samples = 6)
pw_b <- rds_replicate_weights(pool_b, n_samples = 6)

test_that("stacking gives one row per subject and one column per replicate", {
  st <- rds_aggregate_weights(north = pw_a, south = pw_b)
  expect_equal(nrow(st), nrow(rdsmadrona))
  expect_equal(ncol(st), 7L)
  expect_equal(names(st), c("weights", paste0("rep_", 1:6)))
  expect_equal(attr(st, "sites")$population_size, c(600, 400))
})

test_that("each site's rows carry its own population size", {
  st <- rds_aggregate_weights(north = pw_a, south = pw_b)
  na <- nrow(pw_a)
  expect_equal(sum(st$weights[seq_len(na)]), 600, tolerance = 1e-6)
  expect_equal(sum(st$weights[-seq_len(na)]), 400, tolerance = 1e-6)
  expect_equal(unname(colSums(st)), rep(1000, 7), tolerance = 1e-6)
})

test_that("rows are the sites stacked in the order given", {
  st <- rds_aggregate_weights(north = pw_a, south = pw_b)
  expect_equal(st$weights[seq_len(nrow(pw_a))], pw_a$weights)
})

test_that("population_size can be overridden", {
  st <- rds_aggregate_weights(pw_a, pw_b, population_size = c(100, 900))
  expect_equal(sum(st$weights[seq_len(nrow(pw_a))]), 100, tolerance = 1e-6)
  expect_equal(sum(st$weights), 1000, tolerance = 1e-6)
})

test_that("sites with different replicate counts are refused", {
  set.seed(72); short <- rds_replicate_weights(pool_b, n_samples = 3)
  expect_error(rds_aggregate_weights(north = pw_a, south = short),
               "different numbers of replicate columns")
})

test_that("mixing frames with and without a weights column is refused", {
  set.seed(73)
  bare <- rds_replicate_weights(pool_b, n_samples = 6,
                                include_sample_weights = FALSE)
  expect_error(rds_aggregate_weights(north = pw_a, south = bare),
               "include_sample_weights")
})

test_that("frames without a weights column stack too", {
  set.seed(74)
  a <- rds_replicate_weights(pool_a, n_samples = 4,
                             include_sample_weights = FALSE)
  b <- rds_replicate_weights(pool_b, n_samples = 4,
                             include_sample_weights = FALSE)
  st <- rds_aggregate_weights(a, b, population_size = c(600, 400))
  expect_equal(ncol(st), 4L)
  expect_equal(unname(colSums(st)), rep(1000, 4), tolerance = 1e-6)
})

test_that("fewer than two sites, or non-frames, are refused", {
  expect_error(rds_aggregate_weights(pw_a), "at least two")
  expect_error(rds_aggregate_weights(pw_a, 1:5), "data frames")
})

test_that("the stacked design reproduces the pooled estimate in survey", {
  skip_if_not_installed("survey")
  st <- rds_aggregate_weights(north = pw_a, south = pw_b)
  dd <- rbind(rdsmadrona[pool_north, ], rdsmadrona[!pool_north, ])
  d <- survey::svrepdesign(data = dd, weights = st$weights,
                           repweights = st[-1], type = "bootstrap",
                           combined.weights = TRUE)
  m <- survey::svymean(~ factor(disease), d)
  p <- rds_aggregate(north = pool_a, south = pool_b)
  expect_equal(unname(stats::coef(m)[["factor(disease)1"]]),
               unname(p$estimate[["1"]]), tolerance = 1e-8)
})

# ---- internals -------------------------------------------------------------

test_that(".aggregate_collect names unnamed sites and unwraps a list", {
  got <- RDS2:::.aggregate_collect(pool_a, pool_b)
  expect_equal(names(got), c("site1", "site2"))
  got2 <- RDS2:::.aggregate_collect(list(a = pool_a, pool_b))
  expect_equal(names(got2), c("a", "site2"))
})

# ---- the pooled variance is closed form -------------------------------------

test_that("the pooled se is deterministic and matches the closed form", {
  bw <- hcg_bootstrap(rds_estimate(hiv, data = rdswest,
                                   population_size = 12000), n_samples = 40)
  bn <- hcg_bootstrap(rds_estimate(hiv, data = rdsnorth,
                                   population_size = 4000), n_samples = 40)
  # Same inputs must give the same interval every time: no RNG in pooling.
  a <- rds_aggregate(west = bw, north = bn)
  b <- rds_aggregate(west = bw, north = bn)
  expect_identical(a$se, b$se)

  share <- c(12000, 4000) / 16000
  expect_equal(unname(a$se[["Positive"]]),
               sqrt(sum(share^2 * c(bw$se[["Positive"]],
                                    bn$se[["Positive"]])^2)))
})

test_that("pooled replicates truncate to the shortest site", {
  bw <- hcg_bootstrap(rds_estimate(hiv, data = rdswest,
                                   population_size = 12000), n_samples = 40)
  bn <- hcg_bootstrap(rds_estimate(hiv, data = rdsnorth,
                                   population_size = 4000), n_samples = 25)
  p <- rds_aggregate(west = bw, north = bn)
  expect_equal(nrow(p$replicates), 25L)
  # Row i is the share-weighted combination of each site's replicate i.
  share <- c(12000, 4000) / 16000
  expect_equal(unname(p$replicates[1, "Positive"]),
               unname(share[1] * bw$replicates[1, "Positive"] +
                        share[2] * bn$replicates[1, "Positive"]))
})

test_that("the replicates are returned but do not drive the se", {
  bw <- hcg_bootstrap(rds_estimate(hiv, data = rdswest,
                                   population_size = 12000), n_samples = 40)
  bn <- hcg_bootstrap(rds_estimate(hiv, data = rdsnorth,
                                   population_size = 4000), n_samples = 40)
  p <- rds_aggregate(west = bw, north = bn)
  expect_false(is.null(p$replicates))
  # Not equal in general: one is exact, the other a 40-draw sample estimate.
  expect_false(isTRUE(all.equal(unname(p$se[["Positive"]]),
                               sd(p$replicates[, "Positive"]))))
})

test_that("n_draws is gone", {
  bw <- hcg_bootstrap(rds_estimate(hiv, data = rdswest,
                                   population_size = 12000), n_samples = 40)
  bn <- hcg_bootstrap(rds_estimate(hiv, data = rdsnorth,
                                   population_size = 4000), n_samples = 40)
  # Swallowed by `...` and refused by the estimate check, rather than
  # silently ignored.
  expect_error(rds_aggregate(west = bw, north = bn, n_draws = 500),
               "are not estimates")
  expect_null(rds_aggregate(west = bw, north = bn)$n_draws)
})

# ---- continuous outcomes ---------------------------------------------------
# The plan promises pooling "handles continuous outcomes unchanged"
# (RDS2_USABILITY_PLAN.md, rds_aggregate_weights); until 2026-08-16 nothing
# pinned it.

test_that("pooling a continuous estimand is the N-weighted mean of means", {
  bw <- hcg_bootstrap(rds_estimate(age, data = rdswest,
                                   population_size = 12000,
                                   small_fraction = TRUE), n_samples = 25)
  bn <- hcg_bootstrap(rds_estimate(age, data = rdsnorth,
                                   population_size = 4000,
                                   small_fraction = TRUE), n_samples = 25)
  p <- rds_aggregate(west = bw, north = bn)

  Nw <- sum(weights(bw)); Nn <- sum(weights(bn))
  by_hand <- (Nw * bw$estimate + Nn * bn$estimate) / (Nw + Nn)
  expect_equal(unname(p$estimate), unname(by_hand))
  expect_true(is.finite(p$se) && p$se > 0)
  expect_true(p$ci[1] < p$estimate && p$estimate < p$ci[2])
})

test_that("stacked replicate weights carry a continuous estimand", {
  set.seed(707)
  rw <- rds_replicate_weights(
    rds_estimate(age, data = rdswest, population_size = 12000,
                 small_fraction = TRUE), n_samples = 8)
  rn <- rds_replicate_weights(
    rds_estimate(age, data = rdsnorth, population_size = 4000,
                 small_fraction = TRUE), n_samples = 8)
  s <- rds_aggregate_weights(west = rw, north = rn)

  expect_equal(dim(s), c(nrow(rdswest) + nrow(rdsnorth), 9L))
  expect_false(anyNA(s))
  # Each site's block is scaled to its own population, so every column
  # totals the combined population.
  expect_equal(unname(colSums(s)), rep(12000 + 4000, 9L), tolerance = 1e-6)
  # And the stacked sample-weight column reproduces the pooled mean.
  ages <- c(rdswest$age, rdsnorth$age)
  expect_equal(sum(s$weights * ages) / sum(s$weights),
               unname((12000 * sum(rw$weights * rdswest$age) / sum(rw$weights) +
                        4000 * sum(rn$weights * rdsnorth$age) / sum(rn$weights)) /
                       16000),
               tolerance = 1e-8)
})

# ---- ci_type ---------------------------------------------------------------
#
# RDS2_CI_TYPE_PLAN.md. The se is the closed form under both types; only the
# limits move. Zero-count levels keep their present behaviour here (ruling
# 2026-12-08): that question is a separate task.

test_that("the default pooled interval is normal and unchanged", {
  p <- rds_aggregate(north = pool_ab, south = pool_bb)
  expect_identical(p$ci_type, "normal")
  expect_equal(unname(p$ci[, 1]), unname(p$estimate - 1.96 * p$se))
  expect_equal(unname(p$ci[, 2]), unname(p$estimate + 1.96 * p$se))
  expect_true(grepl("1.96 se, truncated",
                    paste(capture.output(print(p)), collapse = " ")))
})

test_that("pooled percentile limits are quantiles of the pooled replicates", {
  n <- rds_aggregate(north = pool_ab, south = pool_bb)
  expect_message(p <- rds_aggregate(north = pool_ab, south = pool_bb,
                               ci_type = "percentile"), "1000 or more")
  expect_identical(p$ci_type, "percentile")
  expect_equal(unname(p$ci),
               unname(t(apply(p$replicates, 2, quantile,
                              probs = c(0.025, 0.975)))))
  # nothing else moves
  expect_identical(p$se, n$se)
  expect_identical(p$estimate, n$estimate)
  expect_identical(p$replicates, n$replicates)
  expect_true(grepl("percentiles",
                    paste(capture.output(print(p)), collapse = " ")))
  # deterministic
  expect_identical(suppressMessages(rds_aggregate(north = pool_ab, south = pool_bb,
                                             ci_type = "percentile"))$ci,
                   p$ci)
})

test_that("the sites' own ci_type does not matter to the pool", {
  a <- pool_ab; a$ci_type <- "percentile"
  a$ci <- confint(pool_ab, ci_type = "percentile")
  for (ty in c("normal", "percentile")) {
    x <- suppressMessages(rds_aggregate(north = a, south = pool_bb, ci_type = ty))
    y <- suppressMessages(rds_aggregate(north = pool_ab, south = pool_bb,
                                   ci_type = ty))
    expect_identical(x$ci, y$ci, info = ty)
    expect_identical(x$se, y$se, info = ty)
  }
})

test_that("both types need the same thing from the sites", {
  for (ty in c("normal", "percentile")) {
    # none bootstrapped: a point estimate and no interval
    p <- rds_aggregate(north = pool_a, south = pool_b, ci_type = ty)
    expect_true(all(is.na(p$se)), info = ty)
    expect_true(all(is.na(p$ci)), info = ty)
    expect_true(all(is.na(confint(p))), info = ty)
    # some bootstrapped: the same refusal
    expect_error(rds_aggregate(north = pool_ab, south = pool_b, ci_type = ty),
                 "Bootstrap all of them or none", info = ty)
  }
})

test_that("stripped replicates still pool normally but cannot give percentiles", {
  a2 <- pool_ab; a2$replicates <- NULL
  expect_silent(rds_aggregate(north = a2, south = pool_bb))
  expect_error(rds_aggregate(north = a2, south = pool_bb, ci_type = "percentile"),
               "no bootstrap replicates")
})

test_that("confint on a pooled object honours type and level", {
  p <- rds_aggregate(north = pool_ab, south = pool_bb)
  q <- t(apply(p$replicates, 2, quantile, probs = c(0.05, 0.95)))
  expect_equal(unname(confint(p, ci_type = "percentile", level = 0.9)), unname(q))
  pp <- suppressMessages(rds_aggregate(north = pool_ab, south = pool_bb,
                                  ci_type = "percentile"))
  expect_equal(unname(confint(pp)), unname(pp$ci))
  expect_equal(unname(confint(pp, ci_type = "normal")), unname(confint(p)))
})

test_that("the pooled normal interval is truncated to [0, 1]", {
  a <- pool_ab; b <- pool_bb
  a$se[] <- 0.4; b$se[] <- 0.4
  p <- rds_aggregate(north = a, south = b)
  expect_true(all(p$ci[, "lower"] >= 0) && all(p$ci[, "upper"] <= 1))
  expect_true(any(p$ci[, "lower"] == 0) && any(p$ci[, "upper"] == 1))
  # the se is still the closed form, not something read back from the limits
  expect_equal(unname(p$se[["1"]]), sqrt((0.6 * 0.4)^2 + (0.4 * 0.4)^2))
  expect_true(all(confint(p, level = 0.99) >= 0 &
                  confint(p, level = 0.99) <= 1))
})

test_that("a level absent at one site pools as it always has, under both types", {
  # Three levels at one site, two at the other: the absent level is 0 there,
  # with se 0 and an all-zero replicate column.
  a <- pool_ab; b <- pool_bb
  names(b$estimate) <- names(b$se) <- colnames(b$replicates) <- c("0", "2")
  n <- rds_aggregate(north = a, south = b)
  expect_equal(names(n$estimate), c("0", "1", "2"))
  expect_equal(unname(n$replicates[, "1"]),
               unname(0.6 * a$replicates[, "1"]))
  expect_equal(unname(n$replicates[, "2"]),
               unname(0.4 * b$replicates[, "2"]))
  expect_equal(unname(n$se[["1"]]), 0.6 * a$se[["1"]])
  p <- suppressWarnings(suppressMessages(
    rds_aggregate(north = a, south = b, ci_type = "percentile")))
  expect_identical(p$replicates, n$replicates)
  expect_identical(p$se, n$se)
})

test_that("confint on an aggregate refuses an argument it does not use", {
  p <- rds_aggregate(north = pool_ab, south = pool_bb)
  expect_error(confint(p, type = "percentile"), "ci_type")
  expect_error(confint(p, levle = 0.9), "`levle`")
  expect_silent(confint(p, ci_type = "percentile"))
})
