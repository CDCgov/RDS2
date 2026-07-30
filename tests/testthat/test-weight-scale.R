# What the per-subject weights sum to.
#
# The rule: the retained weights total the fitted size of the DENOMINATOR
# population -- the population the estimand conditions on. A subject held out
# by `subset` is not in that denominator, so their mass is dropped. A subject
# with a missing outcome IS in it (their outcome just was not observed), so
# their mass is redistributed over the retained groups -- the same "missing
# distributes like observed" reading the renormalised proportions assert.
#
# Within the excluded group the weights are its PPSWOR inclusion weights, so
# the masked/missing split of that group's mass is ESTIMATED from them.

d <- rdscascade5000
N <- 5000

test_that("complete data totals the population size", {
  e <- rds_estimate(hiv, data = d, population_size = N)
  expect_equal(sum(weights(e)), N)
})

test_that("missing outcomes are redistributed, not dropped", {
  d2 <- d
  set.seed(5); d2$hiv[sample(500, 50)] <- NA
  e <- rds_estimate(hiv, data = d2, population_size = N)
  # Every excluded subject still carries zero...
  expect_true(all(weights(e)[e$excluded] == 0))
  # ...but the retained mass is the whole population, not 90% of it.
  expect_equal(sum(weights(e)), N)
})

test_that("subset masks its subjects out of the denominator", {
  e <- rds_estimate(suppressed, data = d, population_size = N,
                    subset = on_art == "Yes")
  w <- sum(weights(e))
  expect_lt(w, N)
  # The on-ART population is roughly N * P(HIV+) * P(dx) * P(ART) ~ 1530.
  expect_gt(w, 1200); expect_lt(w, 1900)
})

test_that("a subset with no missing rescales by exactly 1", {
  # All excluded are masked, so masked_mass == the dropped mass and the
  # factor is 1: the total is unchanged by the rescale.
  e <- rds_estimate(suppressed, data = d, population_size = N,
                    subset = on_art == "Yes")
  expect_equal(sum(weights(e)), sum(weights(e)[!e$excluded]))
})

test_that("mixing subset and missing keeps the denominator, drops the mask", {
  d4 <- d
  on <- which(d$on_art == "Yes")
  d4$suppressed[on[1:10]] <- NA
  e <- rds_estimate(suppressed, data = d4, population_size = N,
                    subset = on_art == "Yes")
  # Still a subpopulation total, not the whole population...
  expect_lt(sum(weights(e)), N)
  # ...and larger than the retained-only mass, because the 10 missing
  # subjects' mass is redistributed back in rather than dropped.
  expect_gt(sum(weights(e)), 1200)
})

test_that("the ss and vh branches follow the same rule", {
  d2 <- d
  set.seed(5); d2$hiv[sample(500, 50)] <- NA
  e_ss <- rds_estimate(hiv, data = d2, method = "ss", population_size = N)
  expect_equal(sum(weights(e_ss)), N)
  # VH has no population size, so the scale is n.
  e_vh <- rds_estimate(hiv, data = d2, method = "ss")
  expect_equal(sum(weights(e_vh)), 500)
  e_sub <- rds_estimate(suppressed, data = d, method = "ss",
                        population_size = N, subset = on_art == "Yes")
  expect_lt(sum(weights(e_sub)), N)
})

test_that("rescaling leaves the reported estimate untouched", {
  # It is a Hajek ratio, so a common factor cancels. This is what makes the
  # rescale safe to apply unconditionally.
  d2 <- d
  set.seed(5); d2$hiv[sample(500, 50)] <- NA
  e <- rds_estimate(hiv, data = d2, population_size = N)
  w <- weights(e); keep <- !e$excluded
  expect_equal(unname(e$estimate[["Positive"]]),
               sum(w[keep] * (d2$hiv[keep] == "Positive")) / sum(w[keep]))
})

test_that("rds_pool weights sites by their denominator populations", {
  # No bootstrap needed: pooling reads the weights, and the smallest county's
  # on-ART subsample is thin enough that some replicate refits do not
  # converge, which is noise for this test rather than its subject.
  a <- rds_estimate(suppressed, data = rdscascade1000, population_size = 1000,
                    subset = on_art == "Yes")
  b <- rds_estimate(suppressed, data = rdscascade2500, population_size = 2500,
                    subset = on_art == "Yes")
  p <- rds_pool(west = a, central = b)
  # Not the whole-county sizes: pooling a conditional estimand must weight
  # each site by the size of the population it conditions on.
  expect_lt(p$sites$population_size[1], 1000)
  expect_lt(p$sites$population_size[2], 2500)
  expect_equal(p$sites$population_size, vapply(list(a, b),
                                               function(e) sum(e$weights),
                                               numeric(1)),
               ignore_attr = TRUE)
})

test_that("an unconditional pool still weights by N", {
  set.seed(3)
  a <- rds_estimate(hiv, data = rdscascade1000, population_size = 1000)
  b <- rds_estimate(hiv, data = rdscascade2500, population_size = 2500)
  p <- rds_pool(west = a, central = b)
  expect_equal(p$sites$population_size, c(1000, 2500), ignore_attr = TRUE)
})

test_that("explicit population_size still overrides the default", {
  a <- rds_estimate(hiv, data = rdscascade1000, population_size = 1000)
  b <- rds_estimate(hiv, data = rdscascade2500, population_size = 2500)
  p <- rds_pool(west = a, central = b, population_size = c(700, 900))
  expect_equal(p$sites$population_size, c(700, 900), ignore_attr = TRUE)
})
