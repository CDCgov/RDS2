# What the per-subject weights sum to.
#
# The rule: the retained weights total the fitted size of the DENOMINATOR
# population -- the population the estimand conditions on. A subject held out
# by `subset` is not in that denominator, so their mass is dropped. A subject
# with a missing outcome IS in it (their outcome just was not observed), so
# their mass is redistributed over the retained groups -- the same "missing
# distributes like observed" reading the renormalised proportions assert.
#
# The reason travels in the VALUE, as a second reserved level, so masked and
# missing are separate groups in the fit and the split is COUNTED. A bootstrap
# replicate inherits the reason from the group it was drawn into, which is the
# only channel available to a continuous outcome (a numeric cannot carry it).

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

test_that("rds_aggregate weights sites by their denominator populations", {
  # No bootstrap needed: pooling reads the weights, and the smallest county's
  # on-ART subsample is thin enough that some replicate refits do not
  # converge, which is noise for this test rather than its subject.
  a <- rds_estimate(suppressed, data = rdscascade1000, population_size = 1000,
                    subset = on_art == "Yes")
  b <- rds_estimate(suppressed, data = rdscascade2500, population_size = 2500,
                    subset = on_art == "Yes")
  p <- rds_aggregate(west = a, central = b)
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
  p <- rds_aggregate(west = a, central = b)
  expect_equal(p$sites$population_size, c(1000, 2500), ignore_attr = TRUE)
})

test_that("explicit population_size still overrides the default", {
  a <- rds_estimate(hiv, data = rdscascade1000, population_size = 1000)
  b <- rds_estimate(hiv, data = rdscascade2500, population_size = 2500)
  p <- rds_aggregate(west = a, central = b, population_size = c(700, 900))
  expect_equal(p$sites$population_size, c(700, 900), ignore_attr = TRUE)
})

# ---- the reason travels in the value ---------------------------------------

test_that("the two reserved levels are separate groups in the fit", {
  e <- rds_estimate(suppressed, data = d, population_size = N,
                    subset = on_art == "Yes")
  expect_true(RDS2:::.rds_excluded_subset %in% names(e$fit$y_hat))
  # ...and neither reaches the reported estimate.
  expect_false(any(names(e$estimate) %in% RDS2:::.rds_reserved))
})

test_that("masked and missing occupy different groups when both are present", {
  d4 <- d
  on <- which(d$on_art == "Yes")
  d4$suppressed[on[1:10]] <- NA
  e <- rds_estimate(suppressed, data = d4, population_size = N,
                    subset = on_art == "Yes")
  expect_true(all(RDS2:::.rds_reserved %in% names(e$fit$y_hat)))
  # The split is now COUNTED, so the denominator tracks the subset-only
  # value instead of drifting as it did when the split was estimated.
  base <- sum(weights(rds_estimate(suppressed, data = d, population_size = N,
                                   subset = on_art == "Yes")))
  expect_lt(abs(sum(weights(e)) - base) / base, 0.03)
})

test_that("a continuous subset estimate keeps the denominator scale", {
  # The case that motivated reading the reason off the drawn group: a numeric
  # outcome cannot carry it, but its fitted BIN can.
  e <- rds_estimate(age, data = d, population_size = N,
                    subset = on_art == "Yes")
  expect_lt(sum(weights(e)), N)
  expect_gt(sum(weights(e)), 1200)
  set.seed(3)
  rw <- rds_replicate_weights(e, n_samples = 10)
  # Replicate columns land on the same scale as the sample column, and vary,
  # because each replicate estimates its own denominator population.
  expect_lt(abs(mean(colSums(rw[-1])) - sum(rw$weights)) / sum(rw$weights), 0.15)
  expect_gt(sd(colSums(rw[-1])), 0)
})

test_that("replicate columns match the sample column's scale", {
  for (out in c("categorical", "continuous")) {
    e <- if (out == "categorical") {
      rds_estimate(suppressed, data = d, population_size = N,
                   subset = on_art == "Yes")
    } else {
      rds_estimate(age, data = d, population_size = N,
                   subset = on_art == "Yes")
    }
    set.seed(3)
    rw <- rds_replicate_weights(e, n_samples = 10)
    ratio <- mean(colSums(rw[-1])) / sum(rw$weights)
    expect_gt(ratio, 0.8); expect_lt(ratio, 1.2)
  }
})

test_that("an unconditional estimate has no subset group and constant totals", {
  e <- rds_estimate(hiv, data = d, population_size = N)
  expect_false(RDS2:::.rds_excluded_subset %in% names(e$fit$y_hat))
  set.seed(3)
  rw <- rds_replicate_weights(e, n_samples = 10)
  expect_equal(unname(colSums(rw[-1])), rep(N, 10))
})

# ---- the subset shows in the preamble ---------------------------------------

test_that("the printed preamble names the subset and its share", {
  e <- rds_estimate(suppressed, data = d, population_size = N,
                    subset = on_art == "Yes")
  out <- paste(capture.output(print(e)), collapse = "\n")
  expect_match(out, 'subset = on_art == "Yes"', fixed = TRUE)
  expect_match(out, "% of the population")
  # The share is the fitted one, not n_retained/n.
  expect_equal(e$subset_share, sum(weights(e)) / N, tolerance = 1e-8)
})

test_that("the subset line survives bootstrapping and summary", {
  e <- rds_estimate(suppressed, data = d, population_size = N,
                    subset = on_art == "Yes")
  set.seed(1)
  b <- hcg_bootstrap(e, n_samples = 10)
  expect_match(paste(capture.output(print(b)), collapse = "\n"),
               "subset = ")
  expect_match(paste(capture.output(print(summary(b))), collapse = "\n"),
               "subset = ")
})

test_that("no subset means no subset line", {
  out <- paste(capture.output(
    print(rds_estimate(hiv, data = d, population_size = N))), collapse = "\n")
  expect_false(grepl("subset = ", out, fixed = TRUE))
  # Missing outcomes alone are not a subset: nothing was masked out of the
  # denominator, so there is no share to report.
  d2 <- d
  set.seed(5); d2$hiv[sample(500, 50)] <- NA
  e2 <- rds_estimate(hiv, data = d2, population_size = N)
  expect_null(e2$subset_share)
  expect_false(grepl("subset = ",
                     paste(capture.output(print(e2)), collapse = "\n"),
                     fixed = TRUE))
})

test_that("the share is reported on branches with no numeric N", {
  # Small-fraction and VH weights are not on a population scale, so the share
  # has to come from the fitted mass rather than sum(w)/N.
  sf <- rds_estimate(suppressed, data = d, subset = on_art == "Yes")
  expect_true(is.finite(sf$subset_share))
  expect_gt(sf$subset_share, 0.2); expect_lt(sf$subset_share, 0.45)
  vh <- rds_estimate(suppressed, data = d, method = "ss",
                     subset = on_art == "Yes")
  expect_true(is.finite(vh$subset_share))
})

test_that("the label is the expression as written", {
  e <- rds_estimate(suppressed, data = d, population_size = N,
                    subset = on_art == "Yes" & degree > 3)
  expect_equal(e$subset_label, 'on_art == "Yes" & degree > 3')
  # A pre-computed logical vector labels as whatever it was called.
  keep <- d$on_art == "Yes"
  expect_equal(rds_estimate(suppressed, data = d, population_size = N,
                            subset = keep)$subset_label, "keep")
})

# ---- rds_aggregate(subset_population = ) -----------------------------------------

test_that("a supplied population_size is read as the whole population", {
  # Census totals passed for a conditional estimand must still weight by the
  # denominator, so they are converted by the fitted subset share.
  sw <- rds_estimate(diagnosed, data = rdswest, population_size = 12000,
                     subset = hiv == "Positive")
  sn <- rds_estimate(diagnosed, data = rdsnorth, population_size = 4000,
                     subset = hiv == "Positive")
  default <- rds_aggregate(west = sw, north = sn)
  totals  <- rds_aggregate(west = sw, north = sn,
                      population_size = c(12000, 4000))
  expect_equal(totals$sites$population_size, default$sites$population_size,
               ignore_attr = TRUE)
  # ...and are nowhere near the whole populations.
  expect_lt(totals$sites$population_size[1], 2000)
})

test_that("subset_population = TRUE uses the values as given", {
  sw <- rds_estimate(diagnosed, data = rdswest, population_size = 12000,
                     subset = hiv == "Positive")
  sn <- rds_estimate(diagnosed, data = rdsnorth, population_size = 4000,
                     subset = hiv == "Positive")
  p <- rds_aggregate(west = sw, north = sn, population_size = c(960, 800),
                subset_population = TRUE)
  expect_equal(p$sites$population_size, c(960, 800), ignore_attr = TRUE)
})

test_that("the conversion is a no-op for an unconditional estimand", {
  a <- rds_estimate(hiv, data = rdswest, population_size = 12000)
  b <- rds_estimate(hiv, data = rdsnorth, population_size = 4000)
  p <- rds_aggregate(a = a, b = b, population_size = c(12000, 4000))
  expect_equal(p$sites$population_size, c(12000, 4000), ignore_attr = TRUE)
})

test_that("a wrong-length population_size is still refused", {
  a <- rds_estimate(hiv, data = rdswest, population_size = 12000)
  b <- rds_estimate(hiv, data = rdsnorth, population_size = 4000)
  expect_error(rds_aggregate(a = a, b = b, population_size = 12000),
               "1 value")
})

test_that("rds_aggregate_weights reads population_size the same way", {
  sw <- rds_estimate(diagnosed, data = rdswest, population_size = 12000,
                     subset = hiv == "Positive")
  sn <- rds_estimate(diagnosed, data = rdsnorth, population_size = 4000,
                     subset = hiv == "Positive")
  set.seed(3)
  rw <- rds_replicate_weights(sw, n_samples = 10)
  rn <- rds_replicate_weights(sn, n_samples = 10)
  # The share rides on the replicate weights, since these are data frames.
  expect_equal(attr(rw, "subset_share"), sw$subset_share)

  total <- function(x) mean(colSums(x[-1]))
  default <- rds_aggregate_weights(west = rw, north = rn)
  census  <- rds_aggregate_weights(west = rw, north = rn,
                              population_size = c(12000, 4000))
  expect_equal(total(census), total(default), tolerance = 1e-8)

  given <- rds_aggregate_weights(west = rw, north = rn,
                            population_size = c(960, 800),
                            subset_population = TRUE)
  expect_equal(total(given), 1760)
})

test_that("unconditional replicate weights are unaffected by the conversion", {
  set.seed(3)
  uw <- rds_replicate_weights(
    rds_estimate(hiv, data = rdswest, population_size = 12000), n_samples = 10)
  un <- rds_replicate_weights(
    rds_estimate(hiv, data = rdsnorth, population_size = 4000), n_samples = 10)
  expect_null(attr(uw, "subset_share"))
  st <- rds_aggregate_weights(a = uw, b = un, population_size = c(12000, 4000))
  expect_equal(mean(colSums(st[-1])), 16000)
})
