# as.data.frame() on every "context + table" print class extracts the table.
#
# The print methods show context lines and then a table; these methods return
# that table as a data frame so scripts take the numbers without scraping
# output. (as.data.frame.rds_fit is different on purpose: a fit's data frame
# is its per-subject data, an accessor that predates these.)

d <- rdscascade1000

test_that("as.data.frame.rds_estimate: estimate only before a bootstrap", {
  e <- rds_estimate(hiv, data = d, population_size = 1000)
  tab <- as.data.frame(e)
  expect_identical(names(tab), "estimate")
  expect_identical(rownames(tab), names(e$estimate))
  expect_identical(tab$estimate, as.numeric(e$estimate))
})

test_that("as.data.frame.rds_estimate: full table after a bootstrap", {
  e <- rds_estimate(hiv, data = d, population_size = 1000)
  set.seed(2)
  e <- hcg_bootstrap(e, n_samples = 30)
  tab <- as.data.frame(e)
  expect_identical(names(tab), c("estimate", "se", "lower", "upper", "deff"))
  expect_identical(tab$se, as.numeric(e$se))
  expect_identical(tab$lower, unname(e$ci[, 1]))
})

test_that("a continuous outcome gets one row named mean", {
  e <- rds_estimate(age, data = d, population_size = 1000)
  tab <- as.data.frame(e)
  expect_identical(rownames(tab), "mean")
  expect_identical(tab$estimate, as.numeric(e$estimate))
})

test_that("as.data.frame.summary.rds_estimate adds n_eff", {
  e <- rds_estimate(hiv, data = d, population_size = 1000)
  set.seed(2)
  e <- hcg_bootstrap(e, n_samples = 30)
  tab <- as.data.frame(summary(e))
  expect_true("n_eff" %in% names(tab))
  expect_identical(tab$n_eff, as.numeric(summary(e)$n_eff))
})

test_that("as.data.frame.rds_aggregate matches the pooled table", {
  set.seed(3)
  a <- hcg_bootstrap(rds_estimate(hiv, data = d, population_size = 1000),
                     n_samples = 30)
  b <- hcg_bootstrap(rds_estimate(hiv, data = rdscascade2500,
                                  population_size = 2500), n_samples = 30)
  p <- rds_aggregate(west = a, central = b)
  tab <- as.data.frame(p)
  expect_identical(names(tab), c("estimate", "se", "lower", "upper"))
  expect_identical(tab$estimate, as.numeric(p$estimate))
  # Without replicates the se columns are absent, matching the print.
  p2 <- rds_aggregate(west = rds_estimate(hiv, data = d, population_size = 1000),
                 central = rds_estimate(hiv, data = rdscascade2500,
                                        population_size = 2500))
  expect_identical(names(as.data.frame(p2)), "estimate")
})

test_that("as.data.frame.summary.rds_fit gives estimate and mean degree", {
  f <- rds_estimate(hiv, data = d, population_size = 1000)$fit
  tab <- as.data.frame(summary(f))
  expect_identical(names(tab), c("estimate", "mean_degree"))
  expect_identical(rownames(tab), names(f$y_hat))
})

test_that("as.data.frame.rds_differential_activity gives the printed table", {
  a <- rds_differential_activity(degree, hiv, data = d)
  tab <- as.data.frame(a)
  expect_identical(names(tab), c("mean_degree", "ratio"))
  expect_identical(rownames(tab), names(a$mean_degree))
})

test_that("as.data.frame.rds_homophily carries every printed number", {
  h <- rds_homophily(hiv, data = d)
  tab <- as.data.frame(h)
  expect_identical(names(tab),
                   c("coleman", "assortativity", "lambda2", "deff_lower",
                     "ratio"))
  expect_identical(rownames(tab), names(h$coleman))
  expect_identical(unique(tab$assortativity), h$assortativity)
})

test_that("as.data.frame.rds_fit still returns per-subject data", {
  f <- rds_estimate(hiv, data = d, population_size = 1000)$fit
  expect_identical(nrow(as.data.frame(f)), nrow(d))
})
