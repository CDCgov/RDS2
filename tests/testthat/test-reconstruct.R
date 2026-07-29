# Putting original outcome values back into bootstrap replicates.
#
# The estimators fit on a recoded outcome (quantile bins, or a pooled bucket),
# so a replicate drawn from the fitted model carries bin/bucket labels. Without
# reconstruction a bootstrap can only support statistics of `degree`.

data(rdsmadrona, package = "RDS2")
d <- rdsmadrona
# `data` is bound so that `time` can be resolved HERE. It cannot travel
# through `...`: rds_estimate() evaluates it in its caller's frame, which for
# a variadic wrapper is the wrapper, not the test. The OUTCOME must stay in
# `...` for the opposite reason -- naming it as a formal would make
# substitute() see `outcome` rather than the column expression, and the
# resolution against `data` would never happen.
est <- function(..., data) suppressMessages(suppressWarnings(
  rds_estimate(..., data = data, time = seq_len(nrow(data)))))

# ---- .recon_table / .recon_draw, directly ----------------------------------

test_that(".recon_draw only ever returns values from the matching cell", {
  g   <- factor(c("a","a","a","b","b","b"))
  deg <- c(1, 1, 2, 1, 2, 2)
  val <- c(10, 11, 20, 30, 40, 41)
  tab <- RDS2:::.recon_table(g, deg, val)
  set.seed(1)
  r <- RDS2:::.recon_draw(factor(rep(c("a","b"), each = 50)),
                          rep(c(1, 2), each = 50), tab)
  # (a,1) -> {10,11}; (b,2) -> {40,41}
  expect_true(all(r$value[1:50] %in% c(10, 11)))
  expect_true(all(r$value[51:100] %in% c(40, 41)))
  expect_equal(r$n_fallback, 0)
})

test_that(".recon_draw conditions on degree, not group alone", {
  g   <- factor(rep("a", 4))
  deg <- c(1, 1, 9, 9)
  val <- c(10, 10, 90, 90)
  tab <- RDS2:::.recon_table(g, deg, val)
  set.seed(2)
  r <- RDS2:::.recon_draw(factor(rep("a", 20)), rep(1, 20), tab)
  expect_true(all(r$value == 10))       # never 90, despite same group
})

test_that(".recon_draw falls back to the group margin for an unseen cell", {
  g   <- factor(rep("a", 3))
  deg <- c(1, 2, 3)
  val <- c(11, 22, 33)
  tab <- RDS2:::.recon_table(g, deg, val)
  set.seed(3)
  r <- RDS2:::.recon_draw(factor("a"), 99, tab)   # degree 99 never observed
  expect_equal(r$n_fallback, 1)
  expect_true(r$value %in% val)
})

test_that(".recon_draw reproduces the within-cell distribution", {
  # a lopsided cell: 90% tens, 10% twenties
  g   <- factor(rep("a", 100))
  deg <- rep(1, 100)
  val <- c(rep(10, 90), rep(20, 10))
  tab <- RDS2:::.recon_table(g, deg, val)
  set.seed(4)
  r <- RDS2:::.recon_draw(factor(rep("a", 4000)), rep(1, 4000), tab)
  expect_lt(abs(mean(r$value == 20) - 0.10), 0.02)   # absolute, not relative
})

test_that(".recon_draw preserves type for factors as well as numerics", {
  g   <- factor(rep("bucket", 4))
  val <- factor(c("rare1", "rare1", "rare2", "rare2"))
  tab <- RDS2:::.recon_table(g, c(1, 1, 1, 1), val)
  r <- RDS2:::.recon_draw(factor(rep("bucket", 10)), rep(1, 10), tab)
  expect_true(all(as.character(r$value) %in% c("rare1", "rare2")))
})

# ---- continuous outcomes ---------------------------------------------------

test_that("a replicate carries raw continuous values, not bin labels", {
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  r <- hcg_replicates(fit = e$fit, n_samples = 1, fun = identity)[[1]]
  expect_true(is.numeric(r$outcome))
  expect_true(all(r$outcome %in% d$todiseased))
  expect_gt(length(unique(r$outcome)), 2)      # more than the 2 fitting bins
})

test_that("the fitted group is kept alongside the reconstructed value", {
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  r <- hcg_replicates(fit = e$fit, n_samples = 1, fun = identity)[[1]]
  expect_true("outcome_group" %in% names(r))
  expect_s3_class(r$outcome_group, "factor")
})

test_that("replicates reproduce the sample's unweighted mean", {
  # The replicate is a draw of the same size-biased process, so its UNWEIGHTED
  # mean must centre on the sample's unweighted mean -- not on the weighted
  # estimate. This is the check that the reconstruction is unbiased.
  set.seed(11)
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  v <- unlist(hcg_replicates(fit = e$fit, n_samples = 150,
                            fun = function(b) mean(b$outcome)))
  expect_equal(mean(v), mean(d$todiseased), tolerance = 0.05)
})

test_that("reconstruction preserves within-bin variance", {
  # A bin midpoint would collapse this; a uniform within-cell draw does not.
  set.seed(12)
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  v <- unlist(hcg_replicates(fit = e$fit, n_samples = 60,
                            fun = function(b) sd(b$outcome)))
  expect_equal(mean(v), sd(d$todiseased), tolerance = 0.15)
})

# ---- pooled groups ---------------------------------------------------------

test_that("a replicate carries the original groups, not the pooled bucket", {
  set.seed(13)
  x <- d; x$g <- factor(sample(1:40, nrow(x), replace = TRUE))
  e <- est(g, data = x, population_size = 1000)
  r <- hcg_replicates(fit = e$fit, n_samples = 1, fun = identity)[[1]]
  expect_false(RDS2:::.rds_pooled %in% as.character(r$outcome))
  expect_true(all(as.character(r$outcome) %in% levels(x$g)))
  expect_gt(length(unique(as.character(r$outcome))), length(e$fit$y_hat))
})

test_that("a rare group's bootstrap prevalence tracks its point estimate", {
  set.seed(14)
  x <- d; x$g <- factor(sample(1:40, nrow(x), replace = TRUE))
  e <- est(g, data = x, population_size = 1000)
  v <- unlist(hcg_replicates(fit = e$fit, n_samples = 60,
                            fun = function(b) mean(b$outcome == "7")))
  expect_gt(mean(v), 0)
  expect_lt(abs(mean(v) - mean(x$g == "7")), 0.05)
})

# ---- bookkeeping -----------------------------------------------------------

test_that("the fallback count is reported", {
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  reps <- hcg_replicates(fit = e$fit, n_samples = 5, fun = identity)
  expect_false(is.null(attr(reps, "reconstruction_fallbacks")))
  expect_true(attr(reps, "reconstruction_fallbacks") >= 0)
})

test_that("both engines reconstruct", {
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  for (eng in c("cpp", "r")) {
    r <- hcg_replicates(fit = e$fit, n_samples = 1, fun = identity,
                       engine = eng)[[1]]
    expect_true(is.numeric(r$outcome), info = eng)
    expect_true(all(r$outcome %in% d$todiseased), info = eng)
  }
})

test_that("a fit made without rds_estimate simply skips reconstruction", {
  # hcg() alone records no pre-recoding outcome; replicates then carry the
  # fitted groups, as before, and nothing errors.
  fit <- hcg(factor(disease), data = d, time = seq_len(nrow(d)),
             population_size = 1000, weights = TRUE)
  r <- hcg_replicates(fit = fit, n_samples = 1, fun = identity)[[1]]
  expect_s3_class(r$outcome, "factor")
  expect_false("outcome_group" %in% names(r))
})
