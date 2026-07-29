# Pooling rare groups for the transition fit.
#
# Pooling is internal: it changes how the model is FITTED, never what is
# reported. These tests pin that boundary, the guards that stop it firing on
# variables where every level is the question, and the parameters.

data(rdsmadrona, package = "RDS2")
d <- rdsmadrona
n <- nrow(d)

many <- function(k = 40, seed = 1) {
  set.seed(seed); x <- d; x$g <- factor(sample(seq_len(k), n, replace = TRUE)); x
}
# `data` is bound so that `time` can be resolved HERE. It cannot travel
# through `...`: rds_estimate() evaluates it in its caller's frame, which for
# a variadic wrapper is the wrapper, not the test. The OUTCOME must stay in
# `...` for the opposite reason -- naming it as a formal would make
# substitute() see `outcome` rather than the column expression, and the
# resolution against `data` would never happen.
est <- function(..., data) suppressMessages(suppressWarnings(
  rds_estimate(..., data = data, time = seq_len(nrow(data)))))

# ---- .pool_rare_groups, directly -------------------------------------------

test_that(".pool_rare_groups combines only groups below the limit", {
  g <- factor(rep(c("a", "b", "c", "d", "e"), c(100, 100, 5, 4, 3)))
  p <- RDS2:::.pool_rare_groups(g, limit = 10, min_groups = 5)
  expect_setequal(p$pooled, c("c", "d", "e"))
  expect_equal(p$n_pooled, 12)
  expect_setequal(levels(p$group), c("a", "b", RDS2:::.rds_pooled))
})

test_that(".pool_rare_groups is a no-op below min_groups", {
  g <- factor(rep(c("a", "b", "c", "d"), c(100, 100, 5, 4)))
  p <- RDS2:::.pool_rare_groups(g, limit = 10, min_groups = 5)
  expect_length(p$pooled, 0)
  expect_identical(p$group, g)
})

test_that(".pool_rare_groups needs at least two rare groups", {
  # pooling one group with itself changes nothing
  g <- factor(rep(c("a", "b", "c", "d", "e"), c(100, 100, 100, 100, 5)))
  p <- RDS2:::.pool_rare_groups(g, limit = 10, min_groups = 5)
  expect_length(p$pooled, 0)
  expect_identical(p$group, g)
})

test_that(".pool_rare_groups never touches the reserved missing-data level", {
  g <- factor(c(rep("a", 100), rep("b", 100), rep("c", 3), rep("d", 2),
                rep(RDS2:::.rds_excluded, 4)),
              levels = c("a", "b", "c", "d", RDS2:::.rds_excluded))
  p <- RDS2:::.pool_rare_groups(g, limit = 10, min_groups = 5)
  expect_false(RDS2:::.rds_excluded %in% p$pooled)
  expect_true(RDS2:::.rds_excluded %in% levels(p$group))
  expect_equal(sum(p$group == RDS2:::.rds_excluded), 4)
})

test_that(".pool_rare_groups honours enabled = FALSE", {
  g <- factor(rep(c("a", "b", "c", "d", "e"), c(100, 100, 5, 4, 3)))
  p <- RDS2:::.pool_rare_groups(g, limit = 10, min_groups = 5, enabled = FALSE)
  expect_length(p$pooled, 0)
})

# ---- pooling is invisible in the output ------------------------------------

test_that("every original group is still reported", {
  x <- many()
  e <- est(g, data = x, population_size = 1000)
  expect_length(e$estimate, nlevels(x$g))
  expect_setequal(names(e$estimate), levels(x$g))
  expect_equal(sum(e$estimate), 1)
  expect_true(all(is.finite(e$estimate)))
})

test_that("the fit really did use fewer groups than are reported", {
  x <- many()
  e <- est(g, data = x, population_size = 1000)
  expect_lt(length(e$fit$y_hat), length(e$estimate))
  expect_gt(length(e$pooled_groups), 1)
})

test_that("the internal pooled level never surfaces", {
  x <- many()
  e <- est(g, data = x, population_size = 1000)
  expect_false(RDS2:::.rds_pooled %in% names(e$estimate))
})

test_that("pooling is announced, not silent", {
  x <- many()
  expect_message(suppressWarnings(rds_estimate(g, data = x, time = seq_len(nrow(x)),
                                               population_size = 1000)),
                 "Combining")
})

# ---- regression: no change when pooling does not fire ----------------------

test_that("a two-group outcome is bit-identical with pooling on or off", {
  a <- rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000)
  b <- rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000,
                    transition_combine_rare_groups = FALSE)
  expect_identical(a$estimate, b$estimate)
  expect_identical(a$weights, b$weights)
})

test_that("a continuous outcome is unaffected by pooling", {
  a <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  b <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000,
                    transition_combine_rare_groups = FALSE)
  expect_identical(a$estimate, b$estimate)
})

test_that("balanced groups are untouched however many there are", {
  x <- many(k = 10, seed = 2)
  a <- est(g, data = x, population_size = 1000)
  b <- est(g, data = x, population_size = 1000,
           transition_combine_rare_groups = FALSE)
  expect_identical(a$estimate, b$estimate)
})

# ---- the guard that protects substantive levels ----------------------------

test_that("a three-level clinical outcome is never pooled", {
  # negative / positive / indeterminate in a low-prevalence sample: both rare
  # levels sit under the limit, but they are the question being asked.
  g <- rep("negative", n); g[1:8] <- "positive"; g[9:13] <- "indeterminate"
  x <- d; x$hiv <- factor(g)
  e <- est(hiv, data = x, population_size = 1000)
  expect_length(e$pooled_groups, 0)
  expect_setequal(names(e$estimate),
                  c("negative", "positive", "indeterminate"))
})

# ---- parameters change behaviour as documented -----------------------------

test_that("transition_pooling_min_groups gates on the group count", {
  x <- d
  x$g5 <- factor(rep(c("a", "b", "c", "d", "e"),
                     c(n - 25, 10, 6, 5, 4)))
  expect_length(est(g5, data = x, population_size = 1000,
                    transition_pooling_min_groups = 5)$pooled_groups, 3)
  expect_length(est(g5, data = x, population_size = 1000,
                    transition_pooling_min_groups = 6)$pooled_groups, 0)
})

test_that("transition_rare_group_count_limit sets which groups are rare", {
  x <- d
  x$g5 <- factor(rep(c("a", "b", "c", "d", "e"), c(n - 40, 20, 12, 5, 3)))
  expect_setequal(est(g5, data = x, population_size = 1000,
                      transition_rare_group_count_limit = 10)$pooled_groups,
                  c("d", "e"))
  expect_setequal(est(g5, data = x, population_size = 1000,
                      transition_rare_group_count_limit = 15)$pooled_groups,
                  c("c", "d", "e"))
  expect_length(est(g5, data = x, population_size = 1000,
                    transition_rare_group_count_limit = 2)$pooled_groups, 0)
})

test_that("transition_combine_rare_groups = FALSE disables it entirely", {
  x <- many()
  e <- est(g, data = x, population_size = 1000,
           transition_combine_rare_groups = FALSE)
  expect_length(e$pooled_groups, 0)
  expect_equal(length(e$fit$y_hat), nlevels(x$g))
})

# ---- pooling interacts correctly with missing data -------------------------

test_that("missing outcomes are excluded, not pooled", {
  set.seed(3)
  x <- many(seed = 3)
  x$g[sample(n, 60)] <- NA
  e <- est(g, data = x, population_size = 1000)
  expect_false(RDS2:::.rds_excluded %in% e$pooled_groups)
  expect_equal(e$n_excluded, 60)
  expect_equal(sum(e$estimate), 1)
  expect_true(all(e$weights[e$excluded] == 0))
})

# ---- bootstrapping a pooled fit --------------------------------------------

test_that("a pooled fit bootstraps when the data comes from the fit", {
  x <- many()
  e <- est(g, data = x, population_size = 1000)
  reps <- hcg_replicates(e$fit, n_samples = 5, fun = function(b) mean(b$degree))
  expect_length(reps, 5)
  expect_true(all(is.finite(unlist(reps))))
})

test_that("the bootstrap cannot be given a mismatched outcome at all", {
  # The whole class of mismatch is gone: hcg_replicates() is fit-only, so there
  # is no argument through which a caller could supply the un-pooled outcome.
  expect_false("outcome" %in% names(formals(hcg_replicates)))
  expect_equal(names(formals(hcg_replicates))[1], "fit")
})

test_that("the fit supplies population_size and the data for any fit", {
  e <- rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000)
  reps <- hcg_replicates(e$fit, n_samples = 3, fun = function(b) mean(b$degree))
  expect_length(reps, 3)
})

test_that("a binned continuous fit also bootstraps from the fit", {
  e <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  reps <- hcg_replicates(e$fit, n_samples = 3, fun = function(b) mean(b$degree))
  expect_length(reps, 3)
})
