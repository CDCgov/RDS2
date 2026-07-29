# Adversarial inputs to the user-level code.
#
# Every case here was found by throwing degenerate data at rds_estimate() and
# checking what came back. Several returned a plausible-looking NA or a
# silently wrong answer before these fixes.

data(rdsmadrona, package = "RDS2")
d <- rdsmadrona
n <- nrow(d)

# ---- subsetting down to nothing -------------------------------------------

test_that("a subset leaving no observations is an error, not NA", {
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000,
                            subset = rep(FALSE, n)), "no subjects remain")
})

test_that("an all-NA subset is an error, not NA", {
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000,
                            subset = rep(NA, n)), "no subjects remain")
})

test_that("an all-missing outcome is an error, not an empty estimate", {
  expect_error(rds_estimate(rep(NA, n), id = id, recruiter_id = recruiter_id,
                            degree = degree, data = d, time = seq_len(nrow(d)), population_size = 1000),
               "no subjects remain")
})

test_that("one or two surviving observations is an error, not a cryptic one", {
  # previously: "need at least two non-NA values to interpolate", from approx()
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000,
                            subset = seq_len(n) == 1), "only 1 subject")
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000,
                            subset = seq_len(n) <= 2), "only 2 subject")
})

test_that("wtd_quantile survives a single observation", {
  expect_equal(unname(wtd_quantile(5, 1)), rep(5, 5))
})

# ---- missing values in the key variables ----------------------------------

test_that("a missing recruiter_id is an error, not a silent seed", {
  # `NA %in% ids` is FALSE, so before this check the subject was silently
  # reclassified as a seed and its recruitment edge vanished.
  x <- d; x$recruiter_id[3] <- NA
  expect_error(rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000),
               "recruiter_id is missing")
  expect_error(rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000),
               "not treated as a seed")
})

test_that("a missing id is an error", {
  x <- d; x$id[3] <- NA
  expect_error(rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000),
               "id is missing")
})

test_that("an all-missing degree is an error naming the real problem", {
  x <- d; x$degree <- as.numeric(NA)
  expect_error(rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000),
               "missing for every subject")
})

test_that("some missing degrees are imputed, not fatal", {
  x <- d; x$degree[1:5] <- NA
  expect_warning(e <- rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000),
                 "missing degree")
  expect_true(is.finite(e$estimate))
})

# ---- wrong types -----------------------------------------------------------

test_that("a genuinely categorical character outcome is accepted", {
  set.seed(5)
  x <- d; x$grp <- sample(c("low", "high"), n, TRUE)
  expect_s3_class(rds_estimate(grp, id = id, recruiter_id = recruiter_id,
                               degree = degree, data = x, time = seq_len(nrow(x)),
                               population_size = 1000), "rds_estimate")
})

test_that("a factor with numeric-looking levels is respected, not challenged", {
  set.seed(6)
  x <- d; x$f <- factor(sample(1:5, n, TRUE))
  expect_s3_class(rds_estimate(f, data = x, time = seq_len(nrow(x)), population_size = 1000),
                  "rds_estimate")
})

test_that("a character degree errors on type, not on 'non-finite'", {
  x <- d; x$degree <- as.character(x$degree)
  expect_error(rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000),
               "must be numeric")
})

test_that("a logical outcome works", {
  expect_s3_class(rds_estimate(disease == 1, id = id,
                               recruiter_id = recruiter_id, degree = degree,
                               data = d, time = seq_len(nrow(d)), population_size = 1000),
                  "rds_estimate")
})

test_that("factor id and recruiter_id columns work", {
  x <- d; x$id <- factor(x$id); x$recruiter_id <- factor(x$recruiter_id)
  expect_equal(rds_estimate(disease, data = x, time = seq_len(nrow(x)), population_size = 1000)$estimate,
               rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000)$estimate)
})

# ---- degenerate population size -------------------------------------------

test_that("a non-positive or non-scalar population_size is rejected", {
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = -5),
               "positive number")
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 0),
               "positive number")
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = c(100, 200)),
               "positive number")
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = NA),
               "positive number")
})

test_that("a census or smaller population is refused", {
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = n),
               "not larger than the sample")
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 100),
               "not larger than the sample")
})

# ---- many and sparse groups ------------------------------------------------

test_that("many balanced groups still estimate", {
  set.seed(7)
  for (k in c(5, 10, 20)) {
    x <- d; x$g <- factor(sample(seq_len(k), n, TRUE))
    e <- suppressWarnings(rds_estimate(g, data = x, time = seq_len(nrow(x)), population_size = 1000))
    expect_equal(length(e$estimate), k)
    expect_equal(sum(e$estimate), 1)
  }
})

test_that("three main groups plus ten near-empty ones still estimate", {
  set.seed(8)
  g <- sample(c("A", "B", "C"), n, TRUE, prob = c(.4, .35, .25))
  g[sample(n, 10)] <- paste0("rare", 1:10)        # one observation each
  x <- d; x$g <- factor(g)
  e <- suppressWarnings(rds_estimate(g, data = x, time = seq_len(nrow(x)), population_size = 1000))
  expect_equal(sum(e$estimate), 1)
  expect_true(all(is.finite(e$estimate)))
})

test_that("ordinary use emits no warnings", {
  set.seed(10)
  x <- d; x$g <- factor(sample(1:5, n, TRUE))
  expect_silent(rds_estimate(g, data = x, time = seq_len(nrow(x)), population_size = 1000))
})

# ---- the internal sentinel must never surface ------------------------------

test_that("the reserved missing-data level never appears in a warning", {
  set.seed(12)
  x <- d; x$disease[sample(n, 200)] <- NA
  w <- character()
  withCallingHandlers(
    rds_estimate(factor(disease), data = x, time = seq_len(nrow(x)), population_size = 1000),
    warning = function(cond) {
      w <<- c(w, conditionMessage(cond)); invokeRestart("muffleWarning")
    })
  expect_false(any(grepl(RDS2:::.rds_excluded, w, fixed = TRUE)))
})

test_that("the reserved level never appears in output names", {
  set.seed(13)
  x <- d; x$disease[sample(n, 100)] <- NA
  e <- suppressWarnings(rds_estimate(factor(disease), data = x, time = seq_len(nrow(x)),
                                     population_size = 1000))
  expect_false(RDS2:::.rds_excluded %in% names(e$estimate))
})

# ---- non-convergence must be loud ------------------------------------------

# A configuration whose alternation does not converge: 40 thin groups with
# pooling disabled. Measured at 100 / 500 / 2000 iterations the change does not
# shrink, so this is genuine non-convergence, not a budget shortfall.
.nonconverging <- function() {
  set.seed(41)
  for (i in 1:60) {
    dd <- d[sort(sample(n, 300)), ]
    dd$g <- factor(sample(1:40, 300, replace = TRUE))
    e <- suppressMessages(suppressWarnings(
      rds_estimate(g, data = dd, time = seq_len(nrow(dd)), population_size = 1000,
                   transition_combine_rare_groups = FALSE)))
    if (isFALSE(e$fit$converged)) return(dd)
  }
  NULL
}

test_that("a failed fit reports converged = FALSE, never TRUE", {
  dd <- .nonconverging()
  skip_if(is.null(dd), "no non-converging configuration found")
  e <- suppressMessages(suppressWarnings(
    rds_estimate(g, data = dd, time = seq_len(nrow(dd)), population_size = 1000,
                 transition_combine_rare_groups = FALSE)))
  expect_false(e$fit$converged)
  expect_gte(e$fit$iterations, 100)
  expect_gt(e$fit$final_y_hat_change, 1e-4)   # well past tol
})

test_that("non-convergence warns", {
  dd <- .nonconverging()
  skip_if(is.null(dd), "no non-converging configuration found")
  expect_warning(
    suppressMessages(rds_estimate(g, data = dd, time = seq_len(nrow(dd)), population_size = 1000,
                                  transition_combine_rare_groups = FALSE)),
    "did not converge")
})

test_that("the warning says raising max_iterations is not the fix", {
  dd <- .nonconverging()
  skip_if(is.null(dd), "no non-converging configuration found")
  w <- character()
  withCallingHandlers(
    suppressMessages(rds_estimate(g, data = dd, time = seq_len(nrow(dd)), population_size = 1000,
                                  transition_combine_rare_groups = FALSE)),
    warning = function(cond) { w <<- c(w, conditionMessage(cond))
                               invokeRestart("muffleWarning") })
  msg <- grep("did not converge", w, value = TRUE)[1]
  expect_match(msg, "max_iterations does not")
  expect_match(msg, "transition_combine_rare_groups")
})

test_that("print surfaces non-convergence on the user-level object", {
  dd <- .nonconverging()
  skip_if(is.null(dd), "no non-converging configuration found")
  e <- suppressMessages(suppressWarnings(
    rds_estimate(g, data = dd, time = seq_len(nrow(dd)), population_size = 1000,
                 transition_combine_rare_groups = FALSE)))
  expect_output(print(e), "DID NOT CONVERGE")
})

test_that("a converged fit neither warns nor mentions convergence", {
  expect_silent(rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000))
  e <- rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000)
  out <- capture.output(print(e))
  expect_false(any(grepl("CONVERGE", out)))
})

test_that("pooling resolves the non-converging case", {
  dd <- .nonconverging()
  skip_if(is.null(dd), "no non-converging configuration found")
  e <- suppressMessages(suppressWarnings(
    rds_estimate(g, data = dd, time = seq_len(nrow(dd)), population_size = 1000)))   # pooling on
  expect_true(e$fit$converged)
  expect_lt(e$fit$iterations, 20)
})
