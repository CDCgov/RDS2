# rds_estimate() and the exported helpers of the preparation layer.

data(rdsmadrona, package = "RDS2")
data(rdstime, package = "RDS2")

# ---- exported tree helpers ------------------------------------------------

test_that("rds_wave agrees with the shipped wave column", {
  expect_equal(rds_wave(id, recruiter_id, data = rdsmadrona),
               as.integer(rdsmadrona$wave))
})

test_that("rds_n_recruits totals to the number of non-seeds", {
  n <- rds_n_recruits(id, recruiter_id, data = rdsmadrona)
  is_seed <- !(rdsmadrona$recruiter_id %in% rdsmadrona$id)
  expect_equal(sum(n), sum(!is_seed))
})

test_that("rds_seed_id agrees with the shipped seed column", {
  expect_equal(rds_seed_id(id, recruiter_id, data = rdsmadrona),
               as.character(rdsmadrona$seed))
})

test_that("rds_validate_tree passes on both shipped datasets", {
  expect_true(rds_validate_tree(id, recruiter_id, data = rdsmadrona))
  expect_true(rds_validate_tree(SER, recruiter.id, data = rdstime))
})

test_that("tree helpers accept raw vectors as well as data=", {
  expect_identical(rds_wave(rdsmadrona$id, rdsmadrona$recruiter_id),
                   rds_wave(id, recruiter_id, data = rdsmadrona))
})

# ---- condition_degree -----------------------------------------------------

test_that("condition_degree floors at recruits plus one for non-seeds", {
  d <- data.frame(id = as.character(1:4),
                  recruiter_id = c("s", "1", "1", "1"),
                  degree = c(1, 1, 5, 5))
  out <- condition_degree(degree, id, recruiter_id, data = d)
  # subject 1 is a seed with 3 recruits -> floor 3; subject 2 is a recruit
  # with 0 recruits -> floor 1
  expect_equal(as.numeric(out), c(3, 1, 5, 5))
  expect_equal(attr(out, "n_raised"), 1L)
})

test_that("condition_degree leaves already-consistent degrees alone", {
  out <- condition_degree(degree, id, recruiter_id, data = rdsmadrona)
  expect_equal(attr(out, "n_raised"), 0L)
  expect_equal(as.numeric(out), rdsmadrona$degree)
})

# ---- weighted statistics --------------------------------------------------

test_that("wtd_mean reduces to mean under equal weights", {
  x <- c(1, 2, 3, 4)
  expect_equal(wtd_mean(x), mean(x))
  expect_equal(wtd_mean(x, rep(2, 4)), mean(x))
})

test_that("wtd_mean is the Hajek ratio", {
  expect_equal(wtd_mean(c(1, 2), c(1, 3)), (1 * 1 + 2 * 3) / 4)
})

test_that("wtd_mean on a factor gives weighted proportions", {
  p <- wtd_mean(factor(c("a", "b", "b")), c(1, 1, 2))
  expect_equal(unname(p[["a"]]), 0.25)
  expect_equal(sum(p), 1)
})

test_that("wtd_var reduces to var under equal weights", {
  x <- c(1, 2, 3, 4, 10)
  expect_equal(wtd_var(x), var(x))
  expect_equal(wtd_sd(x), sd(x))
})

test_that("wtd_var is scale-invariant in the weights", {
  x <- c(1, 5, 2, 8); w <- c(1, 2, 3, 4)
  expect_equal(wtd_var(x, w), wtd_var(x, w * 100))
})

test_that("wtd_quantile brackets the data and is monotone", {
  x <- 1:100
  q <- wtd_quantile(x)
  expect_equal(unname(q[["0%"]]), 1)
  expect_equal(unname(q[["100%"]]), 100)
  expect_false(is.unsorted(q))
  expect_equal(wtd_median(x), wtd_quantile(x, probs = 0.5)[[1]])
})

test_that("wtd_quantile responds to weights", {
  x <- c(1, 2, 3)
  expect_lt(wtd_median(x, c(10, 1, 1)), wtd_median(x, c(1, 1, 10)))
})

test_that("weighted statistics drop missing pairs", {
  expect_equal(wtd_mean(c(1, 2, NA), c(1, 1, 1)), 1.5)
  expect_equal(wtd_mean(c(1, 2, 3), c(1, 1, NA)), 1.5)
})

test_that("weighted statistics reject a length mismatch", {
  expect_error(wtd_mean(1:3, 1:2), "different lengths")
})

# ---- rds_estimate: categorical --------------------------------------------

test_that("rds_estimate returns prevalences summing to one", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_s3_class(e, "rds_estimate")
  expect_equal(e$outcome_type, "categorical")
  expect_equal(sum(e$estimate), 1)
  expect_equal(names(e$estimate), c("0", "1"))
})

test_that("a numeric outcome is continuous regardless of distinct values", {
  e <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_equal(e$outcome_type, "continuous")
  # for a 0/1 numeric the weighted mean IS the prevalence of 1
  expect_equal(unname(e$estimate), unname(e$fit$y_hat[[2]]))
})

test_that("factor() forces categorical treatment of a numeric", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_equal(e$outcome_type, "categorical")
  expect_equal(sum(e$estimate), 1)
})

test_that("subsetting does not change the estimand (the Likert trap)", {
  # A numeric reduced by `subset` to two distinct values must still report a
  # mean, not silently switch to a proportion.
  set.seed(11)
  d <- rdsmadrona
  d$likert <- sample(1:7, nrow(d), replace = TRUE)
  full <- rds_estimate(likert, data = d, time = seq_len(nrow(d)), population_size = 1000)
  narrowed <- rds_estimate(likert, data = d, time = seq_len(nrow(d)), population_size = 1000,
                           subset = d$likert %in% c(5, 7))
  expect_equal(full$outcome_type, "continuous")
  expect_equal(narrowed$outcome_type, "continuous")
  expect_length(narrowed$estimate, 1)
  # and it is a mean of 5s and 7s, not a proportion in [0, 1]
  expect_gt(narrowed$estimate, 5)
  expect_lt(narrowed$estimate, 7)
})

test_that("weights are returned in the input row order and sum to N", {
  e <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_length(e$weights, nrow(rdsmadrona))
  expect_equal(sum(e$weights), 1000)
})

# ---- rds_estimate: order invariance ---------------------------------------

# `rtime` is a per-SUBJECT recruitment time carried as a column, so it
# permutes with its owner. seq_len(nrow(.)) would not: it is a property of the
# row position, so the permuted copy would get a genuinely different time
# assignment and the two calls would be estimating different orderings. That
# is a real distinction, not a technicality -- it is the whole reason the
# ordering key is (time, wave, id) rather than the row index.
md_t <- rdsmadrona
md_t$rtime <- seq_len(nrow(md_t))

test_that("the estimate is bit-identical under row permutation", {
  set.seed(42)
  perm <- md_t[sample(nrow(md_t)), ]
  a <- rds_estimate(disease, data = md_t, time = rtime, population_size = 1000)
  b <- rds_estimate(disease, data = perm, time = rtime, population_size = 1000)
  expect_identical(a$estimate, b$estimate)
})

test_that("per-subject weights are bit-identical under row permutation", {
  set.seed(43)
  perm <- md_t[sample(nrow(md_t)), ]
  a <- rds_estimate(disease, data = md_t, time = rtime, population_size = 1000)
  b <- rds_estimate(disease, data = perm, time = rtime, population_size = 1000)
  expect_identical(a$weights[order(md_t$id)], b$weights[order(perm$id)])
})

test_that("order invariance holds with real timestamps and heavy ties", {
  set.seed(44)
  perm <- rdstime[sample(nrow(rdstime)), ]
  a <- rds_estimate(var1, id = SER, recruiter_id = recruiter.id,
                    degree = NETWORK, time = DATEINTERVIEW, data = rdstime,
                    population_size = 3000)
  b <- rds_estimate(var1, id = SER, recruiter_id = recruiter.id,
                    degree = NETWORK, time = DATEINTERVIEW, data = perm,
                    population_size = 3000)
  expect_identical(a$estimate, b$estimate)
})

# ---- rds_estimate: continuous ---------------------------------------------

test_that("a continuous outcome gives a weighted mean with spread", {
  e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_equal(e$outcome_type, "continuous")
  expect_length(e$estimate, 1)
  expect_true(is.finite(e$sd[["sd"]]))
  expect_length(e$quantiles, 5)
})

test_that("the continuous estimate is the Hajek mean of the RAW values", {
  e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  y <- rdsmadrona$todiseased
  expect_equal(e$estimate, sum(e$weights * y) / sum(e$weights))
})

test_that("Hajek mean equals the post-stratified estimator (no coarsening)", {
  # The identity that makes binning harmless for the point estimate: because
  # each bin's weight mass is N * y_hat, sum(w y)/sum(w) == sum_k y_hat_k mu_k.
  for (K in c(2, 3, 5)) {
    e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000,
                      breaks = K)
    f <- e$fit
    y <- rdsmadrona$todiseased[e$order]
    g <- f$data$outcome
    w <- f$weights
    mu_k <- tapply(w * y, g, sum) / tapply(w, g, sum)
    expect_equal(e$estimate, sum(f$y_hat * mu_k), tolerance = 1e-10)
  }
})

test_that("bin count changes the estimate only through the weights", {
  e2 <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000,
                     breaks = 2)
  e5 <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000,
                     breaks = 5)
  expect_false(isTRUE(all.equal(e2$estimate, e5$estimate)))
  # but both remain exact Hajek means of the raw values
  y <- rdsmadrona$todiseased
  expect_equal(e5$estimate, sum(e5$weights * y) / sum(e5$weights))
})

# ---- rds_estimate: missing data and subset ---------------------------------

test_that("missing outcomes are excluded but keep the tree intact", {
  set.seed(7)
  d <- rdsmadrona; d$disease[sample(nrow(d), 50)] <- NA
  e <- suppressWarnings(rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)),
                                     population_size = 1000))
  expect_equal(e$n, nrow(d))            # nothing dropped
  expect_equal(e$n_excluded, 50)
  expect_false(RDS2:::.rds_excluded %in% names(e$estimate))
  expect_equal(sum(e$estimate), 1)      # renormalised
  expect_true(all(e$weights[e$excluded] == 0))
})

test_that("the excluded machinery is an exact no-op with complete data", {
  a <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  b <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000,
                    subset = rep(TRUE, nrow(rdsmadrona)))
  expect_identical(a$estimate, b$estimate)
})

test_that("subset excludes exactly the complement", {
  keep <- rdsmadrona$degree > 5
  e <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000,
                    subset = keep)
  expect_equal(e$n_excluded, sum(!keep))
  expect_true(all(e$weights[!keep] == 0))
})

test_that("missing degree is imputed with a warning", {
  d <- rdsmadrona; d$degree[c(3, 17, 200)] <- NA
  expect_warning(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000),
                 "missing degree")
})

test_that("missing recruitment time is imputed with a warning", {
  d <- rdstime; d$DATEINTERVIEW[c(5, 50)] <- NA
  expect_warning(
    rds_estimate(var1, id = SER, recruiter_id = recruiter.id, degree = NETWORK,
                 time = DATEINTERVIEW, data = d, population_size = 3000),
    "recruitment time")
})

# ---- rds_estimate: errors --------------------------------------------------

test_that("structural problems are hard errors, not warnings", {
  d <- rdsmadrona; d$degree[1] <- 0
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000), "degree 0")

  d <- rdsmadrona; d$id[2] <- d$id[1]
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000), "not unique")

  d <- rdsmadrona; d$recruiter_id[5] <- d$id[5]
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000),
               "recruited themselves")

  d <- rdsmadrona; d$id[3] <- NA
  expect_error(rds_estimate(disease, data = d, time = seq_len(nrow(d)), population_size = 1000), "missing")
})

# ---- methods ---------------------------------------------------------------

test_that("methods on rds_estimate behave", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_identical(coef(e), e$estimate)
  expect_identical(weights(e), e$weights)
  expect_output(print(e), "RDS estimate")
  expect_output(print(e), "Prevalence")
})

test_that("printing a continuous estimate reports the mean and quantiles", {
  e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_output(print(e), "Weighted mean")
  expect_output(print(e), "Weighted quantiles")
})

test_that("population_size = NULL uses the small-fraction path", {
  e <- rds_estimate(factor(disease), data = rdsmadrona)
  expect_equal(e$fit$estimation_mode, "small_fraction")
  expect_equal(sum(e$estimate), 1)
})

test_that("weights() on a weightless estimate errors actionably", {
  e <- rds_estimate(hiv, data = rdscascade1000, population_size = 1000,
                    weights = FALSE)
  expect_error(weights(e), "weights = TRUE")
  # And the weighted estimate's accessor still returns the real thing.
  e2 <- rds_estimate(hiv, data = rdscascade1000, population_size = 1000)
  expect_identical(weights(e2), e2$weights)
})

test_that("fitting options that the running branch has no use for are refused", {
  # `...` promises an option is honoured or refused. These used to be neither:
  # accepted by name, then dropped because the call took the reduced branch,
  # giving a result identical to not passing them at all.
  d <- rdscascade1000
  expect_error(
    suppressWarnings(rds_estimate(hiv, data = d, method = "ss",
                                  tol = 1e-12, damping = 0.01)),
    "`tol`, `damping` do not apply here")
  expect_error(
    suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000,
                                  small_fraction = TRUE, nodes = 64)),
    "you passed small_fraction = TRUE")
  expect_error(
    suppressWarnings(rds_estimate(hiv, data = d, nodes = 64)),
    "no `population_size` was given")
  # Previously a bare R "unused argument (nodes = 64)" from the estimator.
  expect_error(
    suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000,
                                  small_fraction = TRUE, nodes = 64)),
    "^rds_estimate\\(\\)")
})

test_that("a supplied ss fit still refuses fixed-point options, via .estimate_ss", {
  # The branch check defers here rather than intercepting: this message names
  # where to set the option instead, which the generic one cannot.
  d <- rdscascade1000
  f <- ss_fixed_point(d$degree, population_size = 1000,
                      seeds = !(d$recruiter_id %in% d$id))
  expect_error(
    suppressWarnings(rds_estimate(hiv, data = d, method = "ss",
                                  population_size = 1000, fit = f,
                                  tol = 1e-9)),
    "but a `fit` was supplied and is used as given")
  expect_s3_class(
    suppressWarnings(rds_estimate(hiv, data = d, method = "ss",
                                  population_size = 1000, fit = f)),
    "rds_estimate")
})

test_that("an auto-selected small fraction warns and drops the option", {
  # The caller wrote nothing contradictory -- the package chose the regime --
  # so this warns rather than errors, and must still complete. Dropping the
  # name matters: left in, it reaches an estimator with no such formal.
  d <- rdscascade1000
  expect_warning(
    e <- suppressMessages(rds_estimate(hiv, data = d, population_size = 1e6,
                                       nodes = 64)),
    "selected automatically")
  expect_s3_class(e, "rds_estimate")
  expect_identical(e$fit$estimation_mode, "small_fraction")
})

test_that("options that do apply are still honoured", {
  d <- rdscascade1000
  expect_s3_class(suppressWarnings(rds_estimate(hiv, data = d,
                                                population_size = 1000,
                                                nodes = 64)), "rds_estimate")
  expect_s3_class(suppressWarnings(rds_estimate(hiv, data = d, method = "ss",
                                                population_size = 1000,
                                                tol = 1e-9)), "rds_estimate")
  # `breaks` is a preparation option, not a branch option, so it survives.
  expect_s3_class(suppressWarnings(rds_estimate(hiv, data = d,
                                                population_size = 1000,
                                                small_fraction = TRUE,
                                                breaks = 3)), "rds_estimate")
})

test_that("the small-fraction fit reports its transition fit's convergence", {
  # `converged` was hardcoded TRUE and `iterations` 0 on the unseeded path,
  # discarding the only thing in that estimator that can fail to converge.
  d <- rdscascade1000
  f <- suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000,
                                     small_fraction = TRUE))$fit
  tf <- RDS2:::hcg_transition(f$transition_counts)
  expect_identical(f$iterations, tf$iterations)
  expect_identical(f$converged, tf$converged)
  expect_gt(f$iterations, 0L)
})
