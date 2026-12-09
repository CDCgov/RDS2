# The user-level bootstrap: hcg_bootstrap() and its methods.
#
# The property that matters most here is not any single number but that the
# bootstrap recomputes THE SAME estimator the point estimate used. A bootstrap
# of a different quantity produces a plausible interval around the wrong
# centre and looks entirely healthy, so several tests below check the centring
# rather than only the spread.

data(rdsmadrona, package = "RDS2")

bs_est <- function(...) rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                                     population_size = 1000, ...)

# One shared bootstrap; the individual tests are cheap, the fitting is not.
set.seed(11)
bs_e <- hcg_bootstrap(bs_est(), n_samples = 30)

# ---- shape -----------------------------------------------------------------

test_that("hcg_bootstrap returns the estimate with the interval attached", {
  expect_s3_class(bs_e, "rds_estimate")
  expect_equal(bs_e$n_samples, 30L)
  expect_length(bs_e$se, length(bs_e$estimate))
  expect_equal(dim(bs_e$ci), c(length(bs_e$estimate), 2L))
  expect_equal(dim(bs_e$replicates), c(30L, length(bs_e$estimate)))
  expect_equal(colnames(bs_e$replicates), names(bs_e$estimate))
})

test_that("the point estimate is untouched by bootstrapping", {
  expect_identical(bs_e$estimate, bs_est()$estimate)
})

test_that("the interval is exactly estimate +/- 1.96 se", {
  expect_equal(unname(bs_e$ci[, 1]), unname(bs_e$estimate - 1.96 * bs_e$se))
  expect_equal(unname(bs_e$ci[, 2]), unname(bs_e$estimate + 1.96 * bs_e$se))
})

test_that("se is the standard deviation of the replicates", {
  expect_equal(unname(bs_e$se),
               unname(apply(bs_e$replicates, 2, sd)))
})

test_that("replicates are proportions summing to one in each row", {
  expect_equal(unname(rowSums(bs_e$replicates)), rep(1, 30), tolerance = 1e-8)
  expect_true(all(bs_e$replicates >= 0))
})

test_that("$replicates is returned but not printed", {
  out <- paste(capture.output(print(bs_e)), collapse = "\n")
  expect_false(grepl("replicates\\[", out))
  # 30 rows of raw draws would be unmistakable in the output
  expect_lt(length(capture.output(print(bs_e))), 20)
  expect_true(grepl("30 bootstrap replicates", out))
  expect_false(is.null(bs_e$replicates))
})

# ---- centring: the property a wrong `fun` would break ----------------------

test_that("the bootstrap distribution is centred near the point estimate", {
  # Not AT it -- replicates are drawn from the fitted population, so they
  # centre on E[estimator | fitted population], which the docs describe. But a
  # `fun` computing the wrong quantity lands far outside, which is the failure
  # this catches: the unweighted sample proportion of disease is 0.244 against
  # a weighted 0.192, some 4 se away.
  gap <- abs(mean(bs_e$replicates[, "1"]) - bs_e$estimate[["1"]])
  expect_lt(gap, 3 * bs_e$se[["1"]])
})

test_that("a replicate estimate is a weighted, not an unweighted, quantity", {
  unweighted <- mean(rdsmadrona$disease == 1)
  expect_gt(abs(mean(bs_e$replicates[, "1"]) - unweighted),
            2 * bs_e$se[["1"]])
})

# ---- design effect ---------------------------------------------------------

test_that("deff is finite, positive, and carries the finite-population correction", {
  expect_true(all(is.finite(bs_e$deff)))
  expect_true(all(bs_e$deff > 0))
  # n/N = 0.5 here, so an uncorrected reference would report ~half the deff.
  n <- bs_e$n - bs_e$n_excluded
  p <- bs_e$estimate[["1"]]
  srs_uncorrected <- p * (1 - p) / n
  # The exact SRSWOR factor (N - n)/(N - 1), which is what
  # studies/bootstrap tabulates deff against -- not the (1 - n/N)
  # approximation, so the two are directly comparable.
  expect_equal(unname(bs_e$deff[["1"]]),
               bs_e$se[["1"]]^2 / (srs_uncorrected * (1000 - n) / (1000 - 1)))
})

test_that("at f = 0.5 the bootstrap se matches the SRSWOR se, not the SRSWR one", {
  # The worked example pinned. rdsmadrona is a 500-of-1000 sample, so the
  # finite-population correction is exactly 0.5 and dominates any design
  # effect: the bootstrap se lands within a percent of the SRSWOR se, and the
  # uncorrected comparison would report ~0.49 -- an RDS sample apparently
  # twice as precise as an SRS. This asserts the reference, not the
  # bootstrap, whose calibration is established in studies/bootstrap.
  n <- bs_e$n - bs_e$n_excluded
  p <- bs_e$estimate[["1"]]
  srswor_se <- sqrt(p * (1 - p) / n * (1000 - n) / (1000 - 1))
  expect_equal(unname(bs_e$se[["1"]]), srswor_se, tolerance = 0.10)
  expect_lt(bs_e$se[["1"]]^2 / (p * (1 - p) / n), 0.6)   # the uncorrected view
})

test_that("deff rises as the sampling fraction falls", {
  set.seed(12); small <- hcg_bootstrap(
    rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1e6),
    n_samples = 30)
  expect_gt(small$deff[["1"]], bs_e$deff[["1"]])
})

# ---- confint / summary -----------------------------------------------------

test_that("confint at the default level reproduces $ci", {
  ci <- confint(bs_e)
  expect_equal(unname(ci), unname(bs_e$ci), tolerance = 1e-3)
  expect_equal(rownames(ci), names(bs_e$estimate))
})

test_that("confint honours `level` and `parm`", {
  wide <- confint(bs_e, level = 0.99)
  narrow <- confint(bs_e, level = 0.80)
  expect_true(all(wide[, 1] < narrow[, 1]))
  expect_true(all(wide[, 2] > narrow[, 2]))
  expect_equal(nrow(confint(bs_e, parm = "1")), 1L)
})

test_that("confint refuses before a bootstrap has been run", {
  expect_error(confint(bs_est()), "no standard error yet")
  expect_error(confint(bs_est()), "hcg_bootstrap")
})

test_that("summary reports deff and effective n", {
  s <- summary(bs_e)
  expect_s3_class(s, "summary.rds_estimate")
  expect_equal(unname(s$n_eff), unname((bs_e$n - bs_e$n_excluded) / bs_e$deff))
  expect_true(grepl("deff", paste(capture.output(print(s)), collapse = " ")))
})

test_that("summary works on an estimate with no bootstrap", {
  s <- summary(bs_est())
  expect_null(s$se)
  # Prints the estimate and stops there: no se, no interval, and no nag
  # telling the user to go and bootstrap.
  out <- paste(capture.output(print(s)), collapse = " ")
  expect_true(grepl("Estimate", out))
  expect_false(grepl("confidence interval", out))
  expect_false(grepl("deff", out))
})

test_that("print on an un-bootstrapped estimate does not nag", {
  out <- paste(capture.output(print(bs_est())), collapse = " ")
  expect_true(grepl("Prevalence", out))
  expect_false(grepl("confidence interval", out))
  expect_false(grepl("hcg_bootstrap", out))
})

# ---- reproducibility (gap J) -----------------------------------------------

test_that("parallel and serial bootstraps agree bit-for-bit", {
  skip_on_os("windows")
  e <- bs_est()
  set.seed(77); a <- hcg_bootstrap(e, n_samples = 6)
  set.seed(77); b <- hcg_bootstrap(e, n_samples = 6, parallel = TRUE,
                                   ncores = 2L)
  expect_identical(a$replicates, b$replicates)
  expect_identical(a$se, b$se)
})

test_that("a different seed gives different replicates", {
  e <- bs_est()
  set.seed(77); a <- hcg_bootstrap(e, n_samples = 6)
  set.seed(78); b <- hcg_bootstrap(e, n_samples = 6)
  expect_false(identical(a$replicates, b$replicates))
})

# ---- the generating model --------------------------------------------------

test_that("there is no user-facing choice of generating model", {
  # Deliberate: generating under a variable other than the estimand does not
  # measure the estimand's variance more precisely, it measures a different
  # quantity. hcg_replicates() is the escape hatch for methods work.
  # getS3method(), not the bare name: the method is not exported, so the bare
  # name resolves only when the namespace happens to be attached.
  expect_false("generator" %in%
                 names(formals(getS3method("hcg_bootstrap", "rds_estimate"))))
  expect_false("generator" %in% names(formals(rds_replicate_weights)))
  expect_error(hcg_bootstrap(bs_est(), n_samples = 2, generator = bs_est()$fit),
               "unrecognized argument")
})

test_that("an HCG estimate bootstraps from its own fit, not a refit", {
  e <- bs_est()
  gen <- RDS2:::.bootstrap_generator(e)
  expect_identical(gen, e$fit)
})

test_that("hcg_params configures the fit the SS path constructs", {
  ss <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
                       seeds = !(rdsmadrona$recruiter_id %in% rdsmadrona$id))
  e <- rds_estimate(method = "ss", todiseased, fit = ss, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  a <- RDS2:::.bootstrap_generator(e)
  b <- RDS2:::.bootstrap_generator(e, list(breaks = 4))
  # A continuous estimand is binned to fit; 4 bins is a different model from 2.
  expect_equal(length(a$y_hat), 2L)
  expect_equal(length(b$y_hat), 4L)
})

test_that("hcg_params is inert where the fit is inherited rather than built", {
  # An rds_estimate already carries the HCG it was computed from, and that
  # must be the fit replicates come from -- honouring hcg_params here would
  # generate from a different model than the point estimate used.
  e <- bs_est()
  expect_identical(RDS2:::.bootstrap_generator(e, list(breaks = 4)), e$fit)
})

test_that("hcg_params rejects unknown or unnamed entries", {
  ss <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
                       seeds = !(rdsmadrona$recruiter_id %in% rdsmadrona$id))
  e <- rds_estimate(method = "ss", todiseased, fit = ss, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_error(RDS2:::.bootstrap_generator(e, list(brekas = 4)),
               "unrecognized name")
  expect_error(RDS2:::.bootstrap_generator(e, list(4)), "named list")
})

# ---- input validation ------------------------------------------------------

test_that("hcg_bootstrap on a fit redirects to the right two functions", {
  f <- bs_est()$fit
  expect_error(hcg_bootstrap(f, n_samples = 2), "takes an ESTIMATE")
  expect_error(hcg_bootstrap(f, n_samples = 2), "hcg_replicates")
})

test_that("hcg_bootstrap on an unrelated object errors informatively", {
  expect_error(hcg_bootstrap(data.frame(x = 1), n_samples = 2),
               "no method")
})

test_that("n_samples below 2 is refused", {
  expect_error(hcg_bootstrap(bs_est(), n_samples = 1), "at least 2")
})

test_that("misspelled pass-through options are still caught", {
  expect_error(hcg_bootstrap(bs_est(), n_samples = 2, engin = "r"),
               "unrecognized argument")
})

# ---- continuous outcomes ---------------------------------------------------

test_that("a continuous outcome bootstraps to a scalar interval", {
  e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  set.seed(31); e <- hcg_bootstrap(e, n_samples = 20)
  expect_equal(dim(e$replicates), c(20L, 1L))
  expect_length(e$se, 1L)
  expect_equal(rownames(e$ci), "mean")
  expect_lt(abs(mean(e$replicates) - e$estimate), 4 * e$se)
  # replicates carry raw values, so the spread is of a mean, not of a bin share
  expect_gt(mean(e$replicates), 1)
})

# ---- missing data travels into the replicates ------------------------------

test_that("excluded subjects stay excluded when the estimator is recomputed", {
  d <- rdsmadrona
  set.seed(41)
  d$disease[sample.int(nrow(d), 50)] <- NA
  e <- rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000)
  expect_equal(e$n_excluded, 50L)
  set.seed(42); e <- hcg_bootstrap(e, n_samples = 10)
  # The reserved level must never reach the reported estimate, in the point
  # estimate or in any replicate.
  expect_false(RDS2:::.rds_excluded %in% colnames(e$replicates))
  expect_equal(unname(rowSums(e$replicates)), rep(1, 10), tolerance = 1e-8)
})

test_that("subset exclusions survive into the replicates too", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                    population_size = 1000, subset = rdsmadrona$degree > 2)
  expect_gt(e$n_excluded, 0)
  set.seed(43); e <- hcg_bootstrap(e, n_samples = 10)
  expect_false(RDS2:::.rds_excluded %in% colnames(e$replicates))
  expect_equal(unname(rowSums(e$replicates)), rep(1, 10), tolerance = 1e-8)
})

# ---- internals -------------------------------------------------------------

test_that(".replicate_estimator rebuilds the configured estimator", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  f <- RDS2:::.replicate_estimator(e)
  # Feed it the observed data back, shaped as a replicate: it must reproduce
  # the point estimate exactly.
  fd <- e$fit$data
  b <- data.frame(id = fd$id, recruiter_id = fd$recruiter_id,
                  degree = fd$degree, stringsAsFactors = FALSE)
  b$outcome <- fd$outcome_original
  # Agreement to quadrature error, not bit-exact: refits deliberately run
  # block B at nodes = 64 against the point fit's 128. Plumbing bugs (wrong
  # column, wrong branch, wrong recipe option) move this by >1e-3.
  expect_equal(f(b)$estimate, e$estimate, tolerance = 1e-6)
})

test_that("the estimate carries estimand and degrees in the user's row order", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  expect_equal(as.character(e$estimand), as.character(rdsmadrona$disease))
  expect_equal(e$degrees, rdsmadrona$degree)
  expect_equal(e$ids, as.character(rdsmadrona$id))
})

test_that("a permuted input carries the same estimand on the same subjects", {
  set.seed(5); perm <- sample.int(nrow(rdsmadrona))
  d2 <- rdsmadrona[perm, ]
  e2 <- rds_estimate(factor(disease), data = d2, time = seq_len(nrow(d2)), population_size = 1000)
  expect_equal(as.character(e2$estimand), as.character(d2$disease))
  expect_equal(e2$degrees, d2$degree)
})

test_that("exclusion is folded into the estimand's VALUE, not kept beside it", {
  d <- rdsmadrona
  set.seed(6); miss <- sample.int(nrow(d), 30); d$todiseased[miss] <- NA
  cont <- rds_estimate(todiseased, data = d, time = seq_len(nrow(d)), population_size = 1000)
  expect_true(all(is.na(cont$estimand[miss])))
  # subset exclusions too, though those have a non-NA raw value
  sub <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000,
                      subset = rdsmadrona$degree > 2)
  expect_true(all(is.na(sub$estimand[rdsmadrona$degree <= 2])))
  # categorical: a reserved level rather than NA, and the level names the
  # REASON -- subset-masked and missing are different downstream, so they are
  # different values.
  cat_e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                        population_size = 1000,
                        subset = rdsmadrona$degree > 2)
  expect_true(all(as.character(cat_e$estimand)[rdsmadrona$degree <= 2] ==
                  RDS2:::.rds_excluded_subset))

  d2 <- rdsmadrona
  d2$disease[c(3, 9)] <- NA
  both <- rds_estimate(factor(disease), data = d2, time = seq_len(nrow(d2)),
                       population_size = 1000, subset = d2$degree > 2)
  est <- as.character(both$estimand)
  # A subject who is both masked and missing reads as masked: subset
  # membership is a statement about the denominator, missingness is not.
  missing_only <- c(3, 9)[d2$degree[c(3, 9)] > 2]
  if (length(missing_only)) {
    expect_true(all(est[missing_only] == RDS2:::.rds_excluded))
  }
  expect_true(all(est[d2$degree <= 2] == RDS2:::.rds_excluded_subset))
})

test_that(".estimand_with_exclusion is what the fit records for replicates", {
  # The two must agree or replicate weights would attribute against a
  # different key from the one replicates carry.
  e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  recorded <- e$fit$data$outcome_original          # sorted order
  expect_equal(recorded, e$estimand[e$order])
})

test_that("the bootstrap generator labels exclusion the way the estimate does", {
  # rds_replicate_weights() matches a replicate unit to an original respondent
  # on (estimand value, degree). The generating fit supplies the value and the
  # estimate supplies the table, so a subject the two label DIFFERENTLY
  # matches no cell and no group margin, and its weight is dropped from the
  # column. Both reserved levels are ordinary values to that match, which is
  # why the two reasons have to agree and not merely both mean "out".
  #
  # The hcg generator is the estimate's own fit, so it agrees by
  # construction. The ss generator is built fresh -- that is the one that can
  # drift, and did.
  d <- rdsmadrona
  d$time <- seq_len(nrow(d))
  set.seed(5)
  d$todiseased[sample(nrow(d), 20)] <- NA

  for (m in c("hcg", "ss")) {
    e <- suppressWarnings(rds_estimate(todiseased, data = d, time = time,
                                       method = m, population_size = 1000))
    gen <- suppressWarnings(RDS2:::.bootstrap_generator(e, list()))
    lab <- as.character(gen$data$outcome_original)[match(e$ids, gen$data$id)]
    expect_equal(lab, as.character(e$estimand), info = m)

    # And the consequence, end to end: with no `subset` the retained weights
    # total the whole population, so a replicate column that lost units to a
    # failed match would come up short.
    set.seed(2)
    rw <- suppressWarnings(rds_replicate_weights(e, n_samples = 5))
    expect_equal(unname(colSums(rw[-1])), rep(1000, 5), tolerance = 1e-8,
                 info = m)
  }
})

test_that("the generator splits masked from missing, not just excluded", {
  # A subset and a missing outcome are different reserved levels, and an
  # estimate carrying both must hand the generator both.
  d <- rdscascade1000
  set.seed(11)
  d$diagnosed[sample(nrow(d), 15)] <- NA

  e <- suppressWarnings(rds_estimate(diagnosed, data = d, method = "ss",
                                     population_size = 1000,
                                     subset = degree > 3))
  expect_true(any(e$masked))
  expect_true(any(e$excluded & !e$masked))
  gen <- suppressWarnings(RDS2:::.bootstrap_generator(e, list()))
  lab <- as.character(gen$data$outcome_original)[match(e$ids, gen$data$id)]
  expect_equal(lab, as.character(e$estimand))
  expect_true(all(c(RDS2:::.rds_excluded, RDS2:::.rds_excluded_subset) %in% lab))
})

test_that(".attach_bootstrap fills unsampled groups with zero, not NA", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  reps <- list(list(est = c("0" = 0.8, "1" = 0.2), converged = TRUE),
               list(est = c("0" = 1.0), converged = TRUE))
  out <- RDS2:::.attach_bootstrap(e, reps, 2L)
  expect_equal(unname(out$replicates[2, ]), c(1, 0))
  expect_false(anyNA(out$replicates))
})

test_that(".attach_bootstrap rejects a group the estimate does not have", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  reps <- list(list(est = c("0" = 0.5, "9" = 0.5), converged = TRUE),
               list(est = c("0" = 1.0), converged = TRUE))
  expect_error(RDS2:::.attach_bootstrap(e, reps, 2L), "should be impossible")
})

test_that(".attach_bootstrap warns once when replicates did not converge", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  reps <- list(list(est = c("0" = 0.8, "1" = 0.2), converged = FALSE),
               list(est = c("0" = 0.8, "1" = 0.2), converged = TRUE))
  expect_warning(out <- RDS2:::.attach_bootstrap(e, reps, 2L),
                 "1 of 2 bootstrap replicates did not converge")
  expect_equal(out$n_unconverged, 1L)
})

# ---- column-name consistency -----------------------------------------------

test_that("fit$data, replicate frames and the argument names all agree", {
  # These used to disagree: fit$data carried `subject_id` while replicates
  # carried `id`, so any `fun` that refitted had to rename first -- silently,
  # since a missing column just falls through to whatever the caller's frame
  # happens to hold. One vocabulary now, and it is the user-facing one.
  fit <- bs_est()$fit
  rep1 <- hcg_replicates(fit, n_samples = 1, fun = identity)[[1]]
  want <- c("id", "recruiter_id", "degree", "outcome")
  expect_true(all(want %in% names(fit$data)))
  expect_true(all(want %in% names(rep1)))
  expect_false("subject_id" %in% names(fit$data))
  expect_true(all(c("id", "recruiter_id", "degree") %in%
                  names(formals(rds_estimate))))
})

test_that("a replicate can be refitted with no renaming at all", {
  fit <- bs_est()$fit
  b <- hcg_replicates(fit, n_samples = 1, fun = identity)[[1]]
  e <- rds_estimate(b$outcome, b$id, b$recruiter_id, b$degree,
                    time = seq_len(nrow(b)), population_size = 1000)
  expect_equal(sum(e$estimate), 1)
})

# ---- refit configuration ---------------------------------------------------

test_that("start= no longer exists anywhere in the hcg family", {
  # It was implemented, measured, and removed: a start from OTHER data is
  # farther from a replicate's optimum than one cold pass on the replicate's
  # own counts, and in slow-converging regimes the iteration count is set by
  # the contraction rate, not the starting point.
  d <- rdscascade1000
  expect_error(rds_estimate(hiv, data = d, population_size = 1000,
                            start = list(y_hat = 1)),
               "unrecognized argument")
  expect_error(rds_estimate(hiv, data = d, method = "ss",
                            population_size = 1000, start = 1:3),
               "unrecognized argument")
  expect_error(hcg(hiv, data = d, population_size = 1000,
                   time = seq_len(nrow(d)), start = list(y_hat = 1)),
               "unused argument")
})

test_that("bootstrap refits run at nodes = 64 and drop the weight vector", {
  d <- rdscascade1000
  est <- suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000))
  set.seed(4)
  b <- suppressWarnings(hcg_replicates(est$fit, n_samples = 1,
                                       fun = function(x) x))[[1]]
  got <- RDS2:::.replicate_estimator(est, weights = FALSE)(b)
  ref64 <- suppressWarnings(RDS2:::.rds_estimate_fit(
    outcome = b$outcome, id = b$id, recruiter_id = b$recruiter_id,
    degree = b$degree, time = seq_len(nrow(b)), population_size = 1000,
    weights = FALSE, hcg_args = list(nodes = 64)))
  expect_identical(got$estimate, ref64$estimate)
  expect_null(got$weights)
})

test_that("an explicit nodes on the estimate governs its refits too", {
  d <- rdscascade1000
  est <- suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000,
                                       nodes = 96))
  set.seed(4)
  b <- suppressWarnings(hcg_replicates(est$fit, n_samples = 1,
                                       fun = function(x) x))[[1]]
  got <- RDS2:::.replicate_estimator(est, weights = FALSE)(b)
  ref96 <- suppressWarnings(RDS2:::.rds_estimate_fit(
    outcome = b$outcome, id = b$id, recruiter_id = b$recruiter_id,
    degree = b$degree, time = seq_len(nrow(b)), population_size = 1000,
    weights = FALSE, hcg_args = list(nodes = 96)))
  expect_identical(got$estimate, ref96$estimate)
})

test_that("refit_nodes overrides both the default and the estimate's nodes", {
  d <- rdscascade1000
  est <- suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000,
                                       nodes = 96))
  set.seed(4)
  b <- suppressWarnings(hcg_replicates(est$fit, n_samples = 1,
                                       fun = function(x) x))[[1]]
  got <- RDS2:::.replicate_estimator(est, weights = FALSE,
                                     refit_nodes = 128)(b)
  ref128 <- suppressWarnings(RDS2:::.rds_estimate_fit(
    outcome = b$outcome, id = b$id, recruiter_id = b$recruiter_id,
    degree = b$degree, time = seq_len(nrow(b)), population_size = 1000,
    weights = FALSE, hcg_args = list(nodes = 128)))
  expect_identical(got$estimate, ref128$estimate)
})

test_that("refit_nodes is refused where there is no quadrature", {
  d <- rdscascade1000
  # Small-fraction closed form: no block B.
  sf <- suppressWarnings(rds_estimate(hiv, data = d))
  expect_error(hcg_bootstrap(sf, n_samples = 5, refit_nodes = 64),
               "no quadrature")
  # Volz-Heckathorn: weights are 1/degree.
  vh <- suppressWarnings(rds_estimate(hiv, data = d, method = "ss"))
  expect_error(hcg_bootstrap(vh, n_samples = 5, refit_nodes = 64),
               "nothing to integrate")
})

test_that("hcg_bootstrap(refit_nodes = 64) reproduces the default exactly", {
  d <- rdscascade1000
  est <- suppressWarnings(rds_estimate(hiv, data = d, population_size = 1000))
  set.seed(31); a <- suppressWarnings(hcg_bootstrap(est, n_samples = 20))
  set.seed(31); b <- suppressWarnings(hcg_bootstrap(est, n_samples = 20,
                                                    refit_nodes = 64))
  expect_identical(a$replicates, b$replicates)
})

test_that("dropping refit weights leaves a continuous bootstrap se intact", {
  # The continuous estimand is a Hajek mean, so the refit computes what it
  # needs internally either way; weights = FALSE only skips the per-subject
  # calibration the interval never reads.
  d <- rdscascade1000
  est <- suppressWarnings(rds_estimate(age, data = d, population_size = 1000))
  set.seed(9)
  bs <- suppressWarnings(hcg_bootstrap(est, n_samples = 30))
  expect_true(is.finite(bs$se) && bs$se > 0)
  expect_equal(nrow(bs$replicates), 30)
})

# ---- seeded method = "ss": generator/refit parity ---------------------------
#
# A seeded SS estimate must bootstrap the SEEDED estimator: the generating
# fit carries the estimate's seed weights (so hcg_replicates redraws the
# seeds and stamps seed_weights on every replicate), and the replicate refit
# runs the joint solver with them. Until 2026-08-04 the refit silently
# dropped the seed channel and the SE measured the conditioned estimator --
# the replicate refit reproduced the CONDITIONED point estimate to 5e-11
# while sitting 8e-3 from the seeded one it should replay.

sb_d <- local({
  set.seed(97)
  n <- 80L; m <- 8L
  rid <- character(n); rid[1:m] <- "s0"
  for (i in (m + 1):n) rid[i] <- as.character(sample.int(i - 1L, 1L))
  outcome <- c(rep(c("x", "y"), m / 2),
               sample(c("x", "y"), n - m, TRUE, prob = c(0.75, 0.25)))
  degree <- ifelse(outcome == "x", sample(2:6, n, TRUE),
                   sample(12:25, n, TRUE))
  sw <- rep(NA_real_, n); sw[1:m] <- 1 / degree[1:m]
  # Rows are in recruitment order by construction (a recruiter always
  # precedes its recruits). `time` is not read by the order-free ss
  # estimator itself, but the finite-population generator the BOOTSTRAP
  # builds from the estimate requires it.
  data.frame(id = as.character(seq_len(n)), recruiter_id = rid,
             degree = degree, outcome = outcome, sw = sw,
             time = seq_len(n), stringsAsFactors = FALSE)
})

test_that("a seeded ss replicate refit replays the seeded estimator", {
  # nodes = 64 on the point fits so the refit (which runs at ss$nodes) is
  # the same quadrature and equality is exact rather than certified-close.
  est_seeded <- rds_estimate(outcome, id, recruiter_id, degree, time = time, data = sb_d,
                             method = "ss", population_size = 2000,
                             seed_weights = sw, nodes = 64)
  est_cond <- rds_estimate(outcome, id, recruiter_id, degree, time = time, data = sb_d,
                           method = "ss", population_size = 2000, nodes = 64)
  # PRECONDITION: the two estimators differ measurably here, or parity
  # would be vacuous.
  expect_gt(max(abs(est_seeded$estimate - est_cond$estimate)), 1e-4)

  est_fun <- RDS2:::.replicate_estimator(est_seeded, weights = FALSE)
  b <- est_seeded$data
  b$outcome <- est_seeded$raw_outcome
  b$seed_weights <- sb_d$sw            # what the generator stamps on a replicate
  rep_est <- est_fun(b)
  expect_equal(rep_est$estimate, est_seeded$estimate)
  # A seeded estimate refuses a replicate that lost its seed_weights column
  # rather than silently refitting the conditioned estimator.
  b$seed_weights <- NULL
  expect_error(est_fun(b), "seed_weights")

  # The VH limit, same contract (no quadrature, so equality is exact).
  est_vh <- rds_estimate(outcome, id, recruiter_id, degree, time = time, data = sb_d,
                         method = "ss", seed_weights = sw)
  est_fun_vh <- RDS2:::.replicate_estimator(est_vh, weights = FALSE)
  b_vh <- est_vh$data
  b_vh$outcome <- est_vh$raw_outcome
  b_vh$seed_weights <- sb_d$sw
  expect_equal(est_fun_vh(b_vh)$estimate, est_vh$estimate)
})

test_that("the ss generator carries the seed design to the generating fit", {
  est_seeded <- rds_estimate(outcome, id, recruiter_id, degree, time = time, data = sb_d,
                             method = "ss", population_size = 2000,
                             seed_weights = sw, nodes = 64)
  gen <- suppressWarnings(RDS2:::.bootstrap_generator(est_seeded, list()))
  expect_false(is.null(gen$seed_weights))
  expect_identical(gen$seed_design_declared, "srs")
  # Design-generated weights (no explicit vector) ride the ss fit the same
  # way, so the generator can read them off.
  est_gen <- rds_estimate(outcome, id, recruiter_id, degree, time = time, data = sb_d,
                          method = "ss", population_size = 2000,
                          seed_design = "ppd", nodes = 64)
  expect_false(is.null(est_gen$fit$seed_weights))
  expect_identical(est_gen$fit$recipe$seed_design, "ppd")
})

test_that("a seeded ss estimate bootstraps end to end", {
  est_seeded <- rds_estimate(outcome, id, recruiter_id, degree, time = time, data = sb_d,
                             method = "ss", population_size = 2000,
                             seed_weights = sw, nodes = 64)
  set.seed(11)
  # sb_d's seeds split 4/4, under the tilted resample's 5-per-group floor:
  # this run doubles as the recorded-fallback path, end to end.
  expect_message(
    bs <- suppressWarnings(hcg_bootstrap(est_seeded, n_samples = 20)),
    "falling back")
  expect_identical(bs$seed_redraw, "srs")
  expect_match(bs$seed_redraw_reason, "at least 5")
  expect_true(all(is.finite(bs$se)) && all(bs$se > 0))
  expect_equal(nrow(bs$replicates), 20)
})

# ---- ci_type: normal (truncated) and percentile ----------------------------
#
# RDS2_CI_TYPE_PLAN.md. Two things are pinned here. First, that the default is
# what it was except for truncation to [0, 1] on a categorical outcome.
# Second, that "percentile" is exactly the column quantiles of `$replicates`
# and nothing else moves with it: not the se, not the design effect.

# A bootstrap result built from replicates we choose, through the same
# .attach_bootstrap() both bootstraps finish in.
ci_fake <- function(est_obj, mat, ci_type = "normal") {
  reps <- lapply(seq_len(nrow(mat)), function(b) {
    list(est = if (is.null(colnames(mat))) mat[b, 1] else mat[b, ],
         converged = TRUE)
  })
  RDS2:::.attach_bootstrap(est_obj, reps, nrow(mat), ci_type)
}

test_that("the default is the normal type and records it", {
  expect_identical(bs_e$ci_type, "normal")
  expect_identical(summary(bs_e)$ci_type, "normal")
})

test_that("percentile is the column quantiles of the replicates", {
  set.seed(11)
  expect_message(p <- hcg_bootstrap(bs_est(), n_samples = 30,
                                    ci_type = "percentile"),
                 "1000 or more")
  expect_identical(p$ci_type, "percentile")
  q <- t(apply(p$replicates, 2, quantile, probs = c(0.025, 0.975)))
  expect_equal(unname(p$ci), unname(q))
  # Same seed, same replicates: only the interval differs.
  expect_identical(p$replicates, bs_e$replicates)
  expect_identical(p$se, bs_e$se)
  expect_identical(p$deff, bs_e$deff)
  expect_false(isTRUE(all.equal(unname(p$ci), unname(bs_e$ci))))
})

test_that("confint gives either type from one object, at any level", {
  set.seed(11)
  p <- suppressMessages(hcg_bootstrap(bs_est(), n_samples = 30,
                                      ci_type = "percentile"))
  # normal object -> percentile limits, with no message and no re-run
  expect_silent(cp <- confint(bs_e, ci_type = "percentile"))
  expect_equal(unname(cp), unname(p$ci))
  # percentile object -> normal limits
  expect_equal(unname(confint(p, ci_type = "normal")), unname(confint(bs_e)))
  # the default follows the object
  expect_equal(unname(confint(p)), unname(p$ci))
  q90 <- t(apply(bs_e$replicates, 2, quantile, probs = c(0.05, 0.95)))
  expect_equal(unname(confint(bs_e, level = 0.9, ci_type = "percentile")),
               unname(q90))
  expect_equal(colnames(confint(bs_e, level = 0.9, ci_type = "percentile")),
               c("5 %", "95 %"))
  expect_error(confint(bs_e, ci_type = "bca"), "should be one of")
})

test_that("an object saved before ci_type existed behaves as normal", {
  old <- bs_e; old$ci_type <- NULL
  expect_equal(confint(old), confint(bs_e))
  expect_identical(summary(old)$ci_type, "normal")
  expect_true(grepl("1.96 se",
                    paste(capture.output(print(old)), collapse = " ")))
})

test_that("an invalid ci_type is refused before any replicate is drawn", {
  expect_error(hcg_bootstrap(bs_est(), n_samples = 30, ci_type = "bca"),
               "should be one of")
})

test_that("the normal interval is truncated to [0, 1] for a proportion", {
  e <- bs_est()
  e$estimate[] <- c(0.99, 0.01)
  set.seed(5)
  x <- pmin(pmax(rnorm(200, 0.01, 0.02), 0), 1)
  mat <- cbind(1 - x, x); colnames(mat) <- names(e$estimate)
  b <- ci_fake(e, mat)
  # both levels cross a boundary untruncated
  expect_lt(0.01 - 1.96 * b$se[[2]], 0)
  expect_gt(0.99 + 1.96 * b$se[[1]], 1)
  expect_identical(unname(b$ci[2, "lower"]), 0)
  expect_identical(unname(b$ci[1, "upper"]), 1)
  # the untruncated side, and the se, are exactly what they were
  expect_equal(unname(b$ci[2, "upper"]), 0.01 + 1.96 * b$se[[2]])
  expect_equal(unname(b$ci[1, "lower"]), 0.99 - 1.96 * b$se[[1]])
  expect_equal(unname(b$se), unname(apply(mat, 2, sd)))
  # confint truncates at another level too
  w <- confint(b, level = 0.99)
  expect_identical(unname(w[2, 1]), 0)
  expect_identical(unname(w[1, 2]), 1)
  expect_true(grepl("truncated to \\[0, 1\\]",
                    paste(capture.output(print(b)), collapse = " ")))
})

test_that("an interval inside [0, 1] is untouched by the truncation", {
  expect_equal(unname(bs_e$ci[, 1]), unname(bs_e$estimate - 1.96 * bs_e$se))
  expect_equal(unname(bs_e$ci[, 2]), unname(bs_e$estimate + 1.96 * bs_e$se))
  expect_true(all(bs_e$ci >= 0 & bs_e$ci <= 1))
})

test_that("a continuous outcome is not truncated, and takes percentiles", {
  e <- rds_estimate(todiseased, data = rdsmadrona,
                    time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  set.seed(6)
  mat <- matrix(rnorm(200, e$estimate, 10 * abs(e$estimate) + 5), ncol = 1)
  b <- ci_fake(e, mat)
  expect_lt(b$ci[1, "lower"], 0)             # a negative limit survives
  expect_equal(unname(b$ci[1, "lower"]), unname(e$estimate - 1.96 * b$se))
  expect_false(grepl("truncated",
                     paste(capture.output(print(b)), collapse = " ")))
  p <- ci_fake(e, mat, "percentile")
  expect_equal(unname(p$ci[1, ]),
               unname(quantile(mat[, 1], c(0.025, 0.975))))
  expect_equal(rownames(p$ci), "mean")
})

test_that("an estimate outside its percentile interval is warned about", {
  e <- bs_est()
  set.seed(7)
  # replicates centred well away from the estimate
  x <- pmin(pmax(rnorm(200, e$estimate[[2]] + 0.2, 0.01), 0), 1)
  mat <- cbind(1 - x, x); colnames(mat) <- names(e$estimate)
  expect_warning(p <- ci_fake(e, mat, "percentile"),
                 "outside its own percentile interval")
  # not clamped: the limits are still the quantiles
  expect_equal(unname(p$ci[2, ]), unname(quantile(x, c(0.025, 0.975))))
  # the normal interval is anchored on the estimate and says nothing
  expect_silent(n <- ci_fake(e, mat))
  expect_true(n$ci[2, 1] < e$estimate[[2]] && e$estimate[[2]] < n$ci[2, 2])
})

test_that("no message at 1000 replicates or for the normal type", {
  expect_silent(RDS2:::.note_percentile_replicates("percentile", 1000L))
  expect_silent(RDS2:::.note_percentile_replicates("normal", 30L))
  expect_message(RDS2:::.note_percentile_replicates("percentile", 999L),
                 "999 replicates")
})

test_that("ci_type does not disturb positional arguments", {
  # `parallel` is still the third argument of the method.
  expect_identical(names(formals(RDS2:::hcg_bootstrap.rds_estimate))[1:3],
                   c("estimate", "n_samples", "parallel"))
  expect_identical(names(formals(lb_bootstrap))[1:3],
                   c("estimate", "n_samples", "parallel"))
})

test_that("confint refuses an argument it does not use", {
  # The trap this closes: a misnamed argument fell into `...` and the normal
  # interval came back as if it had been asked for.
  expect_error(confint(bs_e, type = "percentile"), "ci_type")
  expect_error(confint(bs_e, type = "percentile"), "does not use")
  expect_error(confint(bs_e, levle = 0.9), "`levle`")
  expect_error(confint(bs_e, "1", 0.95, "normal", 7), "unnamed value")
  # the real arguments still work, by name and by position
  expect_silent(confint(bs_e, ci_type = "percentile"))
  expect_equal(confint(bs_e, "1", 0.9, "normal"),
               confint(bs_e, parm = "1", level = 0.9))
})
