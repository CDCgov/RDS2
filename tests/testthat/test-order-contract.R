# The kernel-side ordering contract.
#
# The finite-population estimator reads the sample as a sequence, and a wrong
# order does not error -- it silently returns a wrong-but-finite answer. These
# tests are what convert that into a loud failure.

data(rdsmadrona, package = "RDS2")
n <- nrow(rdsmadrona)
sorted_time <- seq_len(n)
set.seed(99)
shuffled <- rdsmadrona[sample(n), ]

# ---- .assert_recruitment_order --------------------------------------------

test_that("the assertion passes on correctly ordered data", {
  expect_true(RDS2:::.assert_recruitment_order(
    sorted_time, rdsmadrona$id, rdsmadrona$recruiter_id))
})

test_that("the assertion rejects missing times", {
  tm <- sorted_time; tm[5] <- NA
  expect_error(RDS2:::.assert_recruitment_order(tm, rdsmadrona$id,
                                                rdsmadrona$recruiter_id),
               "missing value")
})

test_that("the assertion rejects a non-monotone time", {
  expect_error(RDS2:::.assert_recruitment_order(rev(sorted_time), rdsmadrona$id,
                                                rdsmadrona$recruiter_id),
               "not non-decreasing")
})

test_that("the assertion catches what time-sortedness alone would miss", {
  # Every time tied, so is.unsorted() is FALSE, yet the tree is violated.
  # This is the rdstime situation (484 of 511 timestamps tied) and the reason
  # both invariants are checked rather than just the cheap one.
  tied <- rep(1, n)
  expect_false(is.unsorted(tied))
  expect_error(RDS2:::.assert_recruitment_order(tied, shuffled$id,
                                                shuffled$recruiter_id),
               "before their recruiter")
})

test_that("the error names the correct sort key, not order(time)", {
  err <- tryCatch(RDS2:::.assert_recruitment_order(rep(1, n), shuffled$id,
                                                   shuffled$recruiter_id),
                  error = conditionMessage)
  expect_match(err, "order\\(time, wave, id\\)", fixed = FALSE)
  expect_match(err, "rds_estimate")
})

# ---- hcg_exact / hcg -------------------------------------------------------

test_that("hcg_exact requires time", {
  expect_error(hcg_exact(disease, data = rdsmadrona, population_size = 1000),
               "requires `time`")
})

test_that("hcg_exact accepts correctly ordered data", {
  fit <- hcg_exact(disease, data = rdsmadrona, time = sorted_time,
                   population_size = 1000)
  expect_equal(fit$estimation_mode, "finite_population")
})

test_that("hcg_exact rejects unordered data", {
  expect_error(hcg_exact(disease, data = shuffled, time = rep(1, n),
                         population_size = 1000),
               "before their recruiter")
})

test_that("hcg requires time only on the finite-population path", {
  expect_error(hcg(disease, data = rdsmadrona, population_size = 1000),
               "requires `time`")
  # order-free paths need none
  expect_silent(hcg(disease, data = rdsmadrona))
  expect_silent(hcg(disease, data = rdsmadrona, population_size = 1e9))
  expect_silent(hcg(disease, data = rdsmadrona, population_size = 1000,
                    small_fraction = TRUE))
})

test_that("hcg resolves time itself rather than passing a promise down", {
  # If hcg() forwarded the unevaluated argument, hcg_exact would try to
  # resolve `wave` in hcg()'s frame and fail with "object not found".
  fit <- hcg(disease, id = id, recruiter_id = recruiter_id, degree = degree,
             time = wave, data = rdsmadrona, population_size = 1000)
  expect_equal(fit$estimation_mode, "finite_population")
})

# ---- hcg_replicates ---------------------------------------------------------

test_that("hcg_replicates checks the topological order of a hand-built fit", {
  # A fit from rds_estimate() is ordered by construction, so the only way to
  # reach this check is a fit assembled by hand -- which is exactly the path
  # that needs guarding, since nothing else validates it.
  fit <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)$fit
  bad <- fit
  bad$data <- fit$data[rev(seq_len(nrow(fit$data))), ]
  expect_error(hcg_replicates(bad, n_samples = 2), "before their recruiter")
})

test_that("hcg_replicates needs no time, only a valid order", {
  fit <- rds_estimate(disease, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)$fit
  reps <- hcg_replicates(fit, n_samples = 2, fun = function(b) mean(b$degree))
  expect_length(reps, 2)
})

# ---- rds_estimate satisfies the contract by construction -------------------

test_that("rds_estimate accepts data the kernels would reject", {
  # shuffled rows, and rdstime's heavily tied timestamps
  expect_s3_class(rds_estimate(disease, data = shuffled, time = seq_len(nrow(shuffled)), population_size = 1000),
                  "rds_estimate")
  data(rdstime, package = "RDS2")
  scrambled <- rdstime[sample(nrow(rdstime)), ]
  expect_s3_class(
    rds_estimate(var1, id = SER, recruiter_id = recruiter.id, degree = NETWORK,
                 time = DATEINTERVIEW, data = scrambled, population_size = 3000),
    "rds_estimate")
})
