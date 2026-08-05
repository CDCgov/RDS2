# Guard against `$` partial matching answering a presence check.
#
# The bootstrap fields of an rds_estimate are absent until rds_bootstrap()
# runs, and several methods branch on whether they are there. See
# setup-strict-matching.R for the incident that motivated this file.

# Run an expression and return any partial-match warnings it raised.
partial_match_warnings <- function(expr) {
  old <- options(warnPartialMatchDollar = TRUE)
  on.exit(options(old), add = TRUE)
  got <- character(0)
  withCallingHandlers(
    force(expr),
    warning = function(w) {
      m <- conditionMessage(w)
      if (grepl("partial match", m, fixed = TRUE)) got <<- c(got, m)
      invokeRestart("muffleWarning")
    })
  got
}

make_est <- function(method, seed_design = "convenience") {
  set.seed(31)
  n <- 220L; ns <- 12L
  id <- as.character(seq_len(n)); rid <- character(n); rid[seq_len(ns)] <- "seed"
  for (i in (ns + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:30, n, TRUE),
                  outcome = sample(c("a", "b", "c"), n, TRUE),
                  time = seq_len(n), stringsAsFactors = FALSE)
  rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
               method = method, population_size = 5000,
               seed_design = seed_design)
}

test_that("the un-bootstrapped surface never resolves a field by partial match", {
  for (meth in c("hcg", "ss")) {
    est <- make_est(meth)
    # PRECONDITION: the fields whose presence is being tested really are
    # absent, and a same-prefixed field really is present -- otherwise this
    # test passes for the wrong reason.
    expect_false("se" %in% names(est), info = meth)
    expect_true(any(grepl("^se", names(est))), info = meth)

    w <- partial_match_warnings({
      print(est)
      summary(est)
      as.data.frame(est)
      try(confint(est), silent = TRUE)
    })
    expect_equal(w, character(0), info = meth)
  }
})

test_that("presence checks read `se` exactly, whatever else starts with 'se'", {
  for (meth in c("hcg", "ss")) {
    est <- make_est(meth)
    # The direct statement of the bug: `$` finds a same-prefixed field, `[[`
    # does not. The methods must behave like the second.
    expect_null(est[["se"]], info = meth)
    expect_false(is.null(est$seed_design_declared), info = meth)

    # print must take the no-bootstrap branch: no "bootstrap replicates" line
    out <- paste(capture.output(print(est)), collapse = "\n")
    expect_false(grepl("bootstrap replicates", out), info = meth)

    # summary must not invent a standard error
    expect_null(summary(est)$se, info = meth)

    # and confint must REFUSE rather than return NA intervals -- the reason
    # the absent field is not materialised as NA
    expect_error(confint(est))
  }
})

test_that("after a real bootstrap the same surface reports it", {
  # The other side of the branch, so a fix that simply disabled the bootstrap
  # path everywhere would fail here.
  est <- make_est("hcg")
  set.seed(2)
  est <- rds_bootstrap(est, n_samples = 12)
  expect_false(is.null(est[["se"]]))
  out <- paste(capture.output(print(est)), collapse = "\n")
  expect_true(grepl("bootstrap replicates", out))
  expect_false(is.null(summary(est)$se))
  expect_silent(ci <- confint(est))
  expect_equal(nrow(ci), length(est$estimate))
})
