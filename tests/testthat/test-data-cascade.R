# The rdscascade* datasets: structure, internal consistency, and the
# properties the help page claims for them. Shipped data is an API -- a quiet
# regeneration that changed a column type or broke the conditional-NA coding
# would invalidate every worked example built on it, so the contract is pinned
# here.

cascade_names <- c("rdscascade1000", "rdscascade2500", "rdscascade5000",
                   "rdscascade10000", "rdscascade100k")
cascade_N <- c(1000, 2500, 5000, 10000, 100000)
names(cascade_N) <- cascade_names
cascade_levels <- c("HIV-", "HIV+ undiagnosed", "HIV+ diagnosed, no ART",
                    "HIV+ on ART, unsuppressed", "HIV+ on ART, suppressed")

for (nm in cascade_names) {
  data(list = nm, package = "RDS2", envir = environment())
}
data(rdscascade_truth, package = "RDS2", envir = environment())

# ---- structure --------------------------------------------------------------

test_that("all five datasets have the documented shape", {
  for (nm in cascade_names) {
    d <- get(nm)
    expect_s3_class(d, "data.frame")
    expect_equal(nrow(d), 500L, info = nm)
    expect_named(d, c("id", "recruiter_id", "degree", "time", "age", "hiv",
                      "diagnosed", "on_art", "suppressed", "cascade"),
                 info = nm)
    expect_type(d$id, "character")
    expect_type(d$recruiter_id, "character")
    expect_s3_class(d$time, "Date")
    expect_s3_class(d$cascade, "factor")
    expect_equal(levels(d$cascade), cascade_levels, info = nm)
  }
})

test_that("every dataset is a valid recruitment forest with 10 seeds", {
  for (nm in cascade_names) {
    d <- get(nm)
    expect_true(rds_validate_tree(d$id, d$recruiter_id), info = nm)
    expect_equal(sum(d$recruiter_id == "seed"), 10L, info = nm)
  }
})

test_that("rows are in recruitment order with non-decreasing dates", {
  # The crawl appends subjects in recruitment order, so the shipped row order
  # satisfies both invariants the estimators need -- and `time` alone would
  # NOT reproduce it, because interview dates tie heavily by design.
  for (nm in cascade_names) {
    d <- get(nm)
    expect_true(RDS2:::.parent_precedes(d$id, d$recruiter_id), info = nm)
    expect_false(is.unsorted(d$time), info = nm)
    expect_gt(sum(duplicated(d$time)), 100)     # ties are the point
  }
})

test_that("degrees are positive integers and age is in range", {
  for (nm in cascade_names) {
    d <- get(nm)
    expect_true(all(d$degree >= 1), info = nm)
    expect_equal(d$degree, round(d$degree), info = nm)
    expect_true(all(d$age >= 18 & d$age <= 70), info = nm)
  }
})

# ---- the conditional coding --------------------------------------------------

test_that("the indicators are labelled factors with the affirmative last", {
  # Affirmative level LAST: keeps the 0/1 semantics these replaced, makes the
  # binary diagnostic plots show the affirmative rather than its complement,
  # and gives glm() the negative level as reference.
  for (nm in cascade_names) {
    d <- get(nm)
    expect_identical(levels(d$hiv), c("Negative", "Positive"), info = nm)
    for (v in c("diagnosed", "on_art", "suppressed")) {
      expect_s3_class(d[[v]], "factor")
      expect_identical(levels(d[[v]]), c("No", "Yes"), info = paste(nm, v))
    }
  }
})

test_that("each cascade indicator is NA exactly where it does not apply", {
  # The three applicability rules are deliberately NOT the same:
  #   diagnosed  -- asked of everyone HIV+
  #   on_art     -- asked of the DIAGNOSED only
  #   suppressed -- measured on everyone HIV+, treated or not, because a viral
  #                 load is drawn from every diagnosed patient and an
  #                 untreated person is essentially never suppressed
  for (nm in cascade_names) {
    d <- get(nm)
    neg <- d$hiv == "Negative"
    expect_identical(is.na(d$diagnosed), neg, info = nm)
    expect_identical(is.na(d$on_art),
                     is.na(d$diagnosed) | d$diagnosed == "No", info = nm)
    expect_identical(is.na(d$suppressed), neg, info = nm)
    # nobody untreated is suppressed
    on <- !is.na(d$on_art) & d$on_art == "Yes"
    expect_true(all(d$suppressed[!neg & !on] == "No"), info = nm)
  }
})

test_that("the cascade factor and the indicator columns tell one story", {
  for (nm in cascade_names) {
    d <- get(nm)
    g <- as.integer(d$cascade)
    expect_identical(d$hiv == "Positive", g >= 2L, info = nm)
    expect_identical(d$diagnosed == "Yes",
                     ifelse(g >= 2L, g >= 3L, NA), info = nm)
    expect_identical(d$on_art == "Yes",
                     ifelse(g >= 3L, g >= 4L, NA), info = nm)
    expect_identical(d$suppressed == "Yes",
                     ifelse(g >= 2L, g == 5L, NA), info = nm)
  }
})

test_that("estimating a conditional 95 excludes exactly the NA subjects", {
  d <- rdscascade10000
  # No factor() wrapper: the column is already a labelled factor, so
  # rds_estimate() reads it as categorical from the declared type.
  e <- suppressMessages(rds_estimate(suppressed, data = d,
                                     population_size = 10000))
  expect_equal(e$n_excluded, sum(is.na(d$suppressed)))
  expect_identical(e$excluded, is.na(d$suppressed))
  # suppression among ALL people living with HIV -- the UNAIDS reading, 0.9^3
  expect_lt(abs(e$estimate[["Yes"]] - 0.9^3), 0.06)
  # on_art conditions on the diagnosed, so it uses fewer subjects
  e2 <- suppressMessages(rds_estimate(on_art, data = d,
                                      population_size = 10000))
  expect_lt(e2$n - e2$n_excluded, e$n - e$n_excluded)
})

# ---- the truth table ---------------------------------------------------------

test_that("rdscascade_truth covers every dataset and sums to one", {
  expect_equal(nrow(rdscascade_truth), 25L)
  expect_setequal(unique(rdscascade_truth$dataset), cascade_names)
  shares <- tapply(rdscascade_truth$share, rdscascade_truth$dataset, sum)
  expect_equal(as.numeric(shares), rep(1, 5))
  expect_equal(rdscascade_truth$n, rep(500L, 25L))
})

test_that("realized shares match the nominal 95-95-95 cascade", {
  nominal <- c(0.6, 0.4 * 0.1, 0.4 * 0.9 * 0.1, 0.4 * 0.81 * 0.1,
               0.4 * 0.9^3)
  for (nm in cascade_names) {
    got <- rdscascade_truth$share[rdscascade_truth$dataset == nm]
    # integer rounding of group sizes is the only slack: at most 0.5/N per
    # group in ABSOLUTE share, largest at N = 1000 (0.0320 vs 0.0324). A
    # relative tolerance would be the wrong yardstick for the small groups.
    expect_lt(max(abs(got - nominal)), 1e-3, label = nm)
  }
})

test_that("differential activity shows in the truth table as documented", {
  md <- function(nm) {
    t <- rdscascade_truth[rdscascade_truth$dataset == nm, ]
    t$mean_degree[match(cascade_levels, t$group)]
  }
  # none: flat -- but only the two large groups (600 and 292 members) have
  # stable realized means; the mean of the 32-member group carries an SD of
  # ~1.2 degrees from the lognormal draw alone, so it cannot carry a
  # flatness assertion.
  flat <- md("rdscascade1000")
  expect_lt(abs(flat[5] / flat[1] - 1), 0.10)
  # high: undiagnosed best-connected, suppressed least among HIV+, and every
  # HIV+ state above HIV- -- the last clause is what makes the confound
  # visible in a collapsed HIV+/HIV- analysis rather than only across the
  # five cascade states.
  steep <- md("rdscascade10000")
  expect_gt(steep[2] / steep[1], 1.5)             # undiagnosed vs HIV-
  expect_gt(min(steep[2:5]) / steep[1], 1.2)      # even the suppressed
  expect_equal(order(steep[2:5], decreasing = TRUE), 1:4)  # monotone cascade
})

test_that("the HIV+/HIV- degree ratio climbs with the activity level", {
  ratio <- function(nm) {
    t <- rdscascade_truth[rdscascade_truth$dataset == nm, ]
    t <- t[match(cascade_levels, t$group), ]
    sum(t$share[2:5] * t$mean_degree[2:5]) / sum(t$share[2:5]) / t$mean_degree[1]
  }
  r <- vapply(cascade_names, ratio, numeric(1))
  expect_lt(abs(r[["rdscascade1000"]] - 1), 0.06)   # activity off
  expect_gt(r[["rdscascade10000"]], 1.7)            # activity high
  expect_gt(r[["rdscascade100k"]], 1.7)
  # the ratio is the sole driver of the naive estimate's bias, so it must be
  # ordered with the activity ladder
  expect_true(all(diff(r[1:4]) > 0))
})

# ---- the documented statistical properties -----------------------------------

test_that("age is negatively correlated with network size", {
  for (nm in cascade_names) {
    d <- get(nm)
    expect_lt(cor(d$age, log(d$degree)), -0.2)
  }
})

test_that("the size-bias confound is visible where activity is high", {
  truth <- 0.4
  # The whole point of the family: at high differential activity the
  # unweighted sample is wrong by a wide margin, and the correction is worth
  # having. These are pinned generously -- the shipped draws sit near 0.55.
  expect_gt(mean(rdscascade10000$hiv == "Positive"), truth + 0.10)
  expect_gt(mean(rdscascade100k$hiv == "Positive"), truth + 0.10)
  # and absent by construction where activity is off
  expect_lt(abs(mean(rdscascade1000$hiv == "Positive") - truth), 0.05)
})

test_that("homophily raises the design effect without touching the estimate", {
  # The claim the help page makes, asserted rather than described. Homophily
  # is a variance property: it must show in deff and NOT in the point
  # estimate, which is why the scenario table needs both columns.
  fit_deff <- function(nm, N) {
    e <- suppressMessages(rds_estimate(hiv, data = get(nm), time = seq_len(nrow(get(nm))),
                                       population_size = N))
    set.seed(4); b <- suppressWarnings(rds_bootstrap(e, n_samples = 120))
    c(lam2 = sort(abs(eigen(e$fit$theta)$values), decreasing = TRUE)[2],
      deff = b$deff[["Positive"]], est = e$estimate[["Positive"]])
  }
  none <- fit_deff("rdscascade2500", 2500)      # homophily none
  mod  <- fit_deff("rdscascade100k", 1e5)       # homophily moderate
  expect_lt(none[["lam2"]], 0.10)
  expect_gt(mod[["lam2"]], 0.25)
  expect_gt(mod[["deff"]], none[["deff"]])
  # both still recover the truth: homophily moved the spread, not the centre
  expect_lt(abs(none[["est"]] - 0.4), 0.04)
  expect_lt(abs(mod[["est"]] - 0.4), 0.04)
})

test_that("the HCG estimate recovers HIV prevalence on every dataset", {
  # The shipped draws were selected to be typical (see data-raw/rdscascade.R),
  # so one sampling SD is the pinned property, not a hopeful tolerance.
  sds <- c(rdscascade1000 = 0.0192, rdscascade2500 = 0.0251,
           rdscascade5000 = 0.0314, rdscascade10000 = 0.0314,
           rdscascade100k = 0.0385)
  for (nm in cascade_names) {
    d <- get(nm)
    e <- suppressMessages(rds_estimate(hiv, data = d, time = seq_len(nrow(d)),
                                       population_size = cascade_N[[nm]]))
    truth <- sum(rdscascade_truth$share[rdscascade_truth$dataset == nm][-1])
    expect_lt(abs(e$estimate[["Positive"]] - truth), sds[[nm]] + 1e-6, label = nm)
  }
})

test_that("the small-fraction branch engages only for rdscascade100k", {
  e_big <- suppressMessages(rds_estimate(factor(hiv), data = rdscascade100k, time = seq_len(nrow(rdscascade100k)),
                                         population_size = 1e5))
  e_small <- suppressMessages(rds_estimate(factor(hiv), data = rdscascade1000, time = seq_len(nrow(rdscascade1000)),
                                           population_size = 1000))
  expect_equal(e_big$fit$estimation_mode, "small_fraction")
  expect_equal(e_small$fit$estimation_mode, "finite_population")
})
