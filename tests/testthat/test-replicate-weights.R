# rds_replicate_weights(): weights per bootstrap replicate, attributed back to
# the original rows.
#
# The sharpest available check on the attribution is an exact identity rather
# than an approximation, and it is worth stating why it holds. Attribution
# matches on (fitted group, degree), so a replicate unit in group g always
# lands on an original respondent in group g. The column's weight mass on
# group g is therefore exactly the replicate's, and the Hajek proportion
# computed from the column is IDENTICALLY that replicate's own estimate. If
# the attribution ever stopped conditioning on group, this test would fail
# immediately; a variance-only check would not notice for a long time.

data(rdsmadrona, package = "RDS2")

rw_est <- function(...) rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                                     population_size = 1000, ...)

set.seed(101)
rw_e <- rw_est()
rw <- rds_replicate_weights(rw_e, n_samples = 15)

# ---- shape and alignment ---------------------------------------------------

test_that("the frame is n x (B + 1) with the sample weights first", {
  expect_s3_class(rw, "data.frame")
  expect_equal(dim(rw), c(nrow(rdsmadrona), 16L))
  expect_equal(names(rw)[1], "weights")
  expect_equal(names(rw)[-1], paste0("rep_", 1:15))
})

test_that("the first column is the estimate's own weights, in input row order", {
  expect_equal(rw$weights, rw_e$weights)
})

test_that("include_sample_weights = FALSE drops it", {
  set.seed(101)
  bare <- rds_replicate_weights(rw_e, n_samples = 5,
                                include_sample_weights = FALSE)
  expect_equal(ncol(bare), 5L)
  expect_equal(names(bare), paste0("rep_", 1:5))
})

test_that("every column carries the population size, not a share", {
  expect_equal(unname(colSums(rw)), rep(1000, 16), tolerance = 1e-6)
})

test_that("weights are non-negative and not all on one row", {
  expect_true(all(as.matrix(rw) >= 0))
  expect_gt(sum(rw$rep_1 > 0), 50)
})

# ---- the identity ----------------------------------------------------------

test_that("each column's Hajek proportion IS that replicate's own estimate", {
  # Both calls draw the same replicates: hcg_replicates() fixes a seed per
  # replicate before drawing, so what `fun` does afterwards cannot change the
  # draw. That makes the two runs comparable replicate by replicate.
  set.seed(202); w <- rds_replicate_weights(rw_e, n_samples = 12,
                                            include_sample_weights = FALSE)
  set.seed(202); b <- hcg_bootstrap(rw_e, n_samples = 12)
  is_one <- rdsmadrona$disease == 1
  from_weights <- vapply(w, function(col) sum(col[is_one]) / sum(col),
                         numeric(1))
  expect_equal(unname(from_weights), unname(b$replicates[, "1"]))
})

test_that("the identity holds for a CONTINUOUS outcome too", {
  # This is what keying attribution on the estimand buys, and what keying it
  # on the fitted group silently loses: with the bin as the key, mass is
  # preserved per quantile bin rather than per value, so the column's weighted
  # MEAN is not the replicate's mean. Only the proportion case would notice.
  e <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 1000)
  set.seed(404); w <- rds_replicate_weights(e, n_samples = 12,
                                            include_sample_weights = FALSE)
  set.seed(404); b <- hcg_bootstrap(e, n_samples = 12)
  y <- rdsmadrona$todiseased
  from_weights <- vapply(w, function(col) sum(col * y) / sum(col), numeric(1))
  expect_equal(unname(from_weights), unname(b$replicates[, 1]))
})

test_that("the identity survives excluded subjects", {
  d <- rdsmadrona
  set.seed(7); d$disease[sample.int(nrow(d), 40)] <- NA
  e <- rds_estimate(factor(disease), data = d, time = seq_len(nrow(d)), population_size = 1000)
  set.seed(505); w <- rds_replicate_weights(e, n_samples = 10,
                                            include_sample_weights = FALSE)
  set.seed(505); b <- hcg_bootstrap(e, n_samples = 10)
  keep <- !is.na(d$disease)
  is_one <- keep & d$disease == 1
  from_weights <- vapply(w, function(col) sum(col[is_one]) / sum(col[keep]),
                         numeric(1))
  expect_equal(unname(from_weights), unname(b$replicates[, "1"]))
  # excluded rows must carry no weight in any column
  expect_true(all(as.matrix(w)[!keep, ] == 0))
})

test_that("the survey package reproduces the bootstrap standard error", {
  skip_if_not_installed("survey")
  set.seed(303); w <- rds_replicate_weights(rw_e, n_samples = 40)
  set.seed(303); b <- hcg_bootstrap(rw_e, n_samples = 40)
  d <- survey::svrepdesign(data = rdsmadrona, weights = w$weights,
                           repweights = w[-1], type = "bootstrap",
                           combined.weights = TRUE)
  m <- survey::svymean(~ factor(disease), d)
  # SE() drops the names that coef() carries, so index by position: level "1"
  # is the second term.
  se <- unname(survey::SE(m))[match("factor(disease)1", names(stats::coef(m)))]
  # svrepdesign divides by B - 1 and centres on the replicate mean, exactly as
  # sd() does, so this is an equality and not a tolerance-band comparison.
  expect_equal(se, unname(b$se[["1"]]), tolerance = 1e-6)
})

# ---- estimator fidelity ----------------------------------------------------

test_that("replicate weights follow the estimator, not a default one", {
  # An SS estimate's replicate weights must be SS weights. The two estimators
  # give visibly different weight distributions on the same data.
  ss <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
                       seeds = !(rdsmadrona$recruiter_id %in% rdsmadrona$id))
  e <- rds_estimate(method = "ss", factor(disease), fit = ss, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  set.seed(104); w_ss <- rds_replicate_weights(e, n_samples = 5)
  set.seed(104); w_hcg <- rds_replicate_weights(rw_e, n_samples = 5)
  expect_equal(unname(colSums(w_ss)), rep(1000, 6), tolerance = 1e-6)
  expect_false(isTRUE(all.equal(w_ss$rep_1, w_hcg$rep_1)))
})

test_that("an ss_estimate's columns land on the user's row order", {
  # ss_estimate never sorts, but the generator does, so the column must be
  # mapped back through subject id rather than by position. A row-order bug
  # here would leave the sample weights and the replicate columns describing
  # different people.
  ss <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
                       seeds = !(rdsmadrona$recruiter_id %in% rdsmadrona$id))
  e <- rds_estimate(method = "ss", factor(disease), fit = ss, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  set.seed(105); w <- rds_replicate_weights(e, n_samples = 8)
  expect_equal(w$weights, e$weights)
  is_one <- rdsmadrona$disease == 1
  set.seed(105); b <- hcg_bootstrap(e, n_samples = 8)
  from_weights <- vapply(w[-1], function(col) sum(col[is_one]) / sum(col),
                         numeric(1))
  expect_equal(unname(from_weights), unname(b$replicates[, "1"]))
})

test_that("a permuted input gives the same weights on the same subjects", {
  # `rtime` travels with the subject; seq_len(nrow(.)) would be a property of
  # the row position, so the permuted copy would be ordered differently and
  # the comparison would be meaningless.
  md <- rdsmadrona; md$rtime <- seq_len(nrow(md))
  e1 <- rds_estimate(factor(disease), data = md, time = rtime,
                     population_size = 1000)
  set.seed(9); d2 <- md[sample.int(nrow(md)), ]
  e2 <- rds_estimate(factor(disease), data = d2, time = rtime,
                     population_size = 1000)
  set.seed(106); w1 <- rds_replicate_weights(e1, n_samples = 4)
  set.seed(106); w2 <- rds_replicate_weights(e2, n_samples = 4)
  # Row i of w2 describes subject d2$id[i]; line them up by id.
  back <- match(as.character(md$id), as.character(d2$id))
  expect_equal(w2$weights[back], w1$weights)
})

# ---- validation ------------------------------------------------------------

test_that("a fit rather than an estimate is refused", {
  expect_error(rds_replicate_weights(rw_e$fit, n_samples = 2),
               "rds_estimate")
})

test_that("an estimate carrying no weights is refused", {
  e <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                    population_size = 1000, weights = FALSE)
  expect_error(rds_replicate_weights(e, n_samples = 2), "no weights")
})

test_that("n_samples must be positive", {
  expect_error(rds_replicate_weights(rw_e, n_samples = 0), "positive")
})

test_that("misspelled pass-through options are caught", {
  expect_error(rds_replicate_weights(rw_e, n_samples = 2, engin = "r"),
               "unrecognized argument")
})

# ---- internals: the attribution table --------------------------------------

test_that(".recon_table keyed on row index maps cells to their own rows", {
  g <- factor(c("a", "a", "b", "b", "b"))
  d <- c(2, 2, 3, 3, 9)
  tab <- RDS2:::.recon_table(g, d, seq_len(5))
  set.seed(1)
  drawn <- RDS2:::.recon_draw(g, d, tab)
  # Every draw must land on a row sharing the drawn cell.
  expect_equal(drawn$n_fallback, 0L)
  expect_true(all(paste0(g[drawn$value], "\r", d[drawn$value]) ==
                  paste0(g, "\r", d)))
})

test_that(".recon_draw falls back to the group marginal for an unseen cell", {
  g <- factor(c("a", "a", "b"), levels = c("a", "b"))
  tab <- RDS2:::.recon_table(g, c(2, 2, 3), seq_len(3))
  drawn <- RDS2:::.recon_draw(factor("a", levels = c("a", "b")), 99, tab)
  expect_equal(drawn$n_fallback, 1L)
  expect_true(drawn$value %in% c(1L, 2L))     # an "a" row, just not degree 99
})

# ---- continuous outcomes ---------------------------------------------------
# The attribution identity extends to a continuous estimand: replicate units
# carry reconstructed raw values, attribution matches within (group, degree),
# and each column's Hajek MEAN is identically that replicate's own estimate.
# Verified exact to ~1e-13 at scoping (2026-08-16); this pins it.

test_that("continuous replicate weights reproduce each replicate's mean", {
  data(rdscascade10000)
  d <- rdscascade10000
  est <- rds_estimate(age, data = d, population_size = 10000,
                      small_fraction = TRUE)

  set.seed(606)
  rw <- rds_replicate_weights(est, n_samples = 12)
  expect_equal(dim(rw), c(nrow(d), 13L))
  expect_false(anyNA(rw))
  expect_equal(rw$weights, unname(weights(est)))

  # Same seed => the same replicate set as the bootstrap, so the column
  # means and the replicate estimates are one multiset, and the
  # column-variance route reproduces the bootstrap standard error.
  col_means <- vapply(rw[-1], function(w) sum(w * d$age) / sum(w), numeric(1))
  set.seed(606)
  hb <- hcg_bootstrap(est, n_samples = 12)
  reps <- vapply(hb$replicates, function(r) unname(r), numeric(1))
  expect_equal(sort(unname(col_means)), sort(reps), tolerance = 1e-8)
  expect_equal(stats::sd(col_means), unname(hb$se), tolerance = 1e-8)
})
