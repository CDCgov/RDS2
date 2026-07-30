# Unit tests for the preparation layer, including its internal helpers.
#
# These are written in ordinary testthat style, unlike the ported prototype
# batteries in test-dual.R which keep their original check() harness.

# A small hand-checkable tree:
#   s -> 1 -> 2 -> 4
#        1 -> 3
#   s -> 5            (a second seed, no recruits)
tree <- data.frame(
  id           = as.character(1:5),
  recruiter_id = c("s", "1", "1", "2", "s"),
  degree       = c(4, 3, 5, 2, 6),
  outcome      = factor(c("a", "b", "a", "b", "a")),
  stringsAsFactors = FALSE
)

# ---- .parent_index --------------------------------------------------------

test_that(".parent_index maps to rows and marks seeds NA", {
  p <- RDS2:::.parent_index(tree$id, tree$recruiter_id)
  expect_equal(p, c(NA, 1L, 1L, 2L, NA))
})

test_that(".parent_index matches by value, not position", {
  shuffled <- tree[c(5, 4, 3, 2, 1), ]
  p <- RDS2:::.parent_index(shuffled$id, shuffled$recruiter_id)
  expect_equal(shuffled$id[p], c(NA, "2", "1", "1", NA))
})

# ---- .validate_tree -------------------------------------------------------

test_that(".validate_tree accepts a well-formed tree", {
  expect_true(RDS2:::.validate_tree(tree$id, tree$recruiter_id))
})

test_that(".validate_tree rejects duplicate ids", {
  d <- tree; d$id[2] <- d$id[1]
  expect_error(RDS2:::.validate_tree(d$id, d$recruiter_id), "not unique")
})

test_that(".validate_tree rejects missing ids", {
  d <- tree; d$id[3] <- NA
  expect_error(RDS2:::.validate_tree(d$id, d$recruiter_id), "missing")
})

test_that(".validate_tree rejects self-recruitment", {
  d <- tree; d$recruiter_id[3] <- d$id[3]
  expect_error(RDS2:::.validate_tree(d$id, d$recruiter_id), "recruited themselves")
})

test_that(".validate_tree rejects an all-seed sample", {
  d <- tree; d$recruiter_id <- rep("s", 5)
  expect_error(RDS2:::.validate_tree(d$id, d$recruiter_id), "every subject is a seed")
})

test_that(".validate_tree rejects a sample with no seeds", {
  d <- data.frame(id = c("1", "2"), recruiter_id = c("2", "1"))
  expect_error(RDS2:::.validate_tree(d$id, d$recruiter_id), "no seeds")
})

test_that(".validate_tree rejects mismatched lengths", {
  expect_error(RDS2:::.validate_tree(tree$id, tree$recruiter_id[1:3]),
               "different lengths")
})

# ---- .tree_wave -----------------------------------------------------------

test_that(".tree_wave assigns 0 to seeds and parent+1 otherwise", {
  expect_equal(RDS2:::.tree_wave(tree$id, tree$recruiter_id),
               c(0L, 1L, 1L, 2L, 0L))
})

test_that(".tree_wave is independent of row order", {
  o <- c(4, 2, 5, 1, 3)
  s <- tree[o, ]
  expect_equal(RDS2:::.tree_wave(s$id, s$recruiter_id),
               RDS2:::.tree_wave(tree$id, tree$recruiter_id)[o])
})

test_that(".tree_wave handles a deep chain without recursion limits", {
  n <- 5000
  id <- as.character(seq_len(n))
  rid <- c("s", as.character(seq_len(n - 1)))
  expect_equal(RDS2:::.tree_wave(id, rid), seq_len(n) - 1L)
})

test_that(".tree_wave detects a cycle", {
  d <- data.frame(id = c("1", "2", "3"), recruiter_id = c("s", "3", "2"))
  expect_error(RDS2:::.tree_wave(d$id, d$recruiter_id), "cycle")
})

# ---- .tree_n_recruits / .tree_seed_id -------------------------------------

test_that(".tree_n_recruits counts recruits per subject", {
  expect_equal(RDS2:::.tree_n_recruits(tree$id, tree$recruiter_id),
               c(2L, 1L, 0L, 0L, 0L))
})

test_that(".tree_seed_id walks each subject to its seed", {
  expect_equal(RDS2:::.tree_seed_id(tree$id, tree$recruiter_id),
               c("1", "1", "1", "1", "5"))
})

# ---- excluded-level machinery ---------------------------------------------

test_that(".excluded_mask catches NA, the sentinel, and the subset", {
  o <- c("a", NA, "b", RDS2:::.rds_excluded, "a")
  expect_equal(RDS2:::.excluded_mask(o), c(FALSE, TRUE, FALSE, TRUE, FALSE))
  expect_equal(RDS2:::.excluded_mask(o, c(TRUE, TRUE, FALSE, TRUE, TRUE)),
               c(FALSE, TRUE, TRUE, TRUE, FALSE))
})

test_that(".excluded_mask treats NA in subset as excluded", {
  expect_equal(RDS2:::.excluded_mask(c("a", "b"), c(TRUE, NA)),
               c(FALSE, TRUE))
})

test_that(".excluded_mask rejects a subset of the wrong length", {
  expect_error(RDS2:::.excluded_mask(c("a", "b"), TRUE), "length")
})

test_that(".mint_excluded is an exact no-op when nothing is masked", {
  f <- factor(c("a", "b", "a"))
  expect_identical(RDS2:::.mint_excluded(f, c(FALSE, FALSE, FALSE)), f)
})

test_that(".mint_excluded appends the reserved level last", {
  f <- factor(c("a", "b", "a"))
  g <- RDS2:::.mint_excluded(f, c(FALSE, TRUE, FALSE))
  expect_equal(levels(g), c("a", RDS2:::.rds_excluded))
  expect_equal(as.character(g)[2], RDS2:::.rds_excluded)
})

test_that(".excluded_last keeps the declared level order, sentinel last", {
  # Level order is information (a cascade runs in stage order); it must not
  # be alphabetised away. Only the sentinel's position is enforced.
  f <- factor(c("b", "a", RDS2:::.rds_excluded),
              levels = c("b", RDS2:::.rds_excluded, "a"))
  expect_equal(levels(RDS2:::.excluded_last(f)),
               c("b", "a", RDS2:::.rds_excluded))
  g <- factor(c("b", "a"), levels = c("b", "a"))
  expect_identical(RDS2:::.excluded_last(g), g)
})

test_that("estimates come back in the factor's level order", {
  d <- rdscascade5000
  expect_false(identical(levels(d$cascade), sort(levels(d$cascade))))
  e <- suppressWarnings(rds_estimate(cascade, data = d,
                                     population_size = 5000))
  expect_identical(names(e$estimate), levels(d$cascade))
  # And with missing outcomes present, so the reserved level is in play.
  e2 <- suppressWarnings(rds_estimate(diagnosed, data = rdscascade1000,
                                      population_size = 1000))
  expect_identical(names(e2$estimate), levels(rdscascade1000$diagnosed))
})

test_that("a character outcome still reports alphabetically", {
  # Characters have no declared order, so sorted-unique is the convention.
  d <- rdscascade5000
  d$hiv_chr <- as.character(d$hiv)
  e <- rds_estimate(hiv_chr, data = d, population_size = 5000)
  expect_identical(names(e$estimate), sort(unique(d$hiv_chr)))
})

test_that("continuous bins stay in numeric order, not lexicographic", {
  # With enough bins the interval labels misorder alphabetically
  # ("[13,86]" sorts before "[6,13)"), which used to scramble the fitted
  # group order.
  d <- rdscascade5000
  e <- suppressMessages(suppressWarnings(
    rds_estimate(age, data = d, population_size = 5000, breaks = 4,
                 transition_combine_rare_groups = FALSE)))
  lev <- names(e$fit$y_hat)
  lo <- as.numeric(sub("^[\\[(]", "", sub(",.*$", "", lev)))
  expect_false(is.unsorted(lo))
})

test_that(".drop_excluded removes by name and renormalises", {
  est <- c(a = 0.5, b = 0.3, 0.2)
  names(est)[3] <- RDS2:::.rds_excluded
  out <- RDS2:::.drop_excluded(est)
  expect_equal(names(out), c("a", "b"))
  expect_equal(sum(out), 1)
  expect_equal(unname(out), c(0.625, 0.375))
})

test_that(".drop_excluded leaves an unaffected vector alone", {
  est <- c(a = 0.5, b = 0.5)
  expect_identical(RDS2:::.drop_excluded(est), est)
})

test_that(".assert_complete_outcome guards the engine boundary", {
  expect_error(RDS2:::.assert_complete_outcome(c("a", NA)), "estimation engine")
  expect_true(RDS2:::.assert_complete_outcome(c("a", "b")))
})

# ---- continuous binning ---------------------------------------------------

test_that(".cut_quantile short-circuits when there are no more values than bins", {
  expect_equal(levels(RDS2:::.cut_quantile(c(0, 1, 0, 1), 2)), c("0", "1"))
})

test_that(".cut_quantile makes roughly equal-sized quantile bins", {
  x <- 1:100
  b <- RDS2:::.cut_quantile(x, 4)
  expect_equal(nlevels(b), 4)
  expect_true(all(abs(as.numeric(table(b)) - 25) <= 1))
})

test_that(".cut_excluded takes breakpoints from retained values only", {
  # extreme outliers, all excluded, must not move the cut points
  x <- c(1:10, 1e6, 1e6)
  mask <- c(rep(FALSE, 10), TRUE, TRUE)
  b_excl <- RDS2:::.cut_excluded(x, 2, mask)
  b_ref  <- RDS2:::.cut_quantile(x[1:10], 2)
  expect_equal(levels(b_excl), c(levels(b_ref), RDS2:::.rds_excluded))
  expect_equal(as.character(b_excl)[1:10], as.character(b_ref))
  expect_true(all(as.character(b_excl)[11:12] == RDS2:::.rds_excluded))
})

# ---- degree ---------------------------------------------------------------

test_that(".check_degree rejects zero, negative and non-finite degrees", {
  expect_error(RDS2:::.check_degree(c(1, 0, 2)), "degree 0")
  expect_error(RDS2:::.check_degree(c(1, -1, 2)), "negative")
  expect_error(RDS2:::.check_degree(c(1, Inf, 2)), "non-finite")
  expect_true(RDS2:::.check_degree(c(1, 2, NA)))     # NA is imputable, not fatal
})

test_that(".impute_degree uses the within-group median", {
  deg <- c(2, 4, 6, NA, 10, 20, 30, NA)
  out <- factor(c("a", "a", "a", "a", "b", "b", "b", "b"))
  expect_warning(d <- RDS2:::.impute_degree(deg, out), "missing degree")
  expect_equal(d[4], median(c(2, 4, 6)))
  expect_equal(d[8], median(c(10, 20, 30)))
})

test_that(".impute_degree falls back to the overall median for an empty group", {
  deg <- c(2, 4, 6, NA)
  out <- factor(c("a", "a", "a", "b"))
  expect_warning(d <- RDS2:::.impute_degree(deg, out))
  expect_equal(d[4], median(c(2, 4, 6)))
})

test_that(".impute_degree is a no-op with no missing values", {
  deg <- c(1, 2, 3)
  expect_identical(RDS2:::.impute_degree(deg, factor(c("a", "a", "b"))), deg)
})

# ---- time -----------------------------------------------------------------

test_that(".impute_time fills from the recruiter (downward)", {
  tm <- c(10, NA, NA, NA, 40)
  w <- RDS2:::.tree_wave(tree$id, tree$recruiter_id)
  expect_warning(out <- RDS2:::.impute_time(tm, tree$id, tree$recruiter_id, w))
  expect_equal(out[2], 10)    # from parent 1
  expect_equal(out[4], 10)    # from parent 2, itself filled from 1
})

test_that(".impute_time fills a seed upward from its recruits", {
  tm <- c(NA, 20, 30, 40, 50)
  w <- RDS2:::.tree_wave(tree$id, tree$recruiter_id)
  expect_warning(out <- RDS2:::.impute_time(tm, tree$id, tree$recruiter_id, w))
  expect_equal(out[1], 20)    # min of recruits 2 and 3
})

test_that(".impute_time gives an isolated seed the median", {
  tm <- c(10, 20, 30, 40, NA)      # subject 5 is a seed with no recruits
  w <- RDS2:::.tree_wave(tree$id, tree$recruiter_id)
  expect_warning(out <- RDS2:::.impute_time(tm, tree$id, tree$recruiter_id, w))
  expect_equal(out[5], median(c(10, 20, 30, 40)))
})

test_that(".impute_time repairs a recruit timed before its recruiter", {
  tm <- c(100, 50, 60, 70, 10)      # subject 2 precedes its recruiter 1
  w <- RDS2:::.tree_wave(tree$id, tree$recruiter_id)
  # The repair changes the order the estimator reads, so it is reported.
  expect_warning(out <- RDS2:::.impute_time(tm, tree$id, tree$recruiter_id, w),
                 "earlier than the recruiter")
  expect_true(all(out[c(2, 3)] >= out[1]))
  expect_true(out[4] >= out[2])
})

test_that(".impute_time is a no-op on complete, consistent times", {
  tm <- c(10, 20, 30, 40, 50)
  w <- RDS2:::.tree_wave(tree$id, tree$recruiter_id)
  expect_identical(RDS2:::.impute_time(tm, tree$id, tree$recruiter_id, w), tm)
})

test_that(".impute_time errors when every time is missing", {
  w <- RDS2:::.tree_wave(tree$id, tree$recruiter_id)
  expect_error(RDS2:::.impute_time(rep(NA_real_, 5), tree$id,
                                   tree$recruiter_id, w), "missing for every")
})

# ---- ordering -------------------------------------------------------------

test_that(".parent_precedes detects a violated order", {
  expect_true(RDS2:::.parent_precedes(tree$id, tree$recruiter_id))
  rev_tree <- tree[5:1, ]
  expect_false(RDS2:::.parent_precedes(rev_tree$id, rev_tree$recruiter_id))
})

test_that(".rds_order fixes an order that time alone cannot", {
  # every time tied: only the wave tiebreak can order this
  d <- tree[c(4, 3, 2, 5, 1), ]
  tm <- rep(1, 5)
  w <- RDS2:::.tree_wave(d$id, d$recruiter_id)
  expect_false(RDS2:::.parent_precedes(d$id, d$recruiter_id))
  o <- RDS2:::.rds_order(tm, w, d$id)
  expect_true(RDS2:::.parent_precedes(d$id[o], d$recruiter_id[o]))
})

test_that(".rds_order is invariant to input row order", {
  seq1 <- with(tree, tree$id[RDS2:::.rds_order(c(1, 1, 1, 1, 1),
                RDS2:::.tree_wave(id, recruiter_id), id)])
  s <- tree[c(3, 1, 5, 2, 4), ]
  seq2 <- with(s, s$id[RDS2:::.rds_order(c(1, 1, 1, 1, 1),
                RDS2:::.tree_wave(id, recruiter_id), id)])
  expect_identical(seq1, seq2)
})

# ---- .rds_prepare ---------------------------------------------------------

test_that(".rds_prepare round-trips through restore", {
  p <- RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id, tree$degree, time = seq_along(tree$id))
  expect_equal(p$id[p$restore], as.character(tree$id))
  expect_equal(p$degree[p$restore], tree$degree)
  expect_equal(p$order[p$restore], seq_len(nrow(tree)))
})

test_that(".rds_prepare emits recruitment order", {
  p <- RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id, tree$degree, time = seq_along(tree$id))
  expect_true(RDS2:::.parent_precedes(p$id, p$recruiter_id))
})

test_that(".rds_prepare refuses to substitute wave for a missing time", {
  # Wave is topological depth; time is elapsed recruitment. Silently using the
  # first where the second was meant changes the estimate under an unchanged
  # call, so it is an error where the ordering is actually read ...
  expect_error(RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id,
                                   tree$degree),
               "`time` is required here")
  expect_error(RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id,
                                   tree$degree),
               "Wave is NOT substituted")
  # ... and where it is not (the order-free estimator), no time is CLAIMED:
  # the rows are still sorted topologically, but time_source names no
  # substitute for a time that was never supplied.
  p <- RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id,
                           tree$degree, require_time = FALSE)
  expect_null(p$time_source)
  expect_null(p$time)
  expect_true(RDS2:::.parent_precedes(p$id, p$recruiter_id))

  p2 <- RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id,
                            tree$degree, time = c(5, 6, 7, 8, 9))
  expect_equal(p2$time_source, "supplied")
})

test_that(".rds_prepare classifies outcome type from the DECLARED TYPE only", {
  # numeric is continuous however few distinct values it holds ...
  expect_true(RDS2:::.rds_prepare(c(0, 1, 0, 1, 0), tree$id, tree$recruiter_id,
                                  tree$degree, time = seq_along(tree$id), breaks = 2)$is_continuous)
  expect_true(RDS2:::.rds_prepare(c(1, 2, 3, 4, 5), tree$id, tree$recruiter_id,
                                  tree$degree, time = seq_along(tree$id), breaks = 2)$is_continuous)
  # ... and factor/character is categorical however many
  expect_false(RDS2:::.rds_prepare(factor(c(1, 2, 3, 4, 5)), tree$id,
                                   tree$recruiter_id, tree$degree, time = seq_along(tree$id))$is_continuous)
  expect_false(RDS2:::.rds_prepare(letters[1:5], tree$id, tree$recruiter_id,
                                   tree$degree, time = seq_along(tree$id))$is_continuous)
})

test_that("the outcome type does not depend on the data (subset stability)", {
  # The failure this guards: a 1-7 Likert item reports a mean, but a subset
  # leaving only {5, 7} must NOT silently become "the proportion scoring 7".
  likert <- c(1, 3, 5, 7, 5)
  full <- RDS2:::.rds_prepare(likert, tree$id, tree$recruiter_id, tree$degree, time = seq_along(tree$id),
                              breaks = 2)
  cut_down <- RDS2:::.rds_prepare(likert, tree$id, tree$recruiter_id,
                                  tree$degree, time = seq_along(tree$id), breaks = 2,
                                  subset = likert %in% c(5, 7))
  expect_true(full$is_continuous)
  expect_true(cut_down$is_continuous)
  expect_identical(full$is_continuous, cut_down$is_continuous)
})

test_that(".rds_prepare reports length mismatches naming the offender", {
  expect_error(
    RDS2:::.rds_prepare(tree$outcome, tree$id, tree$recruiter_id,
                        tree$degree[1:3], time = seq_along(tree$id)),
    "degree has 3")
})

# ---- recruitment time against the tree -------------------------------------

test_that("rds_validate_tree accepts a consistent time and stays silent", {
  d <- rdscascade1000
  expect_true(rds_validate_tree(id, recruiter_id, time, data = d))
  expect_silent(rds_validate_tree(id, recruiter_id, time, data = d))
})

test_that("a time column is picked up by convention, like everywhere else", {
  d <- rdscascade1000
  child <- which(d$recruiter_id != "seed")[1]
  d$time[child] <- d$time[match(d$recruiter_id[child], d$id)] - 100
  # Not supplied, but `data` has a `time` column: the same rule rds_estimate()
  # follows, so the check is on the column the estimator would actually use.
  expect_error(rds_validate_tree(id, recruiter_id, data = d),
               "interviewed before the recruiter")
})

test_that("a subject interviewed before their recruiter is named", {
  d <- rdscascade1000
  child <- which(d$recruiter_id != "seed")[1]
  d$time[child] <- d$time[match(d$recruiter_id[child], d$id)] - 100
  expect_error(rds_validate_tree(id, recruiter_id, time, data = d),
               "cannot run backwards")
  expect_error(rds_validate_tree(id, recruiter_id, time, data = d),
               as.character(child))
})

test_that("omitting time skips the check entirely", {
  d <- rdscascade1000
  child <- which(d$recruiter_id != "seed")[1]
  d$time[child] <- d$time[match(d$recruiter_id[child], d$id)] - 100
  d$time <- NULL                       # nothing to resolve, nothing to check
  expect_true(rds_validate_tree(id, recruiter_id, data = d))
})

test_that("a missing time is not an error here -- it is imputable", {
  d <- rdscascade1000
  d$time[c(5, 20)] <- NA
  expect_true(rds_validate_tree(id, recruiter_id, time, data = d))
})

test_that("a mismatched time length is refused", {
  d <- rdscascade1000
  expect_error(rds_validate_tree(id, recruiter_id, time = 1:3, data = d),
               "time has 3 element")
})

test_that("rds_estimate warns rather than silently moving a subject forward", {
  # The repair is legitimate -- the estimator needs a well-defined order -- but
  # it changes the answer, so it may not happen quietly.
  d <- rdscascade1000
  child <- which(d$recruiter_id != "seed")[1]
  d$time[child] <- d$time[match(d$recruiter_id[child], d$id)] - 100
  expect_warning(rds_estimate(hiv, data = d, population_size = 1000),
                 "earlier than the recruiter")
})

test_that("clean times produce no repair warning", {
  expect_silent(RDS2:::.impute_time(rdscascade1000$time, rdscascade1000$id,
                                    rdscascade1000$recruiter_id,
                                    rds_wave(id, recruiter_id,
                                             data = rdscascade1000)))
})

# ---- repair_time() ---------------------------------------------------------

test_that("repair_time is a no-op on a consistent time", {
  d <- rdscascade1000
  tm <- repair_time(time, id, recruiter_id, data = d)
  expect_equal(as.numeric(tm), as.numeric(d$time))
  expect_equal(attr(tm, "n_repaired"), 0L)
  expect_equal(attr(tm, "n_imputed"), 0L)
})

test_that("repair_time moves an inverted subject forward and counts it", {
  d <- rdscascade1000
  child <- which(d$recruiter_id != "seed")[1]
  parent_time <- d$time[match(d$recruiter_id[child], d$id)]
  d$time[child] <- parent_time - 100
  tm <- repair_time(time, id, recruiter_id, data = d)
  expect_gte(attr(tm, "n_repaired"), 1L)
  expect_equal(as.numeric(tm)[child], as.numeric(parent_time))
})

test_that("repair_time fills missing times and counts them separately", {
  d <- rdscascade1000
  d$time[c(5, 20, 33)] <- NA
  tm <- repair_time(time, id, recruiter_id, data = d)
  expect_equal(attr(tm, "n_imputed"), 3L)
  expect_false(anyNA(tm))
})

test_that("repair_time output passes rds_validate_tree", {
  # The point of the function: what it returns is consistent with the tree.
  d <- rdscascade1000
  child <- which(d$recruiter_id != "seed")[1]
  d$time[child] <- d$time[match(d$recruiter_id[child], d$id)] - 100
  d$time[7] <- NA
  d$time <- repair_time(time, id, recruiter_id, data = d)
  expect_true(rds_validate_tree(id, recruiter_id, time, data = d))
})

test_that("repair_time is silent -- the counts are the report", {
  d <- rdscascade1000
  d$time[5] <- NA
  expect_silent(repair_time(time, id, recruiter_id, data = d))
})

test_that("repair_time refuses a mismatched length", {
  expect_error(repair_time(1:3, id, recruiter_id, data = rdscascade1000),
               "time has 3 element")
})

# ---- time must be a temporal type ------------------------------------------
#
# A character time sorts lexicographically ("10" before "2") and a factor
# sorts by level code; both silently reorder the sample, so both are refused
# at every entry point that takes a time.

test_that("character time is refused everywhere", {
  d <- rdscascade1000
  d$time <- as.character(d$time)
  expect_error(rds_estimate(hiv, data = d, population_size = 1000),
               "sort lexicographically")
  expect_error(rds_validate_tree(id, recruiter_id, time, data = d),
               "must be numeric or a date/time")
  expect_error(repair_time(time, id, recruiter_id, data = d),
               "must be numeric or a date/time")
  expect_error(hcg_exact(hiv, data = d, time = time, population_size = 1000),
               "must be numeric or a date/time")
  expect_error(rds_convergence_plot(hiv, data = d, population_size = 1000),
               "must be numeric or a date/time")
})

test_that("factor time is refused, naming the class", {
  d <- rdscascade1000
  d$time <- factor(d$time)
  expect_error(rds_estimate(hiv, data = d, population_size = 1000), "factor")
})

test_that("numeric, integer, Date and POSIXct times all pass", {
  d <- rdscascade1000                     # time ships as a Date
  ref <- rds_estimate(hiv, data = d, population_size = 1000)$estimate
  # The same ordering expressed as numeric, integer, and timestamps.
  tm <- as.numeric(d$time)
  d_num <- d; d_num$time <- tm
  expect_identical(rds_estimate(hiv, data = d_num,
                                population_size = 1000)$estimate, ref)
  d_int <- d; d_int$time <- as.integer(tm)
  expect_identical(rds_estimate(hiv, data = d_int,
                                population_size = 1000)$estimate, ref)
  d_ct <- d; d_ct$time <- as.POSIXct("2020-01-01", tz = "UTC") + tm
  expect_identical(rds_estimate(hiv, data = d_ct,
                                population_size = 1000)$estimate, ref)
})

test_that("the missing-time branch is unaffected (no time, small fraction)", {
  expect_silent(rds_estimate(hiv, data = rdscascade1000["time" != names(rdscascade1000)]))
})

test_that("breaks below 2 is an error, not a silently degenerate binning", {
  d <- rdscascade1000
  # breaks = 0 and -1 used to fall through to factor(x) and fit one group per
  # distinct degree; breaks = 1 fit a single group; breaks = NA surfaced as
  # "missing value where TRUE/FALSE needed" from the short-circuit.
  for (bad in list(0, -1, 1, NA, NA_real_, c(2, 3), "2", NULL, Inf, 2.5)) {
    expect_error(
      suppressWarnings(rds_estimate(degree, data = d, population_size = 1000,
                                    breaks = bad)),
      "must be a single whole number >= 2")
  }
  expect_silent(RDS2:::.check_breaks(2))
  expect_silent(RDS2:::.check_breaks(7L))
})

test_that("breaks is validated even when the outcome is categorical", {
  # It is silently unused there, so an unchecked typo would be reported for
  # one outcome type and ignored for another.
  d <- rdscascade1000
  expect_error(suppressWarnings(rds_estimate(hiv, data = d,
                                             population_size = 1000,
                                             breaks = 0)),
               "must be a single whole number >= 2")
})
