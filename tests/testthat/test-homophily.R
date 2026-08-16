# rds_homophily() and rds_differential_activity().
#
# The three homophily statistics are checked against hand-computed tables
# first, because a mixing statistic that is merely self-consistent across
# refactorings is worth very little -- the risk is a wrong formula, not a
# wrong refactor.

data(rdscascade1000, package = "RDS2")
data(rdscascade5000, package = "RDS2")
data(rdscascade10000, package = "RDS2")
data(rdscascade100k, package = "RDS2")
data(rdscascade_truth, package = "RDS2")

# ---- the statistics, against arithmetic ------------------------------------

test_that("perfect segregation gives assortativity 1", {
  h <- RDS2:::.homophily_stats(diag(c(5, 5)))
  expect_equal(h$assortativity, 1)
  expect_equal(unname(h$coleman), c(1, 1))
})

test_that("proportional mixing gives assortativity 0 and ratio 1", {
  # An outer product IS random mixing, by construction.
  h <- RDS2:::.homophily_stats(outer(c(0.3, 0.7), c(0.3, 0.7)))
  expect_equal(h$assortativity, 0)
  expect_equal(h$ratio, 1)
  expect_equal(unname(h$coleman), c(0, 0))
})

test_that("a hand-computed 2x2 table reproduces all three statistics", {
  # P = [[.4,.1],[.1,.4]];  a = b = (.5,.5);  sum(diag P) = .8
  #   expected      = .5*.5 + .5*.5      = .5
  #   assortativity = (.8 - .5)/(1 - .5) = .6
  #   coleman_k     = (.8 - .5)/(1 - .5) = .6   (P_{k|k} = .4/.5 = .8)
  #   ratio         = .8 / .5            = 1.6
  h <- RDS2:::.homophily_stats(matrix(c(0.4, 0.1, 0.1, 0.4), 2))
  expect_equal(h$assortativity, 0.6)
  expect_equal(unname(h$coleman), c(0.6, 0.6))
  expect_equal(h$ratio, 1.6)
})

test_that("disassortative mixing gives a negative coefficient", {
  h <- RDS2:::.homophily_stats(matrix(c(0.1, 0.4, 0.4, 0.1), 2))
  expect_lt(h$assortativity, 0)
  expect_lt(h$ratio, 1)
})

test_that("assortativity is invariant to the table's scale", {
  tab <- matrix(c(40, 10, 10, 40), 2)
  expect_equal(RDS2:::.homophily_stats(tab)$assortativity,
               RDS2:::.homophily_stats(tab * 1000)$assortativity)
})

test_that("a single group leaves the coefficient undefined rather than 1", {
  h <- RDS2:::.homophily_stats(matrix(7, 1, 1))
  expect_true(is.na(h$assortativity))
})

test_that("an empty table is refused", {
  expect_error(RDS2:::.homophily_stats(matrix(0, 2, 2)), "empty")
})

test_that("a group that recruited nobody gets NA, not a divide-by-zero", {
  h <- RDS2:::.homophily_stats(matrix(c(5, 0, 3, 0), 2))
  expect_true(is.na(h$coleman[2]))
  expect_false(is.na(h$coleman[1]))
})

# ---- on real fits ----------------------------------------------------------

hom_fit <- function(nm) {
  N <- rdscascade_truth$N[rdscascade_truth$dataset == nm][1]
  suppressMessages(rds_estimate(hiv, data = get(nm), time = seq_len(nrow(get(nm))),
                                population_size = N))$fit
}

test_that("homophily tracks the generating parameter across the datasets", {
  # Generating h: 0, 0.45, 0.45, 0.9 for 1000 / 5000 / 10000 / 100k.
  r <- vapply(c("rdscascade1000", "rdscascade5000", "rdscascade10000",
                "rdscascade100k"),
              function(nm) rds_homophily(method = "hcg",
                                        fit = hom_fit(nm))$assortativity,
              numeric(1))
  expect_lt(abs(r[[1]]), 0.08)          # none
  expect_gt(r[[2]], 0.05)               # low
  expect_gt(r[[4]], r[[2]])             # moderate above low
  expect_lt(r[[4]], 0.7)                # still moderate, not extreme
})

test_that("both methods work and agree in sign", {
  f <- hom_fit("rdscascade100k")
  m <- rds_homophily(method = "hcg", fit = f)
  r <- rds_homophily(method = "observed", fit = f)
  expect_s3_class(m, "rds_homophily")
  expect_equal(m$method, "hcg")
  expect_equal(r$method, "observed")
  expect_gt(m$assortativity, 0)
  expect_gt(r$assortativity, 0)
})

test_that("method = hcg works on a small-fraction fit, which has no flow", {
  # The small-fraction branch does not return `flow`; it is rebuilt from
  # theta and the edge totals. That branch is what a large population selects
  # automatically, so refusing would make the population quantity unavailable
  # on most real fits.
  f <- hom_fit("rdscascade100k")
  expect_equal(f$estimation_mode, "small_fraction")
  expect_null(f$flow)
  expect_silent(rds_homophily(method = "hcg", fit = f))
})

test_that("the rebuilt flow is symmetric with the right row sums", {
  f <- hom_fit("rdscascade100k")
  fl <- RDS2:::.fit_flow(f)
  expect_lt(max(abs(fl - t(fl))), 1e-12)
  edge_totals <- as.numeric(f$y_hat) * as.numeric(f$mean_degree)
  expect_equal(unname(rowSums(fl)), edge_totals)
  expect_equal(rownames(fl), names(f$y_hat))
})

test_that("a fit with neither flow nor theta is refused", {
  expect_error(rds_homophily(method = "hcg", fit = list(y_hat = c(a = 1))),
               "neither `flow`")
})

test_that("print shows the headline number and which table it read", {
  out <- paste(capture.output(print(
    rds_homophily(method = "hcg", fit = hom_fit("rdscascade100k")))),
    collapse = " ")
  expect_true(grepl("assortativity", out))
  expect_true(grepl("fitted population flow", out))
})

# ---- the new column interface ----------------------------------------------

test_that("the default is observed and needs no fit, degree, time or N", {
  h <- rds_homophily(hiv, data = rdscascade10000)
  expect_equal(h$method, "observed")
  expect_s3_class(h, "rds_homophily")
})

test_that("observed off the columns equals the fitted transition_counts", {
  # This is why the observed method needs no fit: it was never a model
  # quantity, only a crosstab of the tree.
  f <- hom_fit("rdscascade10000")
  expect_equal(rds_homophily(hiv, data = rdscascade10000)$table,
               rds_homophily(method = "observed", fit = f)$table,
               ignore_attr = TRUE)
})

test_that("fit = est and fit = est$fit are the same call", {
  est <- suppressMessages(rds_estimate(hiv, data = rdscascade10000,
                                       population_size = 10000))
  expect_equal(rds_homophily(method = "hcg", fit = est),
               rds_homophily(method = "hcg", fit = est$fit))
})

test_that("method = \"ss\" is refused, since SS models degree not mixing", {
  expect_error(rds_homophily(hiv, data = rdscascade10000, method = "ss"),
               "should be one of")
})

test_that("the missing-outcome level never reaches the mixing table", {
  # `diagnosed` is NA for the 212 HIV-negative subjects. Those subjects are a
  # real group while fitting -- that is what holds the tree together -- but
  # `~~~excluded~~~` must not surface as a group in the output.
  d <- rdscascade10000
  expect_true(anyNA(d$diagnosed))
  obs <- rds_homophily(diagnosed, data = d)
  hcg <- rds_homophily(diagnosed, data = d, method = "hcg",
                       population_size = 10000)
  for (h in list(obs, hcg)) {
    expect_false(any(grepl("excluded", rownames(h$table))))
    expect_false(any(grepl("excluded", colnames(h$table))))
    expect_false(any(grepl("excluded", names(h$coleman))))
    expect_equal(nrow(h$table), 2L)
  }
})

test_that(".drop_excluded_table removes the row and the column", {
  tab <- matrix(1:9, 3, 3,
                dimnames = list(c("a", "b", RDS2:::.rds_excluded),
                                c("a", "b", RDS2:::.rds_excluded)))
  got <- RDS2:::.drop_excluded_table(tab)
  expect_equal(dim(got), c(2L, 2L))
  expect_equal(rownames(got), c("a", "b"))
  expect_identical(RDS2:::.drop_excluded_table(tab[1:2, 1:2]), tab[1:2, 1:2])
})

# ---- differential activity -------------------------------------------------

test_that("observed group means are the plain sample means", {
  d <- data.frame(degree = c(2, 4, 6, 8), g = c("a", "a", "b", "b"),
                  stringsAsFactors = FALSE)
  da <- rds_differential_activity(degree, g, data = d)
  expect_equal(unname(da$mean_degree), c(3, 7))
  expect_equal(unname(da$ratio_to_overall), c(3 / 5, 7 / 5))
  expect_equal(unname(da$pairwise["a", "b"]), 3 / 7)
  expect_equal(unname(diag(da$pairwise)), c(1, 1))
})

test_that("every group is reported, not just the top two", {
  # RDS reduces the outcome to its two most common levels and returns one
  # ratio; a five-state cascade would come back as a single number about two
  # of the states.
  da <- rds_differential_activity(degree, cascade, data = rdscascade10000)
  expect_equal(da$n_groups, 5L)
  expect_equal(dim(da$pairwise), c(5L, 5L))
})

test_that("the observed ordering matches the generating gradient", {
  da <- rds_differential_activity(degree, cascade, data = rdscascade10000)
  md <- da$mean_degree
  # undiagnosed best-connected, suppressed least, among HIV+
  expect_equal(names(which.max(md[-1])), "HIV+ undiagnosed")
  expect_equal(names(which.min(md[-1])), "HIV+ on ART, suppressed")
  expect_lt(md[["HIV-"]], min(md[-1]))     # every HIV+ state above HIV-
})

test_that("the model bases correct the sample's size bias downward", {
  obs <- rds_differential_activity(degree, hiv,
                                   data = rdscascade10000)
  hcg <- rds_differential_activity(degree, hiv,
                                   data = rdscascade10000, method = "hcg",
                                   population_size = 10000)
  # RDS samples proportional to degree, so the raw sample mean degree is
  # biased upward; the model-based population mean must be below it.
  expect_true(all(hcg$mean_degree < obs$mean_degree))
  expect_equal(hcg$method, "hcg")
  expect_length(hcg$mean_degree, 2L)
})

test_that("the ss basis works and needs a population size and the tree", {
  # method = "ss" now conditions the degree fit on the seeds, so it needs
  # the tree columns to know which rows those are.
  ss <- rds_differential_activity(degree, hiv, id = id,
                                  recruiter_id = recruiter_id,
                                  data = rdscascade10000,
                                  method = "ss", population_size = 10000)
  expect_equal(ss$method, "ss")
  expect_length(ss$mean_degree, 2L)
  expect_true(all(ss$mean_degree > 0))
  expect_error(rds_differential_activity(degree, hiv, id = id,
                                         recruiter_id = recruiter_id,
                                         data = rdscascade10000,
                                         method = "ss"),
               "needs a `population_size`")
  expect_error(rds_differential_activity(degree, hiv,
                                         data = rdscascade10000,
                                         method = "ss",
                                         population_size = 10000),
               "needs `id` and `recruiter_id`")
})

test_that("the excluded level never reaches the reported groups", {
  d <- rdscascade10000
  d$cascade[1:40] <- NA
  da <- suppressMessages(rds_differential_activity(
    degree, cascade, data = d, method = "hcg", population_size = 10000))
  expect_false(RDS2:::.rds_excluded %in% names(da$mean_degree))
})

test_that("mismatched lengths are refused", {
  expect_error(rds_differential_activity(c(1, 2, 3), c("a", "b")),
               "degree has 3 element")
})

test_that("print labels which basis produced the numbers", {
  out <- paste(capture.output(print(rds_differential_activity(
    degree, factor(hiv), data = rdscascade1000))), collapse = " ")
  expect_true(grepl("size-biased", out))
})

# ---- lambda2 and the design-effect floor -----------------------------------

test_that("lambda2 is exactly the assortativity for two groups", {
  # On a symmetric flow the row and column shares coincide, and Newman's r is
  # then precisely the second eigenvalue of the transition matrix.
  h <- rds_homophily(method = "hcg", fit = hom_fit("rdscascade10000"))
  expect_equal(h$lambda2, h$assortativity)
})

test_that("deff_lower is (1+lambda)/(1-lambda)", {
  h <- rds_homophily(hiv, data = rdscascade10000)
  expect_equal(h$deff_lower, (1 + h$lambda2) / (1 - h$lambda2))
})

test_that("deff_lower stays below the bootstrap design effect", {
  # The claim the name makes. It counts chain mixing only, so anything the
  # weights or the tree add can push the bootstrap up but never down.
  est <- suppressMessages(rds_estimate(hiv, data = rdscascade10000,
                                       population_size = 10000))
  h <- rds_homophily(method = "hcg", fit = est)
  set.seed(11)
  b <- suppressMessages(hcg_bootstrap(est, n_samples = 120))
  expect_lt(h$deff_lower, b$deff[[1]])
  expect_gt(h$deff_lower, 1)              # assortative here, so above 1
})

test_that("deff_lower tracks homophily across the datasets", {
  r <- vapply(c("rdscascade1000", "rdscascade100k"),
              function(nm) rds_homophily(method = "hcg",
                                         fit = hom_fit(nm))$deff_lower,
              numeric(1))
  expect_lt(r[[1]], r[[2]])               # none < moderate homophily
})

test_that("lambda2 works for more than two groups", {
  # With m > 2 it is the slowest-mixing direction rather than an average, so it
  # is not the assortativity any more -- but it must still be a real number in
  # [0, 1) on a well-mixed chain.
  h <- rds_homophily(cascade, data = rdscascade10000)
  expect_gt(h$n_groups, 2L)
  expect_true(is.finite(h$lambda2))
  expect_gte(h$lambda2, 0)
  expect_lt(h$lambda2, 1)
  expect_false(isTRUE(all.equal(h$lambda2, h$assortativity)))
})

test_that("a reducible chain gives an infinite floor, not a divide-by-zero", {
  # Nobody ever crosses groups: the chain never mixes and no amount of sample
  # buys independent information about the split.
  tab <- matrix(c(5, 0, 0, 7), 2, dimnames = list(c("a", "b"), c("a", "b")))
  expect_equal(RDS2:::.chain_lambda(tab), 1)
  expect_equal(RDS2:::.deff_from_lambda(1), Inf)
  expect_equal(RDS2:::.homophily_stats(tab)$deff_lower, Inf)
})

test_that("disassortative mixing is reported below 1 rather than clamped", {
  # Recruitment crossing groups MORE than chance genuinely deflates the
  # variance of a chain mean; hiding that behind a floor of 1 would be a lie.
  tab <- matrix(c(1, 9, 9, 1), 2, dimnames = list(c("a", "b"), c("a", "b")))
  h <- RDS2:::.homophily_stats(tab)
  expect_lt(h$lambda2, 0)
  expect_lt(h$deff_lower, 1)
})

test_that("a group that recruited nobody is dropped from lambda2, not fatal", {
  tab <- matrix(c(5, 3, 0, 4, 6, 0, 1, 2, 0), 3,
                dimnames = list(c("a", "b", "c"), c("a", "b", "c")))
  expect_true(is.finite(RDS2:::.chain_lambda(tab)))
})

test_that("one group leaves lambda2 and deff_lower as NA", {
  tab <- matrix(7, 1, 1, dimnames = list("a", "a"))
  h <- RDS2:::.homophily_stats(tab)
  expect_true(is.na(h$lambda2))
  expect_true(is.na(h$deff_lower))
})
