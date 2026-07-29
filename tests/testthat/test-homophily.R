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
  suppressMessages(rds_estimate(factor(hiv), data = get(nm), time = seq_len(nrow(get(nm))),
                                population_size = N))$fit
}

test_that("homophily tracks the generating parameter across the datasets", {
  # Generating h: 0, 0.45, 0.45, 0.9 for 1000 / 5000 / 10000 / 100k.
  r <- vapply(c("rdscascade1000", "rdscascade5000", "rdscascade10000",
                "rdscascade100k"),
              function(nm) rds_homophily(hom_fit(nm))$assortativity, numeric(1))
  expect_lt(abs(r[[1]]), 0.08)          # none
  expect_gt(r[[2]], 0.05)               # low
  expect_gt(r[[4]], r[[2]])             # moderate above low
  expect_lt(r[[4]], 0.7)                # still moderate, not extreme
})

test_that("both bases work and agree in sign", {
  f <- hom_fit("rdscascade100k")
  m <- rds_homophily(f, "model")
  r <- rds_homophily(f, "recruitment")
  expect_s3_class(m, "rds_homophily")
  expect_equal(m$basis, "model")
  expect_equal(r$basis, "recruitment")
  expect_gt(m$assortativity, 0)
  expect_gt(r$assortativity, 0)
})

test_that("the model basis works on a small-fraction fit, which has no flow", {
  # The small-fraction branch does not return `flow`; it is rebuilt from
  # theta and the edge totals. That branch is what a large population selects
  # automatically, so refusing would make the default basis unavailable on
  # most real fits.
  f <- hom_fit("rdscascade100k")
  expect_equal(f$estimation_mode, "small_fraction")
  expect_null(f$flow)
  expect_silent(rds_homophily(f))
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
  expect_error(rds_homophily(list(y_hat = c(a = 1))), "neither `flow`")
})

test_that("print shows the headline number and the basis", {
  out <- paste(capture.output(print(rds_homophily(hom_fit("rdscascade100k")))),
               collapse = " ")
  expect_true(grepl("assortativity", out))
  expect_true(grepl("model basis", out))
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
  obs <- rds_differential_activity(degree, factor(hiv),
                                   data = rdscascade10000)
  hcg <- rds_differential_activity(degree, factor(hiv),
                                   data = rdscascade10000, method = "hcg",
                                   population_size = 10000)
  # RDS samples proportional to degree, so the raw sample mean degree is
  # biased upward; the model-based population mean must be below it.
  expect_true(all(hcg$mean_degree < obs$mean_degree))
  expect_equal(hcg$method, "hcg")
  expect_length(hcg$mean_degree, 2L)
})

test_that("the ss basis works and needs a population size", {
  ss <- rds_differential_activity(degree, factor(hiv), data = rdscascade10000,
                                  method = "ss", population_size = 10000)
  expect_equal(ss$method, "ss")
  expect_length(ss$mean_degree, 2L)
  expect_true(all(ss$mean_degree > 0))
  expect_error(rds_differential_activity(degree, factor(hiv),
                                         data = rdscascade10000,
                                         method = "ss"),
               "needs a `population_size`")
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
