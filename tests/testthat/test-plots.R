# The plots. A ggplot object is lazy -- it can be built successfully and fail
# only when drawn -- so every test here forces a render with ggplot_build()
# rather than settling for the object's class.

data(rdscascade5000, package = "RDS2")
data(rdscascade1000, package = "RDS2")
data(rdscascade10000, package = "RDS2")

renders <- function(p) {
  expect_s3_class(p, "ggplot")
  expect_silent(invisible(ggplot2::ggplot_build(p)))
  invisible(TRUE)
}

# ---- the tree layout -------------------------------------------------------

test_that("the layout places every subject exactly once, with no overlaps", {
  lay <- RDS2:::.tree_layout(rdscascade5000$id, rdscascade5000$recruiter_id)
  expect_equal(nrow(lay), nrow(rdscascade5000))
  expect_false(anyNA(lay$x))
  expect_equal(sum(duplicated(lay[, c("x", "y")])), 0L)
})

test_that("children are drawn strictly below their recruiter", {
  lay <- RDS2:::.tree_layout(rdscascade5000$id, rdscascade5000$recruiter_id)
  has <- !is.na(lay$parent)
  expect_true(all(lay$y[has] < lay$y[lay$parent[has]]))
})

test_that("internal nodes are centred over their children", {
  # A three-node star: root with two leaves at x = 1 and 2, so root at 1.5.
  id <- c("r", "a", "b"); rid <- c("seed", "r", "r")
  lay <- RDS2:::.tree_layout(id, rid)
  expect_equal(lay$x[1], mean(lay$x[2:3]))
  expect_equal(lay$y, c(0, -1, -1))
})

test_that("separate seeds get separate subtrees that do not collide", {
  id <- as.character(1:6)
  rid <- c("seed", "1", "1", "seed", "4", "4")
  lay <- RDS2:::.tree_layout(id, rid)
  expect_equal(length(unique(lay$subtree)), 2L)
  expect_equal(sum(duplicated(lay[, c("x", "y")])), 0L)
  # Separated in x or in y -- which one depends on whether the packer wrapped
  # them onto separate rows, and that is its business, not the contract.
  bb <- function(k) c(range(lay$x[lay$subtree == k]),
                      range(lay$y[lay$subtree == k]))
  a <- bb(1); b <- bb(2)
  disjoint_x <- a[2] < b[1] || b[2] < a[1]
  disjoint_y <- a[4] < b[3] || b[4] < a[3]
  expect_true(disjoint_x || disjoint_y)
})

test_that("many seeds wrap into rows rather than one long strip", {
  # 12 seeds, each with 4 recruits: one row would be ~48 wide and 2 tall.
  id <- as.character(1:60)
  rid <- c(rep("seed", 12), rep(as.character(1:12), each = 4))
  lay <- RDS2:::.tree_layout(id, rid)
  expect_gt(length(unique(lay$y[lay$depth == 0])), 1L)   # more than one row
  aspect <- diff(range(lay$x)) / diff(range(lay$y))
  expect_lt(aspect, 8)                                    # not a strip
})

test_that("a single chain lays out as a column", {
  id <- as.character(1:5)
  lay <- RDS2:::.tree_layout(id, c("seed", as.character(1:4)))
  expect_equal(lay$y, -(0:4))
  expect_equal(length(unique(lay$x)), 1L)
})

# ---- the radial layout -----------------------------------------------------

test_that("the radial layout puts every subject at radius equal to its wave", {
  lay <- RDS2:::.radial_layout(rdscascade5000$id, rdscascade5000$recruiter_id)
  expect_equal(nrow(lay), nrow(rdscascade5000))
  seeds <- which(is.na(lay$parent))
  sx <- lay$x[seeds][order(lay$subtree[seeds])]
  sy <- lay$y[seeds][order(lay$subtree[seeds])]
  r <- sqrt((lay$x - sx[lay$subtree])^2 + (lay$y - sy[lay$subtree])^2)
  expect_equal(r, as.numeric(lay$depth))
})

test_that("the radial layout places every subject exactly once", {
  lay <- RDS2:::.radial_layout(rdscascade5000$id, rdscascade5000$recruiter_id)
  expect_false(anyNA(lay$x) || anyNA(lay$y))
  expect_equal(sum(duplicated(lay[, c("x", "y")])), 0L)
})

test_that("the radial layout does not touch the RNG", {
  # The layout is deterministic by construction; this pins that no RNG draw
  # sneaks in, so it also cannot perturb a caller's seeded stream.
  set.seed(20260825)
  before <- .Random.seed
  invisible(RDS2:::.radial_layout(rdscascade5000$id,
                                  rdscascade5000$recruiter_id))
  expect_identical(.Random.seed, before)
})

test_that("radial subtrees do not collide", {
  id <- as.character(1:6)
  rid <- c("seed", "1", "1", "seed", "4", "4")
  lay <- RDS2:::.radial_layout(id, rid)
  expect_equal(length(unique(lay$subtree)), 2L)
  bb <- function(k) c(range(lay$x[lay$subtree == k]),
                      range(lay$y[lay$subtree == k]))
  a <- bb(1); b <- bb(2)
  disjoint_x <- a[2] < b[1] || b[2] < a[1]
  disjoint_y <- a[4] < b[3] || b[4] < a[3]
  expect_true(disjoint_x || disjoint_y)
})

test_that("the radial packing comes out roughly square", {
  # The wrap width is chosen by search; the analytic sqrt(area) target packed
  # rdscascade10000 at 2.4:1 tall. Bound is loose: squareness is best effort,
  # the contract is only that no dimension dominates.
  for (d in list(rdscascade5000, rdscascade10000)) {
    lay <- RDS2:::.radial_layout(d$id, d$recruiter_id)
    W <- diff(range(lay$x))
    H <- diff(range(lay$y))
    expect_lt(max(W, H) / min(W, H), 2)
  }
})

test_that("a single chain radiates as a ray from its seed", {
  lay <- RDS2:::.radial_layout(as.character(1:5),
                               c("seed", as.character(1:4)))
  expect_equal(length(unique(lay$y)), 1L)
  expect_equal(sort(lay$x - min(lay$x)), as.numeric(0:4))
})

# ---- rds_tree_plot ---------------------------------------------------------

test_that("the tree plot renders, bare and with aesthetics", {
  renders(rds_tree_plot(id, recruiter_id, data = rdscascade5000))
  renders(rds_tree_plot(id, recruiter_id, color = cascade, size = degree,
                        data = rdscascade5000))
  renders(rds_tree_plot(id, recruiter_id, color = hiv,
                        data = rdscascade5000))
})

test_that("the tree plot works on raw vectors with no data", {
  renders(rds_tree_plot(rdscascade1000$id, rdscascade1000$recruiter_id))
})

test_that("the tree plot renders under both explicit layouts", {
  # The bare calls above already exercise the default; these pin each layout
  # by name so a change of default cannot silently drop coverage of either.
  renders(rds_tree_plot(id, recruiter_id, color = cascade, size = degree,
                        data = rdscascade5000, layout = "radial"))
  renders(rds_tree_plot(id, recruiter_id, color = cascade, size = degree,
                        data = rdscascade5000, layout = "tree"))
})

test_that("an unknown layout is rejected", {
  expect_error(rds_tree_plot(id, recruiter_id, data = rdscascade5000,
                             layout = "spiral"),
               "'arg' should be one of")
})

test_that("the tree plot validates the tree", {
  d <- rdscascade5000
  d$id[3] <- d$id[2]
  expect_error(rds_tree_plot(id, recruiter_id, data = d), "not unique")
})

test_that("aesthetic labels come from the expression as written", {
  q <- function(e) rlang::new_quosure(e, environment())
  expect_equal(RDS2:::.arg_label(q(quote(cascade))), "cascade")
  expect_equal(RDS2:::.arg_label(q(quote(factor(hiv)))), "factor(hiv)")
  expect_null(RDS2:::.arg_label(NULL))
  expect_null(RDS2:::.arg_label(q(quote(NULL))))
  # rlang::as_label() strips the `.data` pronoun, so a legend reads "hiv"
  # rather than ".data$hiv". That is why the label goes through as_label()
  # instead of deparse(), which would print the plumbing into the plot.
  expect_equal(RDS2:::.arg_label(q(quote(.data$hiv))), "hiv")
  expect_equal(RDS2:::.arg_label(q(quote(.data[["hiv"]]))), "hiv")
  # `.env$` is not stripped -- it names a caller variable, not a column.
  expect_equal(RDS2:::.arg_label(q(quote(.env$x))), ".env$x")
})

# ---- the prefix sweep ------------------------------------------------------

test_that("the sweep returns one row per level per evaluation point", {
  d <- rdscascade1000
  sw <- RDS2:::.prefix_sweep(d$hiv, d$id, d$recruiter_id, d$degree,
                             d$time, 1000, RDS2:::.sweep_estimator("vh"),
                             n_eval_points = 10)
  expect_true(all(c("n", "level", "value") %in% names(sw)))
  expect_setequal(unique(sw$level), c("Negative", "Positive"))
  expect_lte(length(unique(sw$n)), 10L)
  expect_equal(max(sw$n), nrow(d))
})

test_that("every prefix of the ordered sample is itself a valid forest", {
  # This is what makes the sweep well defined: a subject's recruiter always
  # sorts earlier, so the prefix never references a subject outside it.
  d <- rdscascade1000
  ord <- RDS2:::.rds_order(d$time, RDS2:::.tree_wave(d$id, d$recruiter_id),
                           d$id)
  for (k in c(10, 50, 200, nrow(d))) {
    i <- ord[seq_len(k)]
    expect_true(RDS2:::.parent_precedes(d$id[i], d$recruiter_id[i]),
                info = paste("k =", k))
  }
})

test_that("the final sweep point equals the full-sample estimate", {
  d <- rdscascade1000
  sw <- RDS2:::.prefix_sweep(d$hiv, d$id, d$recruiter_id, d$degree,
                             d$time, 1000, RDS2:::.sweep_estimator("hcg"),
                             n_eval_points = 3)
  full <- suppressMessages(rds_estimate(hiv, data = d, time = time,
                                        population_size = 1000))$estimate
  last <- sw[sw$n == max(sw$n), ]
  expect_equal(last$value[last$level == "Positive"],
               unname(full[["Positive"]]))
})

test_that("a custom est_fun is accepted", {
  d <- rdscascade1000
  fn <- function(outcome, id, recruiter_id, degree, time, population_size) {
    c(mean_degree = mean(degree))
  }
  sw <- RDS2:::.prefix_sweep(d$hiv, d$id, d$recruiter_id, d$degree,
                             d$time, 1000, fn, n_eval_points = 5)
  expect_setequal(unique(sw$level), "mean_degree")
})

test_that("a two-level outcome drops its complement rather than mirroring it", {
  sw <- data.frame(n = c(1, 1, 2, 2), level = c("0", "1", "0", "1"),
                   value = c(0.7, 0.3, 0.6, 0.4), stringsAsFactors = FALSE)
  got <- RDS2:::.drop_complement(sw)
  expect_equal(nrow(got), 2L)
  expect_equal(unique(got$level), "1")
  expect_equal(attr(got, "single_label"), "Estimate (1)")
})

test_that("three or more levels are kept whole", {
  sw <- data.frame(n = rep(1, 3), level = c("a", "b", "c"), value = 1:3 / 6,
                   stringsAsFactors = FALSE)
  expect_equal(nrow(RDS2:::.drop_complement(sw)), 3L)
})

# ---- convergence and bottleneck --------------------------------------------

test_that("the convergence plot renders for both estimators", {
  renders(rds_convergence_plot(hiv, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                               population_size = 5000, est_fun = "vh"))
  renders(rds_convergence_plot(hiv, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                               population_size = 5000, est_fun = "hcg",
                               n_eval_points = 5))
})

test_that("a multi-level outcome facets, a binary one does not", {
  p_many <- rds_convergence_plot(cascade, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                                 population_size = 5000, est_fun = "vh")
  p_two <- rds_convergence_plot(hiv, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                                population_size = 5000, est_fun = "vh")
  renders(p_many); renders(p_two)
  expect_s3_class(p_many$facet, "FacetWrap")
  expect_s3_class(p_two$facet, "FacetNull")
})

test_that("a continuous outcome renders", {
  renders(rds_convergence_plot(age, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                               population_size = 5000, est_fun = "vh"))
})

test_that("the bottleneck plot renders and colours by seed", {
  p <- suppressMessages(rds_bottleneck_plot(
    hiv, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)), population_size = 5000,
    est_fun = "vh"))
  renders(p)
  expect_true("colour" %in% names(p$mapping))
})

test_that("both plots require time rather than falling back to wave", {
  d <- rdscascade5000
  expect_error(rds_convergence_plot(d$hiv, id = d$id,
                                    recruiter_id = d$recruiter_id,
                                    degree = d$degree),
               "requires `time`")
  expect_error(rds_bottleneck_plot(d$hiv, id = d$id,
                                   recruiter_id = d$recruiter_id,
                                   degree = d$degree),
               "requires `time`")
})

test_that("the bottleneck plot refuses when no chain is long enough", {
  expect_error(
    suppressMessages(rds_bottleneck_plot(hiv, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                                         population_size = 5000,
                                         est_fun = "vh", min_chain = 10000)),
    "no chain has at least")
})

test_that("short chains are dropped with a message naming how many", {
  expect_message(rds_bottleneck_plot(hiv, data = rdscascade5000, time = seq_len(nrow(rdscascade5000)),
                                     population_size = 5000, est_fun = "vh",
                                     min_chain = 60),
                 "seed\\(s\\) dropped")
})

# ---- rds_recruitment_plot --------------------------------------------------

test_that("rds_recruitment_plot renders four panels", {
  p <- rds_recruitment_plot(id, recruiter_id, degree, data = rdscascade5000)
  renders(p)
  built <- ggplot2::ggplot_build(p)
  expect_equal(length(unique(built$data[[1]]$PANEL)), 4L)
})

test_that("the by-wave panels use integer wave labels, not a continuous axis", {
  # A continuous axis would put breaks at 2.5 waves, and the wave axis on the
  # "recruits per subject" panel reads as a recruit count if it is not
  # obviously discrete.
  p <- rds_recruitment_plot(id, recruiter_id, degree, data = rdswest)
  built <- ggplot2::ggplot_build(p)
  labs <- built$layout$panel_params[[1]]$x$get_labels()
  labs <- labs[!is.na(labs)]
  expect_true(all(grepl("^[0-9]+$", labs)))
  waves <- rds_wave(id, recruiter_id, data = rdswest)
  expect_setequal(as.integer(labs), sort(unique(waves)))
})

test_that("the last panel is labelled by seed id, largest chain first", {
  p <- rds_recruitment_plot(id, recruiter_id, degree, data = rdswest)
  built <- ggplot2::ggplot_build(p)
  labs <- built$layout$panel_params[[4]]$x$get_labels()
  labs <- labs[!is.na(labs)]
  chain <- sort(table(rds_seed_id(id, recruiter_id, data = rdswest)),
                decreasing = TRUE)
  expect_equal(labs, names(chain))
})

test_that("no panel claims more recruits than the coupon limit allows", {
  # The "mean recruits per subject" panel is y, not x -- the misreading this
  # discrete axis is meant to prevent.
  p <- rds_recruitment_plot(id, recruiter_id, degree, data = rdswest)
  d <- ggplot2::ggplot_build(p)$data[[1]]
  expect_lte(max(d$y[d$PANEL == 3]), 3)
})

test_that("rds_recruitment_plot takes raw vectors and validates the tree", {
  d <- rdscascade1000
  expect_s3_class(rds_recruitment_plot(d$id, d$recruiter_id, d$degree),
                  "ggplot")
  bad <- d; bad$id[3] <- bad$id[2]
  expect_error(rds_recruitment_plot(id, recruiter_id, degree, data = bad),
               "not unique")
})
