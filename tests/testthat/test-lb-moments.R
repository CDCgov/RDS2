# T-LB6: pair enumeration and the symmetrized pair correlation, on forests
# small enough to check by hand. LB_MIGRATION_PLAN.md section 5a;
# equations (E1)-(E3) of studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md.

# The toy forest, drawn:
#
#   1                     par:  1 -> NA (seed)
#   |- 2                        2 -> 1     5 -> 2
#   |  |- 4                     3 -> 1     6 -> 3
#   |  |  `- 7                  4 -> 2     7 -> 4
#   |  `- 5
#   `- 3
#      `- 6
toy <- data.frame(
  id           = 1:7,
  recruiter_id = c(0L, 1L, 1L, 2L, 2L, 3L, 4L)
)

test_that("T-LB6 pair sets are enumerated exactly, off the right ancestor", {
  ps <- RDS2:::.lb_pair_sets(toy$id, toy$recruiter_id)

  # grandparent (i, par^2(i)): 4->1, 5->1, 6->1, 7->2
  expect_equal(nrow(ps$grandparent), 4L)
  expect_equal(ps$grandparent[, c("i", "j")],
               cbind(i = c(4L, 5L, 6L, 7L), j = c(1L, 1L, 1L, 2L)))
  # `via` is the intermediate node
  expect_equal(unname(ps$grandparent[, "via"]), c(2L, 2L, 3L, 4L))

  # siblings: {2,3} off parent 1, {4,5} off parent 2. 6 and 7 are only
  # children and contribute nothing.
  expect_equal(nrow(ps$sibling), 2L)
  expect_equal(ps$sibling[, c("i", "j")],
               cbind(i = c(2L, 4L), j = c(3L, 5L)))
  # enumerated off ONE shared parent, and it is the right one
  expect_equal(unname(ps$sibling[, "via"]), c(2L, 4L))

  # great-grandparent: only 7 has three ancestors (7 -> 4 -> 2 -> 1)
  expect_equal(nrow(ps$ggp), 1L)
  expect_equal(unname(ps$ggp[1, c("i", "j")]), c(7L, 1L))

  # avuncular (i, u): u shares i's GRANDPARENT but is not i's parent.
  #   4 -> 3, 5 -> 3 (grandparent 1, uncle 3);  6 -> 2 (grandparent 1);
  #   7 -> 5 (grandparent 2, uncle 5)
  expect_equal(nrow(ps$avuncular), 4L)
  expect_equal(ps$avuncular[, c("i", "j")],
               cbind(i = c(4L, 5L, 6L, 7L), j = c(3L, 3L, 2L, 5L)))
  # enumerated off the grandparent
  expect_equal(unname(ps$avuncular[, "via"]), c(1L, 1L, 1L, 2L))
})

test_that("seeds enter no pair set as the junior endpoint", {
  ps <- RDS2:::.lb_pair_sets(toy$id, toy$recruiter_id)
  # subject 1 is the only seed; it is never an `i`
  for (nm in names(ps)) {
    if (!is.null(ps[[nm]])) expect_false(1L %in% ps[[nm]][, "i"])
  }
  # two seeds are not each other's siblings: give the forest a second seed
  two <- data.frame(id = 1:8, recruiter_id = c(0L, 0L, 1L, 1L, 2L, 2L, 3L, 5L))
  ps2 <- RDS2:::.lb_pair_sets(two$id, two$recruiter_id)
  sib <- ps2$sibling
  expect_false(any(sib[, "i"] == 1L & sib[, "j"] == 2L))
})

test_that("T-LB6 (E1) matches a hand-computed value and honours its floor", {
  # 12 pairs, hand-built so every quantity in (E1) is checkable.
  #   y over endpoints: i-side and j-side listed explicitly below.
  y <- c(1, 1, 0, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0)
  pr <- cbind(i = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L),
              j = c(2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 13L))
  ends <- c(y[pr[, "i"]], y[pr[, "j"]])
  mbar <- mean(ends)
  want <- (mean(y[pr[, "i"]] * y[pr[, "j"]]) - mbar^2) / (mbar * (1 - mbar))
  expect_equal(RDS2:::.lb_rho(y, pr), want)

  # the 10-pair floor: 9 pairs is NA, 10 is not
  expect_true(is.na(RDS2:::.lb_rho(y, pr[1:9, , drop = FALSE])))
  expect_false(is.na(RDS2:::.lb_rho(y, pr[1:10, , drop = FALSE])))
  expect_true(is.na(RDS2:::.lb_rho(y, NULL)))

  # a degenerate endpoint mean is NA, not an Inf or a divide-by-zero
  expect_true(is.na(RDS2:::.lb_rho(rep(1, 20), pr)))
  expect_true(is.na(RDS2:::.lb_rho(rep(0, 20), pr)))
})

test_that("(E2) is the count-weighted average of the constituent sets", {
  set.seed(707)
  n <- 300L
  id <- seq_len(n)
  rec <- integer(n); rec[1:10] <- 0L
  for (i in 11:n) rec[i] <- sample.int(i - 1L, 1L)
  y <- as.numeric(runif(n) < 0.4)
  ps <- RDS2:::.lb_pair_sets(id, rec)

  r_gp <- RDS2:::.lb_rho(y, ps$grandparent)
  r_sib <- RDS2:::.lb_rho(y, ps$sibling)
  n_gp <- nrow(ps$grandparent); n_sib <- nrow(ps$sibling)
  expect_gte(n_gp, 10L); expect_gte(n_sib, 10L)   # precondition
  want <- (r_gp * n_gp + r_sib * n_sib) / (n_gp + n_sib)
  expect_equal(RDS2:::.lb_rho_pooled(y, list(ps$grandparent, ps$sibling)), want)

  # a set below the floor is DROPPED from both numerator and denominator,
  # not counted with weight zero
  small <- ps$sibling[1:5, , drop = FALSE]
  expect_equal(RDS2:::.lb_rho_pooled(y, list(ps$grandparent, small)), r_gp)
  expect_true(is.na(RDS2:::.lb_rho_pooled(y, list(small))))
})

test_that("(E3) excess and the live set are computed against the (M7) chain", {
  set.seed(808)
  n <- 400L
  id <- seq_len(n)
  rec <- integer(n); rec[1:12] <- 0L
  for (i in 13:n) rec[i] <- sample.int(i - 1L, 1L)
  lv <- c("a", "b")
  oc <- sample(lv, n, TRUE)
  d <- data.frame(id = id, recruiter_id = rec, outcome = oc,
                  stringsAsFactors = FALSE)
  th <- matrix(c(0.7, 0.3, 0.4, 0.6), 2, 2, byrow = TRUE)
  mu <- RDS2:::.lb_stationary(th)

  mom <- RDS2:::.lb_moments(d, lv, th, mu)
  chain <- RDS2:::.lb_chain_acf(c(0, 0), 0.5, th, mu)$acf
  expect_equal(mom$chain2, chain[1, ])
  expect_equal(mom$chain3, chain[2, ])
  expect_equal(mom$e2, mom$rho2 - mom$chain2)
  expect_equal(mom$e3, mom$rho3 - mom$chain3)
  expect_equal(mom$live, which(is.finite(mom$e2) & mom$e2 > 0))

  # the live set is a normal output: a group with no excess is simply not in
  # it, and that is not an error condition
  expect_true(all(mom$e2[mom$live] > 0))
})

test_that("A-LB2 pathological forests degrade to NA, not to a crash", {
  # star: one seed, all direct recruits -- no grandparents, no siblings-of-
  # siblings beyond one generation, no lag-3 structure at all
  star <- data.frame(id = 1:21, recruiter_id = c(0L, rep(1L, 20L)))
  ps <- RDS2:::.lb_pair_sets(star$id, star$recruiter_id)
  expect_equal(nrow(ps$grandparent), 0L)
  expect_equal(nrow(ps$ggp), 0L)
  expect_null(ps$avuncular)
  expect_equal(nrow(ps$sibling), choose(20L, 2L))

  # pure chain: no siblings, no avuncular pairs, but lineal pairs exist
  chain <- data.frame(id = 1:12, recruiter_id = c(0L, 1:11))
  pc <- RDS2:::.lb_pair_sets(chain$id, chain$recruiter_id)
  expect_null(pc$sibling)
  expect_null(pc$avuncular)
  expect_equal(nrow(pc$grandparent), 10L)
  expect_equal(nrow(pc$ggp), 9L)

  # all seeds, no recruits: every set empty, and the moments are NA rather
  # than an error
  allseed <- data.frame(id = 1:6, recruiter_id = rep(0L, 6))
  pa <- RDS2:::.lb_pair_sets(allseed$id, allseed$recruiter_id)
  expect_equal(nrow(pa$grandparent), 0L)
  expect_null(pa$sibling)

  th <- matrix(c(0.7, 0.3, 0.4, 0.6), 2, 2, byrow = TRUE)
  mu <- RDS2:::.lb_stationary(th)
  d <- data.frame(id = star$id, recruiter_id = star$recruiter_id,
                  outcome = rep(c("a", "b"), length.out = 21),
                  stringsAsFactors = FALSE)
  mom <- RDS2:::.lb_moments(d, c("a", "b"), th, mu)
  # lag 3 has no pairs at all on a star -> NA, so those groups cannot be live
  expect_true(all(is.na(mom$rho3)))
  expect_type(mom$live, "integer")
})
