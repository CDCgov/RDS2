# vh_weights(): the RDS-II comparator and contingency-test component.
# Verification item 15 of RDS2_USABILITY_PLAN.md promised these refusals a
# test; the 2026-08-16 coverage sweep found the file missing (55% line
# coverage, every error branch cold).

test_that("vh_weights refuses missing, zero, and negative degrees", {
  expect_error(vh_weights(c(3, NA, 5)), "missing")
  # Zero degree is a contradiction for a recruited subject, and the message
  # points at the usual cause rather than just refusing.
  expect_error(vh_weights(c(3, 0, 5)), "degree 0")
  expect_error(vh_weights(c(3, 0, 5)), "count recruiters")
  expect_error(vh_weights(c(3, -1, 5)), "negative")
})

test_that("vh_weights fixes the scale on the weights", {
  d <- c(2, 4, 8, 16)
  w <- vh_weights(d)
  expect_equal(sum(w), length(d))                    # mean weight 1
  expect_equal(w, (1 / d) * length(d) / sum(1 / d))  # proportional to 1/degree
  wN <- vh_weights(d, population_size = 1000)
  expect_equal(sum(wN), 1000)
  # Scale never moves the Hajek ratio.
  y <- c(0, 1, 1, 0)
  expect_equal(sum(w * y) / sum(w), sum(wN * y) / sum(wN))
})

test_that("vh_weights resolves `degree` against data", {
  data(rdsmadrona)
  expect_equal(vh_weights(degree, data = rdsmadrona),
               vh_weights(rdsmadrona$degree))
})

test_that("vh_weights validates and applies `seeds`", {
  d <- c(2, 4, 8, 16)
  expect_error(vh_weights(d, seeds = c(1, 0, 0, 0)), "logical")
  expect_error(vh_weights(d, seeds = c(TRUE, NA, FALSE, FALSE)), "logical")
  expect_error(vh_weights(d, seeds = TRUE), "one entry per degree")
  expect_error(vh_weights(d, seeds = rep(TRUE, 4)), "every row is a seed")

  s <- c(TRUE, FALSE, FALSE, TRUE)
  w <- vh_weights(d, population_size = 100, seeds = s)
  expect_equal(w[s], c(0, 0))                        # conditioned out
  expect_equal(sum(w), 100)                          # recruits carry the total
  expect_equal(w[!s], 100 * (1 / d[!s]) / sum(1 / d[!s]))
})

test_that("vh_weights with seeds is the large-N limit of ss_fixed_point", {
  data(rdsmadrona)
  s <- !(rdsmadrona$recruiter_id %in% rdsmadrona$id)
  vh <- vh_weights(degree, data = rdsmadrona, population_size = 1e7,
                   seeds = s)
  ss <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1e7,
                       seeds = s)
  # Normalized over recruits: the recruitment channel collapses to 1/degree
  # and the seeds' self-representing mass vanishes as 1/N.
  a <- vh[!s] / sum(vh[!s])
  b <- ss$weights[!s] / sum(ss$weights[!s])
  expect_lt(max(abs(a - b)), 1e-4)
})
