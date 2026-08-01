test_that("generate_hcg builds a balanced flow", {
  set.seed(1)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(600,400)), rpois(1000,5)+1, lambda = 0.3))
  gi <- as.integer(pop$group)
  edge_totals <- vapply(1:2, function(k) sum(pop$reported_degree[gi == k]),
                        numeric(1))
  # rowSums(F) = E is what makes theta HCG-consistent.
  expect_equal(unname(rowSums(pop$flow)), edge_totals, tolerance = 1e-8)
  expect_equal(pop$flow, t(pop$flow), tolerance = 1e-10, ignore_attr = TRUE)
  expect_equal(unname(rowSums(pop$theta)), c(1, 1), tolerance = 1e-10)
  expect_equal(unname(pop$truth), c(0.6, 0.4))
})

test_that("realized mixing tracks the target theta", {
  set.seed(2)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(3000,2000)), rpois(5000,5)+1, lambda = 0.3))
  gi <- as.integer(pop$group)
  mix <- matrix(0, 2, 2)
  for (i in seq_len(pop$N)) {
    nb <- pop$neighbors[[i]]
    if (length(nb)) mix[gi[i], ] <- mix[gi[i], ] + tabulate(gi[nb], nbins = 2)
  }
  expect_lt(max(abs(prop.table(mix, 1) - pop$theta)), 0.02)
})

test_that("lambda = 1 gives proportional mixing", {
  set.seed(3)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(2000,2000)), rpois(4000,5)+1, lambda = 1))
  # Under proportional mixing theta rows equal the edge-end shares.
  shares <- rowSums(pop$flow) / sum(pop$flow)
  expect_lt(max(abs(pop$theta[1, ] - shares)), 1e-8)
})

test_that("infeasible lambda is rejected with the binding bound", {
  expect_error(
    generate_hcg(rep(c("g1","g2"), c(100,900)), rpois(1000,5)+1, lambda = 5),
    "infeasible")
})

test_that("sample_rds yields a valid recruitment tree with monotone time", {
  set.seed(4)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(600,400)), rpois(1000,5)+1, lambda = 0.3))
  s <- sample_rds(pop, n = 200, n_seeds = 5)
  expect_equal(nrow(s), 200)
  expect_false(is.unsorted(s$time))
  expect_true(all(s$degree > 0))
  expect_false(anyDuplicated(s$id) > 0)
  expect_silent(rds_validate_tree(id, recruiter_id, time, data = s))
  # every non-seed is an actual neighbour of its recruiter
  par <- match(s$recruiter_id, s$id)
  ok <- !is.na(par)
  adjacent <- mapply(function(p, c) as.integer(c) %in% pop$neighbors[[as.integer(p)]],
                     s$id[par[ok]], s$id[ok])
  expect_true(all(adjacent))
})

test_that("coupon cap is respected", {
  set.seed(5)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(600,400)), rpois(1000,5)+1, lambda = 0.5))
  s <- sample_rds(pop, n = 200, n_seeds = 5, coupons = 2)
  expect_lte(max(table(s$recruiter_id[s$recruiter_id != "seed"])), 2)
})

test_that("seed designs behave as documented", {
  set.seed(6)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(3000,2000)), rpois(5000,5)+1, lambda = 0.3))
  conv <- sample_rds(pop, n = 300, n_seeds = 30, seed_design = "degree")
  srs  <- sample_rds(pop, n = 300, n_seeds = 30, seed_design = "srs")
  # convenience seeds are degree biased, SRS seeds are not
  expect_gt(mean(conv$degree[conv$recruiter_id == "seed"]),
            mean(srs$degree[srs$recruiter_id == "seed"]))
  # no design weight for convenience seeds
  expect_true(all(is.na(conv$seed_weight)))
  # equal-probability seeds carry equal weights totalling the seed count
  w <- srs$seed_weight[!is.na(srs$seed_weight)]
  expect_equal(sum(w), length(w), tolerance = 1e-8)
  # unequal PPS weights give a smaller effective size
  pps <- sample_rds(pop, n = 300, n_seeds = 30, seed_design = "pps")
  wp <- pps$seed_weight[!is.na(pps$seed_weight)]
  expect_lt(sum(wp), length(wp))
})

test_that("seed_prop = 1 puts every seed in the focal group", {
  set.seed(7)
  pop <- rds_population(generate_hcg(rep(c("g1","g2"), c(3000,2000)), rpois(5000,5)+1, lambda = 0.3))
  s <- sample_rds(pop, n = 200, n_seeds = 10, seed_design = "group",
                  seed_group = "g2")
  expect_true(all(s$outcome[s$recruiter_id == "seed"] == "g2"))
})

test_that("rds_population crawls an observed edge list", {
  set.seed(8)
  e <- cbind(sample(200, 600, TRUE), sample(200, 600, TRUE))
  pop <- rds_population(e, rep(c("a", "b"), each = 100))
  expect_s3_class(pop, "rds_population")
  s <- sample_rds(pop, n = 80, n_seeds = 5)
  expect_equal(nrow(s), 80)
  expect_false(is.unsorted(s$time))
})

test_that("the HCG estimator is unbiased on graphs it generated", {
  skip_on_cran()
  # The exactness claim: crawling a realized HCG graph reproduces the HCG
  # recruitment likelihood, so the estimator should show no bias beyond
  # Monte Carlo error.
  set.seed(9)
  est <- vapply(1:60, function(s) {
    set.seed(1000 + s)
    pop <- rds_population(generate_hcg(rep(c("g1", "g2"), c(3000, 2000)),
                                       rpois(5000, 5) + 1, lambda = 0.3))
    d <- sample_rds(pop, n = 400, n_seeds = 8)
    as.numeric(coef(rds_estimate(outcome, id, recruiter_id, degree, time,
                                 data = d, method = "hcg",
                                 population_size = 5000)))[1]
  }, numeric(1))
  bias <- mean(est) - 0.6
  mc_se <- sd(est) / sqrt(length(est))
  expect_lt(abs(bias), 3 * mc_se + 0.005)
})

test_that("seed_prop mixes seeds between the focal group and the rest", {
  set.seed(10)
  pop <- rds_population(generate_hcg(rep(c("g1", "g2"), c(3000, 2000)),
                                     rpois(5000, 5) + 1, lambda = 0.3))
  share <- replicate(40, {
    s <- sample_rds(pop, n = 120, n_seeds = 20, seed_design = "group",
                    seed_group = "g2", seed_prop = 0.75)
    seeds <- s$outcome[s$recruiter_id == "seed"]
    mean(seeds == "g2")
  })
  # the realized share should sit near seed_prop, and strictly between the
  # population share and 1
  expect_lt(abs(mean(share) - 0.75), 0.05)
  expect_gt(mean(share), 0.4)
  expect_lt(mean(share), 1)
})

test_that("fixed seeds are used exactly and in order", {
  set.seed(11)
  pop <- rds_population(generate_hcg(rep(c("g1", "g2"), c(600, 400)),
                                     rpois(1000, 5) + 1, lambda = 0.3))
  want <- c(5L, 17L, 250L, 601L)
  s <- sample_rds(pop, n = 100, seeds = want)
  got <- as.integer(s$id[s$recruiter_id == "seed"])
  expect_equal(head(got, length(want)), want)
  expect_equal(attr(s, "seed_design"), "fixed")
  # a dead frontier cannot invent new seeds under a fixed design
  expect_true(all(got %in% want))
  expect_error(sample_rds(pop, n = 100, seeds = c(1L, 1L)), "distinct")
})

test_that("differential activity shifts who recruits", {
  set.seed(12)
  pop <- rds_population(generate_hcg(rep(c("g1", "g2"), c(3000, 2000)),
                                     rpois(5000, 5) + 1, lambda = 1))
  flat <- sample_rds(pop, n = 400, n_seeds = 8, coupons = Inf)
  tilt <- sample_rds(pop, n = 400, n_seeds = 8, coupons = Inf,
                     activity = c(1, 5))
  frac <- function(d) {
    r <- d$recruiter_id[d$recruiter_id != "seed"]
    mean(d$outcome[match(r, d$id)] == "g2")
  }
  expect_gt(frac(tilt), frac(flat))
})

test_that("seed_weights follow the recruitment-order sort", {
  # seed_weights rides in through rds_estimate()'s `...`, so it is the one
  # input the preparation layer does not reorder for itself. If it is not
  # reordered alongside the data, the weights pair with the wrong subjects.
  # A permutation that moves weights off the seed rows errors, but one WITHIN
  # the seed block passes every check and used to shift a two-group prevalence
  # by 0.04 with no error and no warning.
  set.seed(9)
  gs <- c(2400L, 1600L)
  grp <- rep(c("g1", "g2"), gs)
  deg <- unlist(lapply(1:2, function(k) rpois(gs[k], c(10, 5)[k]) + 1L))
  pop <- rds_population(generate_hcg(grp, deg, lambda = 0.6))
  d <- sample_rds(pop, n = 360, n_seeds = 60, seed_design = "pps")
  expect_gt(sd(d$seed_weight, na.rm = TRUE), 0)   # unequal, so order matters

  fit1 <- function(x) as.numeric(coef(rds_estimate(
    outcome, id, recruiter_id, degree, time, data = x, method = "hcg",
    population_size = 4000, transition_combine_rare_groups = FALSE,
    seed_weights = x$seed_weight)))

  ref <- fit1(d)

  # seeds permuted among themselves: same rows, same NA pattern, same block
  is_seed <- d$recruiter_id == "seed"
  d_id <- d
  d_id[is_seed, ] <- d[is_seed, ][order(as.integer(d$id[is_seed])), ]
  expect_identical(is.na(d_id$seed_weight), is.na(d$seed_weight))
  expect_equal(fit1(d_id), ref)

  # and the fully shuffled frame
  set.seed(2)
  expect_equal(fit1(d[sample(nrow(d)), ]), ref)

  # a wrong-length vector is refused rather than recycled
  expect_error(
    rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                 method = "hcg", population_size = 4000,
                 seed_weights = d$seed_weight[1:10]),
    "one entry per subject")
})

test_that("block B excludes seed degrees, and a seeds-only group falls back", {
  # A seed is not a successive-sampling draw, so its degree does not belong in
  # the degree fit. hcg_small_fraction() has always excluded them; the
  # finite-population path now matches.
  d <- data.frame(
    id = as.character(1:12),
    recruiter_id = c("seed", "1", "2", "3", "4", "5", "6", "7", "8", "9",
                     "seed", "11"),
    degree = c(6, 4, 5, 3, 7, 4, 6, 5, 4, 6, 9, 5),
    outcome = factor(c(rep("a", 10), "b", "a")),
    time = 1:12, stringsAsFactors = FALSE)

  f <- suppressWarnings(hcg(outcome, id, recruiter_id, degree, time, data = d,
                            population_size = 200))
  # group b is a single seed: excluding it would leave an empty degree vector,
  # so the fit falls back to the group's own members, which is just that seed.
  expect_equal(unname(f$mean_degree[["b"]]), 9)

  # group a's fit must not see the degree of its seed (id 1, degree 6)
  a_all <- d$degree[d$outcome == "a"]
  a_nonseed <- d$degree[d$outcome == "a" & d$recruiter_id != "seed"]
  expect_lt(length(a_nonseed), length(a_all))
  expect_false(isTRUE(all.equal(unname(f$mean_degree[["a"]]),
                                mean(a_all), tolerance = 1e-8)))
})
