# rds_estimate(method = "ss", ): the successive-sampling estimator as an estimate object.
#
# The design claim being tested is that SS and HCG differ in their ESTIMATOR
# and in nothing else -- same missing-data rule, same subset rule, same
# declared-type rule for what the estimand is. Several tests below assert that
# by comparing the two entry points directly rather than by re-checking each
# rule in isolation.

data(rdsmadrona, package = "RDS2")

# Seeds are conditioned on throughout (SEED_CONDITIONING_PLAN2.md): a fit
# handed to rds_estimate() must have been built with `seeds`, and the VH
# comparisons below condition the same way.
madrona_seeds <- !(rdsmadrona$recruiter_id %in% rdsmadrona$id)
ss_fit <- ss_fixed_point(degree, data = rdsmadrona, population_size = 3000,
                         seeds = madrona_seeds)

# ---- the estimate itself ---------------------------------------------------

test_that("ss_estimate is the Hajek mean under the successive-sampling weights", {
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_equal(e$estimate,
               wtd_mean(factor(rdsmadrona$disease), ss_fit$weights))
})

test_that("a numeric outcome gives a weighted mean, a factor gives proportions", {
  num <- rds_estimate(method = "ss", todiseased, fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  fac <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_equal(num$outcome_type, "continuous")
  expect_length(num$estimate, 1L)
  expect_equal(fac$outcome_type, "categorical")
  expect_length(fac$estimate, 2L)
})

test_that("a 0/1 numeric outcome's mean is the proportion of 1", {
  num <- rds_estimate(method = "ss", disease, fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  fac <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_equal(unname(num$estimate), unname(fac$estimate[["1"]]))
})

test_that("weights are returned in the input row order and untouched", {
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_equal(e$weights, as.numeric(ss_fit$weights))
  expect_equal(e$order, seq_len(nrow(rdsmadrona)))
})

test_that("the estimate object is an rds_estimate and prints", {
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_s3_class(e, "ss_estimate")
  expect_s3_class(e, "rds_estimate")
  out <- paste(capture.output(print(e)), collapse = " ")
  expect_true(grepl("successive sampling", out))
  # This estimator never sorts, so it must not claim a recruitment order.
  expect_false(grepl("recruitment order", out))
})

# ---- missing data and subset: identical semantics to rds_estimate ----------

test_that("a missing outcome is dropped and the rest renormalised", {
  d <- rdsmadrona
  set.seed(3); d$disease[sample.int(nrow(d), 40)] <- NA
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = d)
  expect_equal(e$n_excluded, 40L)
  expect_equal(sum(e$estimate), 1)
  expect_false(RDS2:::.rds_excluded %in% names(e$estimate))
  # excluded subjects carry no weight
  expect_true(all(e$weights[e$excluded] == 0))
})

test_that("subset excludes exactly what rds_estimate's subset excludes", {
  keep <- rdsmadrona$degree > 3
  a <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona, subset = keep)
  b <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                    population_size = 3000, subset = keep)
  expect_identical(a$excluded, b$excluded)
  expect_identical(a$n_excluded, b$n_excluded)
})

test_that("the declared-type rule matches rds_estimate under a narrowing subset", {
  # The Likert case: a subset leaving few distinct values must NOT flip a
  # mean into a proportion, on either entry point.
  keep <- rdsmadrona$todiseased %in% c(2, 4)
  a <- rds_estimate(method = "ss", todiseased, fit = ss_fit, data = rdsmadrona, subset = keep)
  b <- rds_estimate(todiseased, data = rdsmadrona, time = seq_len(nrow(rdsmadrona)), population_size = 3000,
                    subset = keep)
  expect_equal(a$outcome_type, "continuous")
  expect_equal(b$outcome_type, "continuous")
})

test_that("an empty subset is refused with the same message as rds_estimate", {
  expect_error(rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                           subset = rep(FALSE, nrow(rdsmadrona))),
               "no subjects remain")
})

# ---- validation ------------------------------------------------------------

test_that("a misaligned fit is caught rather than silently recycled", {
  small <- ss_fixed_point(rdsmadrona$degree[1:100], population_size = 3000)
  # The length check fires first, before any degree comparison -- misaligned
  # vectors cannot be meaningfully compared. (The same-length wrong-values
  # case is covered by the dedicated "different degrees" test below.)
  expect_error(rds_estimate(method = "ss", factor(disease), fit = small, data = rdsmadrona),
               "built on 100 subject")
  # With no degree to compare against, the row-alignment check in
  # .ss_estimate_fit() is what catches it. Both paths must be closed: a fit
  # silently recycled against the wrong sample is a plausible number from the
  # wrong weights.
  expect_error(rds_estimate(method = "ss", factor(rdsmadrona$disease), rdsmadrona$id,
                           rdsmadrona$recruiter_id, fit = small),
               "built on 100 subject")
  expect_error(rds_estimate(method = "ss", factor(rdsmadrona$disease), rdsmadrona$id,
                           rdsmadrona$recruiter_id, fit = small),
               "same data in the same order")
})

test_that("an HCG fit passed where an SS fit belongs is refused", {
  f <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                    population_size = 3000)$fit
  expect_error(rds_estimate(method = "ss", factor(disease), fit = f, data = rdsmadrona),
               "ss_fixed_point")
})

test_that("the recruitment tree is validated even though the estimate ignores it", {
  d <- rdsmadrona
  d$id[5] <- d$id[4]                       # duplicate id
  expect_error(rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = d), "not unique")
})

test_that("id and recruiter_id resolve by convention from data", {
  a <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  b <- rds_estimate(method = "ss", factor(rdsmadrona$disease), rdsmadrona$id,
                   rdsmadrona$recruiter_id, fit = ss_fit,
                   time = seq_len(nrow(rdsmadrona)))
  expect_equal(a$estimate, b$estimate)
})

# ---- the recipe ------------------------------------------------------------

test_that("ss_fixed_point records what it was called with", {
  f <- ss_fixed_point(degree, data = rdsmadrona, population_size = 3000,
                      inclusion = "normal", nodes = 64)
  expect_equal(f$population_size, 3000)
  expect_equal(f$recipe$inclusion, "normal")
  expect_equal(f$recipe$nodes, 64)
  expect_equal(f$degrees, rdsmadrona$degree)
})

test_that("the single-degree-class branch records the same recipe fields", {
  f <- ss_fixed_point(rep(4, 20), population_size = 500)
  expect_equal(f$population_size, 500)
  expect_false(is.null(f$recipe))
  expect_equal(f$degrees, rep(4, 20))
})

test_that("the estimate carries the recipe the bootstrap needs", {
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  expect_equal(e$recipe$estimator, "ss")
  expect_equal(e$recipe$population_size, 3000)
  expect_equal(nrow(e$data), nrow(rdsmadrona))
  expect_equal(e$data$degree, rdsmadrona$degree)
})

# ---- bootstrap -------------------------------------------------------------

test_that("bootstrapping an SS estimate builds its own HCG generator", {
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  set.seed(51); e <- hcg_bootstrap(e, n_samples = 20)
  expect_equal(dim(e$replicates), c(20L, 2L))
  expect_equal(unname(rowSums(e$replicates)), rep(1, 20), tolerance = 1e-8)
  expect_true(all(is.finite(e$se)))
  expect_true(all(e$se > 0))
  # centred near the point estimate, which is what says the refit recomputed
  # THIS estimator and not some other one
  expect_lt(abs(mean(e$replicates[, "1"]) - e$estimate[["1"]]),
            4 * e$se[["1"]])
})

test_that("the SS bootstrap refits the SS estimator, not the HCG one", {
  e_ss <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  set.seed(52); e_ss <- hcg_bootstrap(e_ss, n_samples = 20)
  e_hcg <- rds_estimate(factor(disease), data = rdsmadrona, time = seq_len(nrow(rdsmadrona)),
                        population_size = 3000)
  set.seed(52); e_hcg <- hcg_bootstrap(e_hcg, n_samples = 20)
  # Same generator seed, same tree -- but different estimators, so the
  # replicate estimates must not coincide.
  expect_false(isTRUE(all.equal(e_ss$replicates, e_hcg$replicates)))
})

test_that("an SS bootstrap is reproducible and parallel-invariant", {
  skip_on_os("windows")
  e <- rds_estimate(method = "ss", factor(disease), fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  set.seed(53); a <- hcg_bootstrap(e, n_samples = 6)
  set.seed(53); b <- hcg_bootstrap(e, n_samples = 6, parallel = TRUE,
                                   ncores = 2L)
  expect_identical(a$replicates, b$replicates)
})

test_that("a continuous SS estimate bootstraps", {
  e <- rds_estimate(method = "ss", todiseased, fit = ss_fit, data = rdsmadrona,
                   time = seq_len(nrow(rdsmadrona)))
  set.seed(54); e <- hcg_bootstrap(e, n_samples = 15)
  expect_equal(dim(e$replicates), c(15L, 1L))
  expect_true(is.finite(e$deff))
})

# ---- internals -------------------------------------------------------------

test_that(".prepare_outcome with groups = FALSE forms no groups", {
  po <- RDS2:::.prepare_outcome(rdsmadrona$todiseased, groups = FALSE)
  expect_null(po$group)
  expect_null(po$fit_group)
  expect_true(po$is_continuous)
  expect_equal(po$pooled_groups, character(0))
})

test_that(".prepare_outcome shares its mask and type rule with both callers", {
  y <- factor(rdsmadrona$disease)
  sub <- rdsmadrona$degree > 3
  a <- RDS2:::.prepare_outcome(y, subset = sub, groups = FALSE)
  b <- RDS2:::.prepare_outcome(y, subset = sub, groups = TRUE)
  expect_identical(a$mask, b$mask)
  expect_identical(a$is_continuous, b$is_continuous)
})

test_that(".prepare_outcome enforces the too-few-observations guards", {
  y <- factor(c("a", "b", "a", "b", "a"))
  expect_error(RDS2:::.prepare_outcome(y, subset = rep(FALSE, 5)),
               "no subjects remain")
  expect_error(RDS2:::.prepare_outcome(y, subset = c(TRUE, TRUE, FALSE, FALSE,
                                                     FALSE)),
               "only 2 subject")
})

# ---- Volz-Heckathorn as the N = Inf limit ----------------------------------
#
# VH is not a separate estimator here, it is this one with the
# finite-population correction switched off. These tests pin that identity
# rather than a regression value: if the VH path ever stopped being the
# boundary case, the arithmetic below would diverge before anything else did.

test_that("population_size = NULL gives exactly the VH estimate", {
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  by_hand <- wtd_mean(factor(rdsmadrona$disease),
                      vh_weights(rdsmadrona$degree, seeds = madrona_seeds))
  expect_equal(vh$estimate, by_hand)
  expect_equal(vh$recipe$weights, "vh")
  expect_null(vh$population_size)
})

test_that("VH weights are the inverse-degree weights, on the sample scale", {
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  expect_equal(vh$weights,
               vh_weights(rdsmadrona$degree, seeds = madrona_seeds))
  expect_equal(sum(vh$weights), nrow(rdsmadrona))
  # proportional to 1/degree on the RECRUITS -- the defining property; the
  # seeds are conditioned on and carry weight 0 on this (limit) scale.
  rec <- !madrona_seeds
  expect_equal(sd((vh$weights * rdsmadrona$degree)[rec]), 0,
               tolerance = 1e-12)
  expect_equal(vh$weights[madrona_seeds],
               rep(0, sum(madrona_seeds)))
})

test_that("SS approaches VH as the sampling fraction goes to zero", {
  # The identity the design rests on: the SS fixed point's weights collapse to
  # 1/d as n/N -> 0. Compared on the Hajek estimate, which is what is reported.
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  far <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona,
                     population_size = 5e7)
  near <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona,
                      population_size = 2000)
  expect_lt(abs(far$estimate[["1"]] - vh$estimate[["1"]]), 1e-3)
  # ... and is materially different at a sampling fraction that is not small
  expect_gt(abs(near$estimate[["1"]] - vh$estimate[["1"]]), 1e-2)
})

test_that("small_fraction = TRUE gives VH while keeping a known N", {
  sf <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona,
                    population_size = 1000, small_fraction = TRUE)
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  expect_equal(sf$estimate, vh$estimate)
  expect_equal(sf$population_size, 1000)     # N kept, unlike plain VH
  expect_equal(sum(sf$weights), 1000)        # and the weights are on its scale
  expect_equal(sf$recipe$weights, "vh")
})

test_that("print names the estimator that actually ran", {
  vh <- paste(capture.output(print(
    rds_estimate(method = "ss", factor(disease), data = rdsmadrona))), collapse = " ")
  ss <- paste(capture.output(print(
    rds_estimate(method = "ss", factor(disease), data = rdsmadrona,
                population_size = 1000))), collapse = " ")
  expect_true(grepl("Volz-Heckathorn", vh))
  expect_true(grepl("successive sampling", ss))
})

# ---- the fit is optional ---------------------------------------------------

test_that("fitting internally matches passing the fit explicitly", {
  f <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
                      seeds = madrona_seeds)
  a <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona, population_size = 1000)
  b <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona, fit = f)
  expect_equal(a$estimate, b$estimate)
  expect_equal(a$weights, b$weights)
})

test_that("`...` configures the internal fit", {
  a <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona, population_size = 1000,
                   nodes = 32)
  expect_equal(a$fit$recipe$nodes, 32)
})

test_that("`...` is refused when a fit was supplied and cannot be honoured", {
  f <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000)
  expect_error(rds_estimate(method = "ss", factor(disease), data = rdsmadrona, fit = f,
                           nodes = 32),
               "a `fit` was supplied")
})

test_that("a fit built on different degrees is refused, not silently preferred", {
  # Weighting one sample by another's degree fit yields a plausible number
  # from the wrong weights -- the same class of silent error the row-alignment
  # check exists to catch.
  d2 <- rdsmadrona; d2$degree <- rev(d2$degree)
  f <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
                      seeds = madrona_seeds)
  expect_error(rds_estimate(method = "ss", factor(d2$disease), degree = d2$degree,
                           id = d2$id, recruiter_id = d2$recruiter_id,
                           fit = f),
               "different degrees")
})

test_that("no fit and no degree is an actionable error", {
  d <- rdsmadrona[, c("id", "recruiter_id", "disease")]
  expect_error(rds_estimate(method = "ss", factor(disease), data = d,
                            population_size = 1000),
               "`degree` was not supplied")
})

test_that("degree resolves by convention, like every other column", {
  a <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona, population_size = 1000)
  b <- rds_estimate(method = "ss", factor(rdsmadrona$disease), rdsmadrona$id,
                   rdsmadrona$recruiter_id, rdsmadrona$degree,
                   population_size = 1000)
  expect_equal(a$estimate, b$estimate)
})

# ---- VH gets everything an estimate object gets -----------------------------

test_that("a VH estimate bootstraps, under an order-free generator", {
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  # population_size is NULL, so the generator is small-fraction and needs no
  # time -- the VH path is order-free end to end.
  expect_equal(RDS2:::.bootstrap_generator(vh)$estimation_mode,
               "small_fraction")
  set.seed(61); vh <- hcg_bootstrap(vh, n_samples = 20)
  expect_equal(dim(vh$replicates), c(20L, 2L))
  expect_true(all(is.finite(vh$se)))
  expect_lt(abs(mean(vh$replicates[, "1"]) - vh$estimate[["1"]]),
            4 * vh$se[["1"]])
})

test_that("VH replicate weights carry a constant total, like the others", {
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  set.seed(62); w <- rds_replicate_weights(vh, n_samples = 5)
  expect_equal(unname(colSums(w)), rep(nrow(rdsmadrona), 6), tolerance = 1e-6)
})

test_that("the VH bootstrap refits VH, not successive sampling", {
  vh <- rds_estimate(method = "ss", factor(disease), data = rdsmadrona)
  fn <- RDS2:::.replicate_estimator(vh)
  b <- data.frame(id = rdsmadrona$id, recruiter_id = rdsmadrona$recruiter_id,
                  degree = rdsmadrona$degree, stringsAsFactors = FALSE)
  b$outcome <- factor(rdsmadrona$disease)
  # Fed the observed data back, it must reproduce the point estimate exactly.
  expect_equal(fn(b)$estimate, vh$estimate)
})

test_that(".vh_fit has the shape everything downstream expects of a fit", {
  f <- RDS2:::.vh_fit(rdsmadrona$degree)
  expect_true(all(c("degree_value", "weights", "degrees", "recipe") %in%
                  names(f)))
  expect_equal(f$degree_value, sort(unique(rdsmadrona$degree)))
  expect_equal(length(f$weights), nrow(rdsmadrona))
  # the harmonic mean degree, which IS the VH mean-degree estimate
  expect_equal(f$mean_degree,
               nrow(rdsmadrona) / sum(1 / rdsmadrona$degree))
})

test_that("rds_estimate(method = \"ss\") and ss_fixed_point are one solver, every seed regime", {
  # Both front ends generate design weights through the same
  # .seed_weights_from_design() and run the same engine, so the weights must
  # be BIT-identical, not merely close. The conditioned (default) case is
  # also the identity the estimators vignette displays.
  data(rdscascade5000)
  d <- rdscascade5000
  s <- !(d$recruiter_id %in% d$id)

  for (regime in list(list(args = list()),                    # conditioned
                      list(args = list(seed_design = "srs")),
                      list(args = list(seed_design = "ppd")))) {
    est <- do.call(rds_estimate,
                   c(list(quote(hiv), data = quote(d), method = "ss",
                          population_size = 5000), regime$args))
    fit <- do.call(ss_fixed_point,
                   c(list(quote(degree), data = quote(d),
                          population_size = 5000, seeds = s), regime$args))
    expect_identical(weights(est), weights(fit))
  }
  # A weighted declaration without `seeds` is meaningless and must refuse,
  # never fall back to the unconditioned historical equation.
  expect_error(ss_fixed_point(degree, data = d, population_size = 5000,
                              seed_design = "ppd"),
               "no seeds were found|declares how the seeds were")
})
