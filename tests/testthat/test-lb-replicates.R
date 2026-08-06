# Stage 2: the latent bottleneck GENERATOR.
# LB_MIGRATION_PLAN.md sections 5b (behavioural parity) and 5c (adversarial).
#
# A-LB5 (refusal parity) is NOT here: it is a statement about lb_bootstrap's
# checks on the OBSERVED fit, and lb_bootstrap does not exist until Stage 3.
# It is deliberately absent rather than stubbed -- a stub that passes is worse
# than a missing test.

# A forest with genuine lag-2+ structure, so the latent layer is live.
make_lb_fit <- function(n = 300L, n_seed = 14L, seed = 9L, copy = 0.5,
                        levels_g = c("a", "b", "c"), declared = NULL) {
  set.seed(seed)
  id <- as.character(seq_len(n))
  rid <- character(n); rid[seq_len(n_seed)] <- "seed"
  for (i in (n_seed + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  oc <- sample(levels_g, n, TRUE, prob = c(.5, .3, .2)[seq_along(levels_g)])
  for (i in (n_seed + 1L):n)
    if (runif(1) < copy) oc[i] <- oc[match(rid[i], id)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:25, n, TRUE),
                  outcome = oc, time = seq_len(n), stringsAsFactors = FALSE)
  est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                      method = "hcg", population_size = 6000,
                      transition_combine_rare_groups = FALSE)
  f <- est$fit
  f$seed_design_declared <- declared
  f
}

# Replicate VALUES only. lb_replicates attaches the fitted layer as an "lb"
# attribute, which `[` does not drop, so comparing the objects whole would
# report a difference that is an addition rather than a divergence.
strip_attrs <- function(x) { attributes(x) <- NULL; x }

zero_layer <- function(m) {
  list(ok = TRUE, a = rep(0, m), r = NA_real_, capped = FALSE,
       all_zero = TRUE, sse3 = NA_real_)
}

# --------------------------------------------------------------------------
# 5b. Behavioural parity
# --------------------------------------------------------------------------

test_that("T-LB8 RNG contract: reproducible, and independent of parallelism", {
  fit <- make_lb_fit()
  tally <- function(b) as.numeric(table(b$outcome))

  set.seed(77); a <- lb_replicates(fit, 6, fun = tally)
  set.seed(77); b <- lb_replicates(fit, 6, fun = tally)
  expect_identical(strip_attrs(a), strip_attrs(b))

  # PRECONDITION: the replicates actually vary, so identity above is a
  # reproducibility result and not a constant-output artefact.
  expect_gt(length(unique(vapply(a, paste, character(1), collapse = ","))), 1L)

  # Serial vs forked, and across core counts. Per-replicate seeds are drawn in
  # the parent, so none of this may move the answer.
  skip_on_os("windows")
  set.seed(77); p2 <- lb_replicates(fit, 6, fun = tally, parallel = TRUE,
                                    ncores = 2)
  set.seed(77); p3 <- lb_replicates(fit, 6, fun = tally, parallel = TRUE,
                                    ncores = 3)
  expect_identical(strip_attrs(a), strip_attrs(p2))
  expect_identical(strip_attrs(a), strip_attrs(p3))
})

test_that("T-LB9 nesting: a == 0 reproduces hcg_replicates exactly", {
  # Stronger than the plan's distributional equality. The all-zero branch
  # hands the ORIGINAL fit to the engine and consumes no RNG of its own, so
  # at a matched seed the two are bit-identical -- and a KS test would have
  # been unable to detect a subtle divergence this catches outright.
  fit <- make_lb_fit(declared = "fixed")
  m <- length(levels(factor(fit$data$outcome)))
  tally <- function(b) as.numeric(table(b$outcome))

  set.seed(5); lbr <- lb_replicates(fit, 8, fun = tally, lb = zero_layer(m))
  set.seed(5); hcg <- hcg_replicates(fit, 8, fun = tally)
  expect_identical(strip_attrs(lbr), strip_attrs(hcg))
  expect_true(attr(lbr, "lb")$all_zero)
})

test_that("T-LB9b nesting holds under the convenience channel too", {
  # The shipping default, and the test that must survive "fixed"'s removal.
  # It additionally proves both generators consume .seed_channel() identically.
  fit <- make_lb_fit(declared = "convenience")
  m <- length(levels(factor(fit$data$outcome)))
  tally <- function(b) as.numeric(table(b$outcome))

  set.seed(5); lbr <- lb_replicates(fit, 8, fun = tally, lb = zero_layer(m))
  set.seed(5); hcg <- hcg_replicates(fit, 8, fun = tally)
  expect_identical(strip_attrs(lbr), strip_attrs(hcg))

  # PRECONDITION: the convenience channel really was active, i.e. this is not
  # accidentally the "fixed" path agreeing with itself.
  sr <- which(!(fit$data$recruiter_id %in% fit$data$id))
  set.seed(5)
  frames <- hcg_replicates(fit, 6, fun = function(b) b)
  moved <- vapply(frames, function(b)
    !identical(as.character(b$outcome)[sr],
               as.character(fit$data$outcome)[sr]), logical(1))
  expect_true(any(moved))
})

test_that("T-LB10 focal-neutrality: the construction is equivariant", {
  # The replicate world is built from (theta, mu, a, r) with no reference to
  # any focal group. Relabelling the outcome levels must permute the fitted
  # amplitudes and leave the rate alone -- exactly, not to Monte Carlo error.
  fit <- make_lb_fit()
  lv <- levels(factor(fit$data$outcome))
  m <- length(lv)
  theta <- as.matrix(fit$theta)
  mu <- RDS2:::.lb_stationary(theta)
  mom <- RDS2:::.lb_moments(fit$data, lv, theta, mu)
  f0 <- RDS2:::.lb_fit(mom, theta, mu)
  skip_if(isTRUE(f0$all_zero), "layer inert; nothing to permute")

  # The permutation is applied to the FIT-SIDE quantities (theta and the
  # moment vectors), which is where focal-neutrality is a property. An earlier
  # draft also relabelled the data frame, but that relabelling was the
  # identity and the frame was never used -- dead code that made the test look
  # broader than it is. Data-side equivariance cannot be asserted exactly
  # anyway: permuting the levels reorders the RNG draws.
  perm <- c(2L, 3L, 1L)[seq_len(m)]
  theta_p <- theta[perm, perm, drop = FALSE]
  mu_p <- RDS2:::.lb_stationary(theta_p)
  mom_p <- mom
  for (nm in c("rho2", "rho3", "chain2", "chain3", "e2", "e3"))
    mom_p[[nm]] <- mom[[nm]][perm]
  mom_p$live <- sort(match(mom$live, perm))
  f1 <- RDS2:::.lb_fit(mom_p, theta_p, mu_p)

  expect_equal(f1$a, f0$a[perm], tolerance = 1e-8)
  expect_equal(f1$r, f0$r, tolerance = 1e-8)
  expect_equal(f1$all_zero, f0$all_zero)
})

test_that("T-LB11 every replicate carries the full group set, aligned", {
  # The n = 300 lesson: a replicate that misses a rare group must still yield
  # a full-length, NAMED vector, or a shorter one silently recycles into the
  # wrong column downstream.
  fit <- make_lb_fit()
  lv <- levels(factor(fit$data$outcome))
  set.seed(3)
  frames <- lb_replicates(fit, 10, fun = function(b) b)
  for (b in frames) {
    expect_identical(levels(b$outcome), lv)
    expect_equal(nrow(b), nrow(fit$data))
    expect_false(any(grepl("|", as.character(b$outcome), fixed = TRUE)))
  }
})

test_that("T-LB12 a seeded fit keeps its weights column through the collapse", {
  set.seed(4)
  fit <- make_lb_fit()
  d <- fit$data
  sr <- which(!(d$recruiter_id %in% d$id))
  sw <- rep(NA_real_, nrow(d)); sw[sr] <- 1 / d$degree[sr]
  fit$seed_weights <- sw
  fit$seed_design_declared <- "ppd"

  set.seed(6)
  frames <- lb_replicates(fit, 5, fun = function(b) b)
  for (b in frames) {
    expect_true("seed_weights" %in% names(b))
    expect_false(any(is.na(b$seed_weights[sr])))
    expect_true(all(is.na(b$seed_weights[-sr])))
    expect_identical(levels(b$outcome), levels(factor(d$outcome)))
  }
})

# --------------------------------------------------------------------------
# 5c. Adversarial
# --------------------------------------------------------------------------

test_that("A-LB1 m = 1 errors with a useful message", {
  fit <- make_lb_fit(levels_g = "a")
  expect_error(lb_replicates(fit, 2, fun = function(b) b),
               "at least 2 outcome groups")
})

test_that("A-LB2 pathological forests nest instead of crashing", {
  # A star has no grandparents and no lag-3 pairs at all, so every moment is
  # NA, the live set is empty, and the layer must nest -- not error.
  n <- 60L
  d <- data.frame(id = as.character(seq_len(n)),
                  recruiter_id = c("seed", rep("1", n - 1L)),
                  degree = rep(6L, n),
                  outcome = rep(c("a", "b"), length.out = n),
                  time = seq_len(n), stringsAsFactors = FALSE)
  est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                      method = "hcg", population_size = 1200,
                      transition_combine_rare_groups = FALSE)
  set.seed(2)
  reps <- lb_replicates(est$fit, 4, fun = function(b) as.numeric(table(b$outcome)),
                        allow_unidentified = TRUE)
  expect_length(reps, 4L)
  expect_true(attr(reps, "lb")$all_zero)     # nested, as a normal output
})

test_that("A-LB3 an all-nonpositive excess is a normal all-zero output", {
  fit <- make_lb_fit(copy = 0)              # no tree correlation to find
  lv <- levels(factor(fit$data$outcome))
  theta <- as.matrix(fit$theta)
  mu <- RDS2:::.lb_stationary(theta)
  mom <- RDS2:::.lb_moments(fit$data, lv, theta, mu)
  f <- RDS2:::.lb_fit(mom, theta, mu)
  expect_true(f$ok)                          # not a failure
  set.seed(8)
  reps <- lb_replicates(fit, 3, fun = function(b) nrow(b))
  expect_equal(unlist(reps), rep(nrow(fit$data), 3))
})

test_that("A-LB4 a fitted layer that cannot build a world is reported", {
  # Not substituted, not silently nested: an error naming the fixed point.
  fit <- make_lb_fit()
  m <- length(levels(factor(fit$data$outcome)))
  bad <- list(ok = TRUE, a = rep(0.99, m), r = 0.95, capped = TRUE,
              all_zero = FALSE, sse3 = NA_real_)
  broken <- fit
  broken$theta <- matrix(0, m, m); broken$theta[, 1] <- 1   # degenerate mu
  expect_error(lb_replicates(broken, 2, fun = function(b) b, lb = bad))

  # and an unfittable layer is refused rather than run
  expect_error(
    lb_replicates(fit, 2, fun = function(b) b,
                  lb = list(ok = FALSE, reason = "fixed point failed")),
    "could not be fitted")
})

test_that("A-LB6 a single seed is handled and documented", {
  # k-of-k with k = 1 is the identity resample. It must not error, and the
  # seed row must stay put.
  n <- 120L
  id <- as.character(seq_len(n))
  rid <- character(n); rid[1] <- "seed"
  set.seed(12)
  for (i in 2:n) rid[i] <- id[sample.int(i - 1L, 1L)]
  oc <- sample(c("a", "b"), n, TRUE)
  for (i in 2:n) if (runif(1) < .5) oc[i] <- oc[match(rid[i], id)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(4:20, n, TRUE),
                  outcome = oc, time = seq_len(n), stringsAsFactors = FALSE)
  est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                      method = "hcg", population_size = 2400,
                      transition_combine_rare_groups = FALSE)
  f <- est$fit; f$seed_design_declared <- "convenience"
  set.seed(1)
  reps <- lb_replicates(f, 4, fun = function(b) b, allow_unidentified = TRUE)
  for (b in reps) expect_equal(as.character(b$outcome)[1], oc[1])
})

test_that("A-LB8 malformed hand-built fits get contract errors", {
  fit <- make_lb_fit()
  for (drop in c("theta", "y_hat", "weights", "data")) {
    bad <- fit; bad[[drop]] <- NULL
    expect_error(lb_replicates(bad, 2, fun = function(b) b),
                 "hand-built fit contract|needs a fit carrying")
  }
  expect_error(lb_replicates(fit, 0, fun = function(b) b), "n_samples")
  expect_error(lb_replicates(fit, NA, fun = function(b) b), "n_samples")
})

test_that("A-LB9 property fuzzer: bounded, but never crashes or lies", {
  # Randomised shapes; the invariants must hold or the call must ERROR --
  # never return a malformed replicate. Bounded iterations here; an unbounded
  # version belongs in studies/.
  set.seed(202)
  lv <- c("a", "b", "c")
  for (trial in 1:8) {
    n <- sample(120:320, 1)
    ns <- sample(2:16, 1)
    fit <- tryCatch(
      make_lb_fit(n = n, n_seed = ns, seed = 100 + trial,
                  copy = runif(1, 0, 0.7),
                  declared = sample(c("fixed", "convenience"), 1)),
      error = function(e) NULL)
    if (is.null(fit)) next
    out <- tryCatch(
      lb_replicates(fit, 3, fun = function(b) b, allow_unidentified = TRUE),
      error = function(e) e)
    if (inherits(out, "error")) {
      expect_true(nzchar(conditionMessage(out)))   # classified, not empty
      next
    }
    for (b in out) {
      expect_equal(nrow(b), n)
      expect_identical(levels(b$outcome), lv)
      expect_false(anyNA(b$outcome))
      expect_true(all(is.finite(b$degree)) && all(b$degree > 0))
      expect_identical(b$id, fit$data$id)          # tree held fixed
      expect_identical(b$recruiter_id, fit$data$recruiter_id)
    }
  }
})

test_that("A-LB10 outcome levels containing the old separator survive intact", {
  # REGRESSION. Colour labels were once paste0(group, "|", home), collapsed by
  # stripping the last "|"-segment. On levels that themselves contain "|" the
  # strip produced a string matching no level, so every row of every replicate
  # came back NA -- silently, with no error anywhere. Measured before the fix:
  # 260 of 260 rows NA. This project's own hidden-block worlds label outcomes
  # "A|low"/"A|high", so it was reachable, not hypothetical.
  #
  # Colours are now the colour index and the collapse is integer division, so
  # level CONTENT cannot affect it. The awkward levels below are the point.
  for (lv in list(c("A|low", "A|high", "B|low"),
                  c("a", "a|b", "a|b|c"),
                  c("x.y", "x|y", "x y"))) {
    set.seed(9)
    n <- 240L; ns <- 12L
    id <- as.character(seq_len(n))
    rid <- character(n); rid[seq_len(ns)] <- "seed"
    for (i in (ns + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
    oc <- sample(lv, n, TRUE, prob = c(.5, .3, .2))
    for (i in (ns + 1L):n)
      if (runif(1) < 0.5) oc[i] <- oc[match(rid[i], id)]
    d <- data.frame(id = id, recruiter_id = rid,
                    degree = sample(3:25, n, TRUE), outcome = oc,
                    time = seq_len(n), stringsAsFactors = FALSE)
    est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                        method = "hcg", population_size = 5200,
                        transition_combine_rare_groups = FALSE)
    fitted_lv <- levels(factor(est$fit$data$outcome))
    expect_length(fitted_lv, 3L)                    # precondition

    set.seed(1)
    reps <- lb_replicates(est$fit, 3, fun = function(b) b)
    for (b in reps) {
      expect_false(anyNA(b$outcome))                # the bug, stated directly
      expect_identical(levels(b$outcome), fitted_lv)
      expect_true(all(as.character(b$outcome) %in% fitted_lv))
      expect_equal(nrow(b), n)
    }
  }
})

test_that("A-LB10 lb_bootstrap gives finite SEs on separator-laden levels", {
  # The generator-level regression above would surface at the driver as either
  # a total failure or -- worse -- NA standard errors. Pin the end to end.
  lv <- c("A|low", "A|high", "B|low")
  set.seed(9)
  n <- 240L; ns <- 12L
  id <- as.character(seq_len(n))
  rid <- character(n); rid[seq_len(ns)] <- "seed"
  for (i in (ns + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  oc <- sample(lv, n, TRUE, prob = c(.5, .3, .2))
  for (i in (ns + 1L):n)
    if (runif(1) < 0.5) oc[i] <- oc[match(rid[i], id)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:25, n, TRUE),
                  outcome = oc, time = seq_len(n), stringsAsFactors = FALSE)
  est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                      method = "hcg", population_size = 5200,
                      transition_combine_rare_groups = FALSE)
  set.seed(3)
  b <- lb_bootstrap(est, n_samples = 20)
  expect_true(all(is.finite(b$se)))
  expect_true(all(b$se > 0))
  expect_identical(names(b$se), names(est$estimate))
})
