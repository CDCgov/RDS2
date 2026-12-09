# Stage 3: the latent bottleneck DRIVER.
# T-LB13 (return-shape parity) and A-LB5 (refusal parity).
# LB_MIGRATION_PLAN.md sections 1, 3 and 5b/5c.

lb_est <- function(n = 300L, n_seed = 14L, seed = 9L, copy = 0.5,
                   levels_g = c("a", "b", "c"), N = 6000) {
  set.seed(seed)
  id <- as.character(seq_len(n))
  rid <- character(n); rid[seq_len(n_seed)] <- "seed"
  for (i in (n_seed + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  oc <- sample(levels_g, n, TRUE,
               prob = c(.5, .3, .2)[seq_along(levels_g)])
  for (i in (n_seed + 1L):n)
    if (runif(1) < copy) oc[i] <- oc[match(rid[i], id)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:25, n, TRUE),
                  outcome = oc, time = seq_len(n), stringsAsFactors = FALSE)
  rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
               method = "hcg", population_size = N,
               transition_combine_rare_groups = FALSE)
}

test_that("T-LB13 every field hcg_bootstrap writes exists, same type and shape", {
  est <- lb_est()
  set.seed(2); a <- hcg_bootstrap(est, n_samples = 30)
  set.seed(2); b <- lb_bootstrap(est, n_samples = 30)

  # No field hcg_bootstrap produces may be missing. This is the assertion
  # that caught lb_replicates dropping the engine's retries and
  # reconstruction_fallbacks attributes.
  expect_equal(setdiff(names(a), names(b)), character(0))
  # and the only addition is the diagnostics bundle
  expect_equal(setdiff(names(b), names(a)), "lb")

  for (f in intersect(names(a), names(b))) {
    expect_identical(class(a[[f]]), class(b[[f]]), info = f)
    expect_equal(length(a[[f]]), length(b[[f]]), info = f)
    if (is.matrix(a[[f]])) expect_equal(dim(a[[f]]), dim(b[[f]]), info = f)
  }
  expect_equal(dim(b$replicates), c(30L, length(est$estimate)))
  expect_equal(colnames(b$replicates), names(est$estimate))
  expect_true(all(is.finite(b$se)) && all(b$se > 0))
})

test_that("T-LB13 the S3 methods work with no new registrations", {
  est <- lb_est()
  set.seed(3); b <- lb_bootstrap(est, n_samples = 30)

  expect_s3_class(b, "rds_estimate")
  expect_equal(nrow(confint(b)), length(est$estimate))
  expect_equal(length(coef(b)), length(est$estimate))
  expect_silent(s <- summary(b))
  expect_false(is.null(s$se))
  expect_s3_class(as.data.frame(b), "data.frame")

  # No method was registered FOR lb: the class vector is unchanged.
  set.seed(3); a <- hcg_bootstrap(est, n_samples = 30)
  expect_identical(class(a), class(b))
})

test_that("T-LB13 the $lb diagnostics are not printed", {
  # The no-diagnostics ruling. print/summary output must have the same SHAPE
  # as the hcg_bootstrap path -- the numbers differ, since the SEs differ, so
  # the comparison is on structure and on the absence of any extra line.
  est <- lb_est()
  set.seed(4); a <- hcg_bootstrap(est, n_samples = 30)
  set.seed(4); b <- lb_bootstrap(est, n_samples = 30)

  pa <- capture.output(print(a))
  pb <- capture.output(print(b))
  expect_equal(length(pa), length(pb))
  # same labels, line for line (everything that is not a number)
  strip_nums <- function(x) gsub("[-0-9.]+", "", x)
  expect_identical(strip_nums(pa), strip_nums(pb))

  # and nothing anywhere naming the latent layer
  blob <- paste(c(pb, capture.output(print(summary(b)))), collapse = " ")
  expect_false(grepl("amplitude|latent|bottleneck", blob, ignore.case = TRUE))
})

test_that("$lb carries the fitted layer and says so honestly", {
  est <- lb_est()
  set.seed(5); b <- lb_bootstrap(est, n_samples = 30)
  lb <- b$lb
  expect_true(is.list(lb))
  expect_length(lb$a, length(est$estimate))
  expect_true(all(lb$a >= 0 & lb$a <= 0.99))
  expect_true(is.logical(lb$all_zero) && is.logical(lb$capped))
  if (!lb$all_zero) expect_true(lb$r >= 0.05 && lb$r <= 0.95)
  expect_false(is.null(lb$moments))
})

# --------------------------------------------------------------------------
# A-LB5 refusal parity
# --------------------------------------------------------------------------

# A fit whose group 'c' is sampled but never recruited into from outside:
# the zero-in-column pathology.
zero_in_column <- function() {
  n <- 90L
  id <- as.character(seq_len(n))
  rid <- character(n); rid[1:6] <- "seed"
  set.seed(21)
  for (i in 7:n) rid[i] <- id[sample.int(i - 1L, 1L)]
  oc <- rep("a", n)
  oc[sample(7:n, 25)] <- "b"
  # every 'c' is a seed, so nothing ever recruits into c
  oc[1:3] <- "c"
  data.frame(id = id, recruiter_id = rid, degree = sample(4:20, n, TRUE),
             outcome = oc, time = seq_len(n), stringsAsFactors = FALSE)
}

test_that("A-LB5 lb_bootstrap refuses exactly what hcg_bootstrap refuses", {
  d <- zero_in_column()
  est <- suppressWarnings(rds_estimate(
    outcome, id, recruiter_id, degree, time, data = d, method = "hcg",
    population_size = 1800, transition_combine_rare_groups = FALSE))

  ea <- tryCatch(hcg_bootstrap(est, n_samples = 5), error = function(e) e)
  eb <- tryCatch(lb_bootstrap(est, n_samples = 5), error = function(e) e)

  # PRECONDITION: this fit really is refused by the standard bootstrap --
  # otherwise the parity assertion below is vacuous.
  expect_s3_class(ea, "error")
  expect_s3_class(eb, "error")

  # Same classification. The messages differ only in the leading function
  # name, which is deliberate: the CONDITION and the diagnosis are shared
  # through one .check_identified() implementation.
  ma <- conditionMessage(ea); mb <- conditionMessage(eb)
  expect_match(ma, "^hcg_replicates: ")
  expect_match(mb, "^lb_bootstrap: ")
  expect_identical(sub("^[a-z_]+: ", "", ma), sub("^[a-z_]+: ", "", mb))
})

test_that("A-LB5 allow_unidentified overrides both identically", {
  d <- zero_in_column()
  est <- suppressWarnings(rds_estimate(
    outcome, id, recruiter_id, degree, time, data = d, method = "hcg",
    population_size = 1800, transition_combine_rare_groups = FALSE))

  set.seed(6)
  a <- tryCatch(hcg_bootstrap(est, n_samples = 10, allow_unidentified = TRUE),
                error = function(e) e)
  set.seed(6)
  b <- tryCatch(lb_bootstrap(est, n_samples = 10, allow_unidentified = TRUE),
                error = function(e) e)
  expect_false(inherits(a, "error"))
  expect_false(inherits(b, "error"))
  expect_true(all(is.finite(b$se)))
})

test_that("A-LB5 the internal coloured-world bypass does not leak", {
  # lb_replicates runs the engine with allow_unidentified = TRUE on the
  # CONSTRUCTED world. That exemption must not reach the observed fit: with
  # allow_unidentified = FALSE the refusal still fires, from lb_bootstrap.
  d <- zero_in_column()
  est <- suppressWarnings(rds_estimate(
    outcome, id, recruiter_id, degree, time, data = d, method = "hcg",
    population_size = 1800, transition_combine_rare_groups = FALSE))
  expect_error(lb_bootstrap(est, n_samples = 5, allow_unidentified = FALSE),
               "not identified")
})

test_that("lb_bootstrap validates its inputs like hcg_bootstrap", {
  est <- lb_est()
  expect_error(lb_bootstrap(est, n_samples = 1), "at least 2")
  expect_error(lb_bootstrap(est, n_samples = NA), "at least 2")
  expect_error(lb_bootstrap(est$fit, n_samples = 10), "takes an ESTIMATE")
})

test_that("an inert layer gives the standard bootstrap's replicates", {
  # copy = 0 leaves no lag-2 excess, so the layer nests and the two drivers
  # draw the same replicate world at a matched seed.
  est <- lb_est(copy = 0)
  set.seed(8); a <- hcg_bootstrap(est, n_samples = 25)
  set.seed(8); b <- lb_bootstrap(est, n_samples = 25)
  skip_if_not(isTRUE(b$lb$all_zero), "layer was live; nesting not exercised")
  expect_equal(b$se, a$se)
  expect_equal(b$replicates, a$replicates)
})

# ---- ci_type ---------------------------------------------------------------

test_that("lb_bootstrap takes ci_type exactly as hcg_bootstrap does", {
  est <- lb_est()
  set.seed(8); a <- lb_bootstrap(est, n_samples = 30)
  set.seed(8)
  expect_message(p <- lb_bootstrap(est, n_samples = 30,
                                   ci_type = "percentile"), "1000 or more")
  expect_identical(a$ci_type, "normal")
  expect_identical(p$ci_type, "percentile")
  expect_identical(p$replicates, a$replicates)
  expect_identical(p$se, a$se)
  expect_identical(p$deff, a$deff)
  expect_equal(unname(p$ci),
               unname(t(apply(p$replicates, 2, quantile,
                              probs = c(0.025, 0.975)))))
  expect_equal(unname(confint(a, ci_type = "percentile")), unname(p$ci))
  expect_true(all(a$ci >= 0 & a$ci <= 1))
  expect_error(lb_bootstrap(est, n_samples = 30, ci_type = "bca"),
               "should be one of")
})
