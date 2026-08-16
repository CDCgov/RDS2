# Adversarial suite, USER-INPUT domain (A-LB11..A-LB16).
#
# WHY THIS FILE IS SEPARATE FROM test-lb-replicates.R's A-LB suite. That one
# was built from the study's world: degenerate margins, pathological forests,
# fixed-point stress -- all shapes a SIMULATOR can produce. It is silent about
# the shapes a real data frame produces, because the research code those tests
# were derived from never saw one.
#
# The "|" bug (A-LB10) is the proof: colour labels composed with a separator
# broke completely on levels containing that separator, every row NA, no error
# raised, and the port-fidelity check said `identical()` throughout. A faithful
# port of an assumption is still faithful (AI_LESSONS section 11).
#
# So these tests start from what a user's data frame can legally contain and
# the study's generator never emits.

user_fit <- function(levels_g, n = 240L, n_seed = 12L, seed = 5L,
                     degree = NULL, copy = 0.5) {
  set.seed(seed)
  id <- as.character(seq_len(n))
  rid <- character(n); rid[seq_len(n_seed)] <- "seed"
  for (i in (n_seed + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  p <- c(.5, .3, .2, .1)[seq_along(levels_g)]
  oc <- sample(levels_g, n, TRUE, prob = p / sum(p))
  for (i in (n_seed + 1L):n)
    if (runif(1) < copy) oc[i] <- oc[match(rid[i], id)]
  data.frame(id = id, recruiter_id = rid,
             degree = if (is.null(degree)) sample(3:25, n, TRUE) else degree,
             outcome = oc, time = seq_len(n), stringsAsFactors = FALSE)
}

est_of <- function(d, ...) {
  rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
               method = "hcg", population_size = 5200,
               transition_combine_rare_groups = FALSE, ...)
}

expect_sane_bootstrap <- function(b, est, info = "") {
  expect_true(all(is.finite(b$se)), info = info)
  expect_true(all(b$se > 0), info = info)
  expect_identical(names(b$se), names(est$estimate), info = info)
  expect_equal(nrow(b$replicates), b$n_samples, info = info)
  expect_false(anyNA(b$ci), info = info)
}

test_that("A-LB11 level content a simulator never emits", {
  # Unicode, embedded whitespace, punctuation, the literal string "NA",
  # numeric-looking labels, and a very long label. None of these are exotic in
  # survey data; none appear in any study world.
  cases <- list(
    unicode     = c("café", "naïve", "über"),
    whitespace  = c("a b", " lead", "trail "),
    punctuation = c("x.y", "x-y", "x/y"),
    literal_na  = c("NA", "a", "b"),
    numeric_ish = c("1", "2", "10"),
    long        = c(strrep("a", 200), strrep("b", 200), "c")
  )
  for (nm in names(cases)) {
    d <- user_fit(cases[[nm]])
    est <- est_of(d)
    expect_length(names(est$estimate), 3L)          # precondition
    set.seed(1)
    b <- lb_bootstrap(est, n_samples = 12)
    expect_sane_bootstrap(b, est, info = nm)
    # the labels come back EXACTLY as given, not mangled by any round trip
    expect_identical(sort(names(b$se)), sort(cases[[nm]]), info = nm)
  }
})

test_that("A-LB12 an empty-string level does not corrupt the result", {
  # REGRESSION, and it was NOT LB-specific: `.attach_bootstrap()` aligned
  # replicate estimates to group levels BY NAME, and R's name matching never
  # matches "". The subassignment appended instead of assigning, the row no
  # longer fitted the matrix, and BOTH bootstraps died with "number of items to
  # replace is not a multiple of replacement length". Alignment is by position
  # now. An empty factor level is unusual but entirely legal user data.
  d <- user_fit(c("", "a", "b"))
  est <- est_of(d)
  expect_true("" %in% names(est$estimate))          # precondition
  for (drv in list(hcg_bootstrap = hcg_bootstrap, lb_bootstrap = lb_bootstrap)) {
    set.seed(1)
    b <- drv(est, n_samples = 12)
    expect_sane_bootstrap(b, est)
  }
})

test_that("A-LB13 missing outcomes and subsets reach the latent layer intact", {
  # rds_estimate recodes missing outcomes and subset-masked subjects into
  # RESERVED groups so the recruitment chains stay whole. Those reserved levels
  # are extra columns in the fit that the study's worlds never produce, and the
  # latent layer has to fit and collapse them like any other.
  d <- user_fit(c("a", "b", "c"))
  d$outcome[c(20L, 50L, 90L, 130L)] <- NA
  est <- est_of(d)
  expect_gt(est$n_missing, 0L)                      # precondition
  set.seed(1)
  b <- lb_bootstrap(est, n_samples = 12)
  expect_sane_bootstrap(b, est)
  # the reported estimate is still over the OBSERVED levels only
  expect_true(all(names(b$se) %in% c("a", "b", "c")))

  # and with a subset mask
  d2 <- user_fit(c("a", "b", "c"), seed = 6L)
  keep <- rep(c(TRUE, TRUE, FALSE), length.out = nrow(d2))
  est2 <- est_of(d2, subset = keep)
  expect_gt(est2$n_excluded, 0L)                    # precondition
  set.seed(2)
  b2 <- lb_bootstrap(est2, n_samples = 12)
  expect_sane_bootstrap(b2, est2)
})

test_that("A-LB14 declared-but-unobserved factor levels", {
  # A user's factor often carries levels the sample never realised (a codebook
  # level, a filtered category). The fit drops them; nothing downstream may
  # assume the estimate's length equals the input factor's nlevels.
  d <- user_fit(c("a", "b", "c"))
  d$outcome <- factor(d$outcome, levels = c("a", "b", "c", "never", "also"))
  expect_equal(nlevels(d$outcome), 5L)              # precondition
  est <- est_of(d)
  expect_length(names(est$estimate), 3L)
  set.seed(1)
  b <- lb_bootstrap(est, n_samples = 12)
  expect_sane_bootstrap(b, est)
})

test_that("A-LB15 degenerate degree configurations", {
  # Degree 0 is refused by rds_estimate before any bootstrap sees it, which is
  # what makes the compiled engine's `seed_fixed_degree > 0` sentinel safe on
  # the public path. Pin that refusal, since the sentinel depends on it.
  d0 <- user_fit(c("a", "b", "c"))
  d0$degree[1L] <- 0L
  expect_error(est_of(d0), "degree 0|degree of 0|positive")

  # Constant degree: every weight identical, so the degree channel carries no
  # information at all.
  dc <- user_fit(c("a", "b", "c"), degree = rep(7L, 240L))
  est <- est_of(dc)
  set.seed(1)
  expect_sane_bootstrap(lb_bootstrap(est, n_samples = 12), est)

  # One huge hub against otherwise small degrees.
  dh <- user_fit(c("a", "b", "c"), degree = c(5000L, rep(4L, 239L)))
  esth <- est_of(dh)
  set.seed(1)
  expect_sane_bootstrap(lb_bootstrap(esth, n_samples = 12), esth)

  # Imputed degrees: NA in, median out, and the layer still runs.
  dn <- user_fit(c("a", "b", "c"))
  dn$degree[c(3L, 40L)] <- NA
  estn <- suppressWarnings(est_of(dn, impute_degree = TRUE))
  set.seed(1)
  expect_sane_bootstrap(lb_bootstrap(estn, n_samples = 12), estn)
})

test_that("A-LB16 a group present at only a handful of subjects", {
  # Study worlds are balanced by construction. Real ones have a level with a
  # dozen members, and the pair sets for that level fall under the 10-pair
  # floor -- which must yield a_g = 0 for that group, not a failure.
  d <- user_fit(c("a", "b", "c"), n = 300L)
  d$outcome[d$outcome == "c"] <- "a"
  d$outcome[seq(5L, 300L, by = 40L)] <- "c"         # ~8 subjects in group c
  tab <- table(d$outcome)
  expect_lt(min(tab), 15L)                          # precondition
  expect_gte(min(tab), 2L)
  est <- est_of(d)
  set.seed(1)
  b <- lb_bootstrap(est, n_samples = 15)
  expect_sane_bootstrap(b, est)
  # the thin group is a normal output of the fit, live or not
  expect_length(b$lb$a, length(est$estimate))
  expect_true(all(b$lb$a >= 0 & b$lb$a <= 0.99))
})

test_that("A-LB17 non-character ids and unsorted input rows", {
  # ids arrive as integers or factors as often as characters, and nothing
  # guarantees the data frame is already in recruitment order.
  d <- user_fit(c("a", "b", "c"))
  di <- d; di$id <- as.integer(di$id)
  di$recruiter_id <- suppressWarnings(as.integer(di$recruiter_id))
  di$recruiter_id[is.na(di$recruiter_id)] <- 0L     # seeds
  esti <- est_of(di)
  set.seed(1)
  expect_sane_bootstrap(lb_bootstrap(esti, n_samples = 12), esti)

  # rows shuffled: `time` still states the recruitment order, so the fit and
  # everything built on it must be INVARIANT to the order the rows arrived in.
  set.seed(99)
  ds <- d[sample.int(nrow(d)), ]
  ests <- est_of(ds)
  esta <- est_of(d)
  expect_equal(unname(ests$estimate), unname(esta$estimate))   # precondition
  set.seed(1); bs <- lb_bootstrap(ests, n_samples = 12)
  set.seed(1); ba <- lb_bootstrap(esta, n_samples = 12)
  expect_sane_bootstrap(bs, ests)
  # same fit, same seed, same replicate world: the SEs must agree exactly, and
  # the fitted latent layer with them
  expect_equal(bs$se, ba$se)
  expect_equal(bs$lb$a, ba$lb$a)
  expect_equal(bs$lb$r, ba$lb$r)
})

test_that("A-LB18 group order is consistent between the fit and the layer", {
  # THE ORDERING ASSUMPTION THE LATENT LAYER RESTS ON. `theta` carries NO
  # dimnames -- its row/column order is positional and is assumed to be
  # `levels(factor(fit$data$outcome))`, i.e. sorted. Every LB quantity is
  # indexed off that: the amplitude vector, the home posterior, the colour
  # index, the collapse. If the two ever disagreed, the layer would attach
  # each group's amplitude to a DIFFERENT group and there would be no error
  # anywhere -- just wrong standard errors.
  #
  # `y_hat` does carry names, so the two orderings can be cross-checked, and
  # that is what this pins.
  for (lv in list(c("a", "b", "c"),
                  c("c", "b", "a"),        # input order reversed
                  c("10", "2", "1"),       # numeric-looking: sorts as strings
                  c("B", "a", "C"))) {     # mixed case: locale-sensitive sort
    d <- user_fit(lv)
    est <- est_of(d)
    f <- est$fit
    lg <- levels(factor(f$data$outcome))
    expect_identical(names(f$y_hat), lg)
    expect_equal(nrow(f$theta), length(lg))
    expect_identical(names(est$estimate), lg)

    # and the layer's own vectors are in that same order
    set.seed(1)
    b <- lb_bootstrap(est, n_samples = 12)
    expect_identical(names(b$lb$a), lg)
    expect_identical(names(b$se), lg)
  }
})

test_that("A-LB19 a recruit preceding its recruiter is repaired, loudly", {
  # Recruitment order is a GUARANTEE of the simulator and only a CLAIM of the
  # user's data. The package's contract here is warn-and-repair, not refuse:
  # the recruit's time is moved forward to the recruiter's so the sample has a
  # well-defined order, with a warning naming rds_validate_tree(). That is
  # deliberate and documented, so this test pins the warning and the repair --
  # an earlier draft asserted a refusal and was simply wrong about the
  # contract.
  d <- user_fit(c("a", "b", "c"))
  ri <- match(d$recruiter_id[20L], d$id)
  d$time[20L] <- d$time[ri] - 1
  expect_warning(est <- est_of(d), "earlier than the recruiter")

  # repaired: the recruit now sits after its recruiter in the fitted frame
  fd <- est$fit$data
  pos <- match(c(d$id[20L], d$id[ri]), fd$id)
  expect_gt(pos[1], pos[2])

  # and the layer runs on the repaired tree
  set.seed(1)
  expect_sane_bootstrap(lb_bootstrap(est, n_samples = 12), est)
})
