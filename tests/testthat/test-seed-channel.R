# The unified seed channel (R/seed-channel.R): four declarations, three
# transformations, one code path shared by both generators.
# LB_MIGRATION_PLAN.md section 2.

test_that(".seed_scheme resolves every declaration exactly once", {
  # weights present -> the parametric redraw, whichever sub-scheme survived
  # the tilt-feasibility check
  expect_equal(RDS2:::.seed_scheme("srs", TRUE, "tilted"), "tilted")
  expect_equal(RDS2:::.seed_scheme("ppd", TRUE, "srs"), "srs")
  expect_equal(RDS2:::.seed_scheme(NULL, TRUE, "tilted"), "tilted")

  # no weights -> the declaration decides
  expect_equal(RDS2:::.seed_scheme("convenience", FALSE, "tilted"), "convenience")
  expect_equal(RDS2:::.seed_scheme("fixed", FALSE, "tilted"), "fixed")

  # THE HAND-BUILT-FIT RULE, asserted rather than trusted: an absent
  # declaration is "fixed", never "convenience". Defaulting the other way
  # would silently start resampling seeds for every hand-built caller.
  expect_equal(RDS2:::.seed_scheme(NULL, FALSE, "tilted"), "fixed")

  # an unrecognised declaration errors instead of returning NULL
  expect_error(RDS2:::.seed_scheme("nonsense", FALSE, "tilted"),
               "unhandled seed_design")
})

test_that(".seed_channel arms behave as declared", {
  g <- c(1L, 1L, 2L, 2L, 3L)
  d <- c(10, 20, 30, 40, 50)
  w <- c(1, 2, 3, 4, 5)

  # "fixed": identity, and -- the load-bearing property -- CONSUMES NO RNG.
  set.seed(1); before <- .Random.seed
  f <- RDS2:::.seed_channel("fixed", g, d)
  out <- f()
  expect_identical(out$group, g)
  expect_identical(out$degree, d)
  expect_null(out$w)
  expect_identical(.Random.seed, before)

  # "convenience": k-of-k with replacement, tuples intact, no weights
  set.seed(2)
  cf <- RDS2:::.seed_channel("convenience", g, d)
  o <- cf()
  expect_length(o$group, length(g))
  expect_null(o$w)
  # every drawn (group, degree) pair is an OBSERVED seed tuple -- the tuple
  # rides intact, so a group never acquires another group's degree
  obs <- paste(g, d)
  expect_true(all(paste(o$group, o$degree) %in% obs))
  # and the pairing is preserved index-for-index
  idx <- match(paste(o$group, o$degree), obs)
  expect_equal(o$group, g[idx])
  expect_equal(o$degree, d[idx])

  # "tilted": same resample, weights ride with the tuple
  set.seed(3)
  tf <- RDS2:::.seed_channel("tilted", g, d, seed_slot_w = w,
                             p_tilt = rep(1 / 5, 5))
  ot <- tf()
  expect_length(ot$w, length(g))
  it <- match(paste(ot$group, ot$degree), obs)
  expect_equal(ot$w, w[it])

  # unhandled scheme errors, never silently returns NULL
  expect_error(RDS2:::.seed_channel("bogus", g, d), "unhandled seed channel")
})

test_that("convenience actually moves the seeds, fixed does not", {
  g <- c(1L, 1L, 2L, 2L, 3L, 3L, 1L, 2L)
  d <- c(10, 20, 30, 40, 50, 60, 70, 80)
  set.seed(11)
  cf <- RDS2:::.seed_channel("convenience", g, d)
  draws <- replicate(50, paste(cf()$group, collapse = ""), simplify = TRUE)
  expect_gt(length(unique(draws)), 1L)      # precondition: it varies

  ff <- RDS2:::.seed_channel("fixed", g, d)
  fdraws <- replicate(50, paste(ff()$group, collapse = ""), simplify = TRUE)
  expect_equal(length(unique(fdraws)), 1L)
})

test_that("the channel is reproducible under set.seed", {
  g <- c(1L, 2L, 1L, 3L, 2L); d <- c(5, 6, 7, 8, 9)
  cf <- RDS2:::.seed_channel("convenience", g, d)
  set.seed(99); a <- replicate(10, cf()$group)
  set.seed(99); b <- replicate(10, cf()$group)
  expect_identical(a, b)
})

# --------------------------------------------------------------------------
# End to end through hcg_replicates: the declaration reaches the generator.
# --------------------------------------------------------------------------

make_fit <- function(n = 160L, n_seed = 12L, seed = 7L, declared = NULL) {
  set.seed(seed)
  id <- as.character(seq_len(n))
  rid <- character(n)
  rid[seq_len(n_seed)] <- "seed"
  for (i in (n_seed + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  outcome <- factor(sample(c("a", "b"), n, TRUE, prob = c(0.6, 0.4)))
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:25, n, TRUE),
                  outcome = outcome, stringsAsFactors = FALSE)
  fit <- list(
    theta = matrix(c(0.7, 0.3, 0.35, 0.65), 2, 2, byrow = TRUE),
    y_hat = c(0.6, 0.4),
    group_size = c(600, 400),
    weights = rep(1, n),
    data = d
  )
  fit$seed_design_declared <- declared
  fit
}

test_that("an undeclared hand-built fit keeps its observed seed groups", {
  # NOTE what "fixed" does and does not fix. The engine's long-standing seed
  # model keeps each seed's observed GROUP and redraws its DEGREE size-biased
  # from that group's observed pool (hcg-replicates.R, the seed_groups =
  # "observed" branch). So the conditional mode conditions on the seed groups,
  # not on the seed degrees. That is pre-existing behaviour, unchanged here.
  fit <- make_fit()
  seed_rows <- which(!(fit$data$recruiter_id %in% fit$data$id))
  expect_gt(length(seed_rows), 0L)          # precondition

  set.seed(5)
  reps <- hcg_replicates(fit, n_samples = 6, fun = function(b) b,
                         allow_unidentified = TRUE)
  for (b in reps) {
    expect_equal(as.character(b$outcome)[seed_rows],
                 as.character(fit$data$outcome)[seed_rows])
  }
  # precondition for the contrast below: degrees DO move under fixed too
  degs <- vapply(reps, function(b) paste(b$degree[seed_rows], collapse = ","),
                 character(1))
  expect_gt(length(unique(degs)), 1L)
})

test_that("a convenience declaration redraws them, from the observed tuples", {
  fit <- make_fit(declared = "convenience")
  seed_rows <- which(!(fit$data$recruiter_id %in% fit$data$id))
  obs <- paste(as.character(fit$data$outcome)[seed_rows],
               fit$data$degree[seed_rows])

  set.seed(5)
  reps <- hcg_replicates(fit, n_samples = 8, fun = function(b) b,
                         allow_unidentified = TRUE)
  moved <- FALSE
  for (b in reps) {
    drawn <- paste(as.character(b$outcome)[seed_rows], b$degree[seed_rows])
    expect_true(all(drawn %in% obs))        # tuples stay intact
    if (!identical(drawn, obs)) moved <- TRUE
    # no seed_weights column: convenience declares no design
    expect_null(b$seed_weights)
  }
  expect_true(moved)                        # precondition: it actually moved
})

test_that("declaring fixed reproduces the undeclared draws bit for bit", {
  # The bit-identity contract the retained "fixed" level exists to protect.
  f_null <- make_fit(declared = NULL)
  f_fix <- make_fit(declared = "fixed")
  set.seed(21)
  a <- hcg_replicates(f_null, n_samples = 5, fun = function(b) b,
                      allow_unidentified = TRUE)
  set.seed(21)
  b <- hcg_replicates(f_fix, n_samples = 5, fun = function(b) b,
                      allow_unidentified = TRUE)
  expect_identical(a, b)
})

test_that("the declaration survives the bootstrap generator hop, both methods", {
  # REGRESSION. rds_bootstrap() does not hand hcg_replicates() the estimate:
  # it builds a generating fit first. The HCG path returns estimate$fit
  # unchanged, but .ss_generator() CONSTRUCTS one, and until 2026-08-05 it
  # forwarded the declaration only when seed weights existed. With
  # "convenience" as the new default, an SS estimate declared "fixed" got a
  # generator declaring "convenience" and its seeds were resampled in every
  # replicate -- the user's conditional declaration silently overridden.
  set.seed(31)
  n <- 260L; ns <- 14L
  id <- as.character(seq_len(n)); rid <- character(n); rid[seq_len(ns)] <- "seed"
  for (i in (ns + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:30, n, TRUE),
                  outcome = sample(c("a", "b", "c"), n, TRUE),
                  time = seq_len(n), stringsAsFactors = FALSE)

  for (meth in c("hcg", "ss")) {
    for (sd in c("convenience", "fixed")) {
      est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                          method = meth, population_size = 5000,
                          seed_design = sd)
      expect_identical(est$seed_design_declared, sd)
      gen <- RDS2:::.bootstrap_generator(est)
      expect_identical(gen$seed_design_declared, sd,
                       info = paste(meth, sd))
    }
  }
})

test_that("a declared-fixed SS estimate does not resample its seeds", {
  # The behavioural half of the regression above: the declaration reaching the
  # generator has to actually stop the redraw.
  set.seed(31)
  n <- 260L; ns <- 14L
  id <- as.character(seq_len(n)); rid <- character(n); rid[seq_len(ns)] <- "seed"
  for (i in (ns + 1L):n) rid[i] <- id[sample.int(i - 1L, 1L)]
  d <- data.frame(id = id, recruiter_id = rid, degree = sample(3:30, n, TRUE),
                  outcome = sample(c("a", "b", "c"), n, TRUE),
                  time = seq_len(n), stringsAsFactors = FALSE)
  est <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                      method = "ss", population_size = 5000,
                      seed_design = "fixed")
  gen <- RDS2:::.bootstrap_generator(est)
  sr <- which(!(gen$data$recruiter_id %in% gen$data$id))
  expect_gt(length(sr), 0L)                       # precondition
  set.seed(4)
  reps <- hcg_replicates(gen, n_samples = 6, fun = function(b) b,
                         allow_unidentified = TRUE)
  for (b in reps) {
    expect_equal(as.character(b$outcome)[sr],
                 as.character(gen$data$outcome)[sr])
  }

  # and the contrast: declared convenience DOES move them
  est_c <- rds_estimate(outcome, id, recruiter_id, degree, time, data = d,
                        method = "ss", population_size = 5000,
                        seed_design = "convenience")
  gen_c <- RDS2:::.bootstrap_generator(est_c)
  set.seed(4)
  reps_c <- hcg_replicates(gen_c, n_samples = 6, fun = function(b) b,
                           allow_unidentified = TRUE)
  moved <- vapply(reps_c, function(b)
    !identical(as.character(b$outcome)[sr],
               as.character(gen_c$data$outcome)[sr]), logical(1))
  expect_true(any(moved))
})

test_that("a redraw scheme refuses the seed-group model", {
  fit <- make_fit(declared = "convenience")
  expect_error(
    hcg_replicates(fit, n_samples = 2, fun = function(b) b,
                   allow_unidentified = TRUE, seed_groups = "yhat"),
    "seed_groups")
})

test_that("both engines honour the drawn seed tuples identically", {
  # The compiled engine takes the seed draw as `seed_fixed_degree` and uses it
  # only when positive (src/hcg_boot_draw.cpp:97). If it ignored the supplied
  # degree and redrew from the pool, the convenience channel's DEGREE
  # component would be silently discarded under the default engine -- the
  # channel would move seed groups and nothing else, on the path almost every
  # user takes. Reading the C++ is not proof the two agree; this is.
  #
  # The seed slots are drawn in R, before either engine runs, so at a matched
  # seed the seed ROWS must be identical across engines even though the tree
  # draw consumes RNG differently afterwards.
  fit <- make_fit(declared = "convenience")
  d <- fit$data
  sr <- which(!(d$recruiter_id %in% d$id))
  expect_gt(length(sr), 1L)                        # precondition

  seed_rows_of <- function(engine) {
    set.seed(4242)
    reps <- hcg_replicates(fit, n_samples = 5, fun = function(b) b,
                           allow_unidentified = TRUE, engine = engine)
    lapply(reps, function(b)
      data.frame(outcome = as.character(b$outcome)[sr],
                 degree = b$degree[sr], stringsAsFactors = FALSE))
  }
  expect_identical(seed_rows_of("r"), seed_rows_of("cpp"))

  # PRECONDITION: the drawn degrees are not all equal to the observed ones,
  # i.e. the resample really did move degrees -- otherwise the two engines
  # would agree trivially by both leaving them alone.
  got <- seed_rows_of("cpp")
  moved <- vapply(got, function(x) !identical(x$degree, d$degree[sr]),
                  logical(1))
  expect_true(any(moved))

  # and every drawn degree is an observed SEED degree, not a pool draw from
  # the wider group -- the tuple rode intact through the compiled path too
  for (x in got) expect_true(all(x$degree %in% d$degree[sr]))
})

test_that("a seeded (tilted) fit also survives the compiled path intact", {
  fit <- make_fit(declared = "ppd")
  d <- fit$data
  sr <- which(!(d$recruiter_id %in% d$id))
  sw <- rep(NA_real_, nrow(d)); sw[sr] <- 1 / d$degree[sr]
  fit$seed_weights <- sw

  both <- lapply(c("r", "cpp"), function(eng) {
    set.seed(77)
    reps <- suppressMessages(
      hcg_replicates(fit, n_samples = 4, fun = function(b) b,
                     allow_unidentified = TRUE, engine = eng))
    lapply(reps, function(b)
      data.frame(outcome = as.character(b$outcome)[sr],
                 degree = b$degree[sr],
                 w = b$seed_weights[sr], stringsAsFactors = FALSE))
  })
  expect_identical(both[[1]], both[[2]])
})
