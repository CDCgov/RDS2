# Generates the rdscascade* example datasets. Run from the package root:
#
#     Rscript data-raw/rdscascade.R
#
# Five simulated RDS studies of an HIV care cascade, drawn from a homophily
# configuration graph so that the truth is known by construction. Everything
# here is deterministic given the seeds below; re-running reproduces the
# shipped .rda files byte for byte.
#
# Phase 5 promotes a general simulate_hcg() to the package's public API. This
# script deliberately does not wait for it: it needs a custom flow matrix (see
# "Homophily" below), which the lambda knob in the prototype simulator cannot
# express, and data-raw scripts are allowed to be self-contained.

suppressMessages(devtools::load_all("."))

set.seed(20260729)

# ---- the cascade -----------------------------------------------------------
#
# The 95-95-95 targets as a five-state cascade, at p(HIV+) = 0.4 with each
# conditional step at 0.9:
#
#   HIV-                     0.6000
#   HIV+ undiagnosed         0.0400  = .4 * .1
#   HIV+ diagnosed, no ART   0.0360  = .4 * .9 * .1
#   HIV+ on ART, unsupp.     0.0324  = .4 * .9 * .9 * .1
#   HIV+ on ART, suppressed  0.2916  = .4 * .9^3
#
# Note the shape this gives: two large groups and three small ones. At n = 500
# the smallest expected cell is about 16 subjects, which is above
# rds_estimate()'s rare-group pooling threshold, so the datasets exercise a
# five-group transition matrix rather than a silently pooled one.
p_hiv <- 0.4
p_step <- 0.9
shares <- c(
  hiv_negative     = 1 - p_hiv,
  undiagnosed      = p_hiv * (1 - p_step),
  diagnosed_no_art = p_hiv * p_step * (1 - p_step),
  art_unsuppressed = p_hiv * p_step * p_step * (1 - p_step),
  art_suppressed   = p_hiv * p_step^3
)
stopifnot(abs(sum(shares) - 1) < 1e-12)
m <- length(shares)
cascade_levels <- c("HIV-", "HIV+ undiagnosed", "HIV+ diagnosed, no ART",
                    "HIV+ on ART, unsuppressed", "HIV+ on ART, suppressed")

is_positive <- c(FALSE, TRUE, TRUE, TRUE, TRUE)   # HIV status
is_in_care  <- c(FALSE, FALSE, FALSE, TRUE, TRUE) # on ART

# ---- differential activity -------------------------------------------------
#
# Degrees are lognormal with a group-specific meanlog, so mean degree differs
# by cascade state. The gradient runs downward through the cascade -- the
# undiagnosed have the largest networks, the virally suppressed the smallest --
# which is the classic RDS confound: without weighting, the raw sample
# over-represents HIV+ people because they are reached more often.
#
# EVERY HIV+ STATE SITS ABOVE HIV-, with the cascade modulating within, rather
# than the gradient running down to meet HIV- at the bottom. The first version
# did the latter (0, 1.0, 0.7, 0.4, 0.1) and it made the headline demonstration
# nearly invisible: the suppressed state is 72.9% of all HIV+ people and sat
# level with HIV-, so the HIV+/HIV- mean degree ratio reached only 1.27 at the
# highest activity setting even though the undiagnosed had 2.05x the degree of
# the suppressed. The confound was real across the five cascade states and
# absent in the collapsed HIV+/HIV- view that most examples use.
#
# It is also the more defensible claim: HIV+ status correlates with network
# size in key populations regardless of care stage, and engagement in care
# modulates that rather than erasing it.
#
# The offsets are centred on the population share so that the OVERALL mean
# degree stays near `mean_degree` whatever the activity level, and only the
# spread between groups changes.
sdlog <- 0.7
mean_degree <- 10
mu0 <- log(mean_degree) - sdlog^2 / 2
activity_shape <- c(0, 1.5, 1.2, 1.0, 0.7)
activity_shape <- activity_shape - sum(shares * activity_shape)
activity_levels <- c(none = 0, low = 0.25, moderate = 0.5, high = 0.8)

# ---- homophily -------------------------------------------------------------
#
# Two nested blocks, not a single knob over all five states. Applying homophily
# uniformly to the cascade would assert that virally suppressed people
# preferentially know virally suppressed people *as such*, which is not a
# claim anyone would want to make. Instead:
#
#   * clustering on HIV STATUS  (h): HIV+ people know HIV+ people;
#   * milder clustering IN CARE (h/2): people on ART know people on ART,
#     through clinics and support networks.
#
# The pattern matrix is P_ij = 1 + h*[same status] + (h/2)*[both in care].
# It is then scaled to a valid HCG flow: F = diag(d) P diag(d) with
# rowSums(F) = E, the per-group edge totals. That is a symmetric matrix-scaling
# (DAD) problem, solved by the fixed point d <- E / (P d). At h = 0 it has the
# closed form d_i = E_i / sqrt(sum(E)), giving F = E E' / sum(E) -- exactly
# proportional mixing -- so the h = 0 datasets reproduce the no-homophily case
# of the prototype simulator.
# Chosen against the DESIGN EFFECT, not against h, because h is not
# interpretable and deff is what a user feels. Measured on the top scenario
# (N = 1e5, activity high), 10 replicate datasets per level at B = 150:
#
#   h     0.00  0.30  0.45  0.60  0.80  1.00  1.50
#   lam2  0.000 0.143 0.200 0.250 0.307 0.356 0.453
#   deff  1.68  2.12  2.22  2.40  2.49  2.81  3.08
#
# h = 0.9 puts the hardest dataset at deff ~2.65 -- clearly above the others,
# still comfortably inside the range where studies/bootstrap finds the
# estimator well calibrated. h = 1.5 gave 3.08, which is more of a stress case
# than an example. Note deff is 1.68 at h = 0 from differential activity
# alone, so homophily contributes about a unit here, not the whole of it.
#
# `low` is 0.45 rather than 0.6 to keep the ladder evenly spaced in lambda2
# (0.00 / 0.20 / 0.36) now that the top has come down; at 0.6 the top two
# levels sat at 0.250 and 0.356, which is too close to read as distinct.
homophily_levels <- c(none = 0, low = 0.45, moderate = 0.9)

homophily_pattern <- function(h) {
  same_status <- outer(is_positive, is_positive, "==")
  both_care <- outer(is_in_care, is_in_care, "&")
  1 + h * same_status + (h / 2) * both_care
}

# Symmetric scaling to prescribed row sums. Returns F, symmetric, with
# rowSums(F) == E, which is what makes theta = F/E an HCG-consistent
# transition matrix.
scale_to_edge_totals <- function(P, E, tol = 1e-12, max_it = 10000L) {
  # The undamped fixed point d <- E / (P d) oscillates with period two on this
  # pattern and does not converge; the geometric-mean update below is the
  # standard symmetric Sinkhorn and does. Same fixed point either way.
  d <- E / sqrt(sum(E))
  resid <- Inf
  for (i in seq_len(max_it)) {
    d <- sqrt(d * E / as.vector(P %*% d))
    resid <- max(abs(d * as.vector(P %*% d) - E)) / max(E)
    if (resid < tol) break
  }
  if (!(resid < tol)) {
    stop(sprintf("flow scaling did not converge (residual %.2e)", resid))
  }
  flow <- outer(d, d) * P
  stopifnot(max(abs(rowSums(flow) - E)) < 1e-6 * max(E),
            max(abs(flow - t(flow))) < 1e-9 * max(flow))
  flow
}

# ---- population ------------------------------------------------------------

# Largest-remainder rounding so the group sizes sum to N exactly.
allocate <- function(N, shares) {
  raw <- N * shares
  out <- floor(raw)
  short <- N - sum(out)
  if (short > 0) {
    take <- order(raw - out, decreasing = TRUE)[seq_len(short)]
    out[take] <- out[take] + 1L
  }
  stopifnot(sum(out) == N)
  as.integer(out)
}

make_population <- function(N, activity) {
  size <- allocate(N, shares)
  group <- rep(seq_len(m), size)
  meanlog <- mu0 + activity * activity_shape
  degree <- unlist(lapply(seq_len(m), function(g) {
    pmax(1, round(rlnorm(size[g], meanlog[g], sdlog)))
  }))
  # Age, correlated with degree: bigger networks skew younger. Independent of
  # the cascade GIVEN degree -- but because degree differs by cascade state,
  # age still ends up marginally associated with HIV status, which is the
  # honest consequence and is documented rather than removed.
  ld <- log(degree)
  age <- round(32 - 6 * (ld - mean(ld)) + rnorm(length(ld), 0, 8))
  age <- pmin(70, pmax(18, age))
  list(size = size, group = group, degree = degree, age = age)
}

# ---- the RDS crawl ---------------------------------------------------------
#
# Seeds are drawn degree-biased from the whole population; each recruit's
# cascade state comes from a Markov step on theta and the person from that
# state's members, degree-biased.
#
# The (state, person) pair is drawn jointly and REJECTED if the person is
# already sampled -- not redrawn within the state. That distinction matters:
# rejection makes the effective state distribution depletion-weighted, which
# is precisely the successive-sampling structure the HCG estimator models.
# Redrawing only the person would leave the state distribution undepleted and
# generate data the estimator is not fitting.
crawl <- function(pop, n_sample, theta, n_seeds = 10L, max_coupons = 3L) {
  N <- length(pop$group)
  sampled <- rep(FALSE, N)
  subject <- integer(n_sample)
  recruiter <- character(n_sample)
  n_recruits <- integer(n_sample)
  members <- split(seq_len(N), pop$group)

  seeds <- sample(seq_len(N), n_seeds, prob = pop$degree)
  subject[seq_len(n_seeds)] <- seeds
  recruiter[seq_len(n_seeds)] <- "seed"
  sampled[seeds] <- TRUE

  for (i in (n_seeds + 1L):n_sample) {
    repeat {
      open <- which(n_recruits[seq_len(i - 1L)] < max_coupons)
      pos <- if (length(open) == 1L) open else sample(open, 1L)
      from <- pop$group[subject[pos]]
      found <- FALSE
      for (try in seq_len(500L)) {
        target <- sample.int(m, 1L, prob = theta[from, ])
        pool <- members[[target]]
        pick <- pool[sample.int(length(pool), 1L, prob = pop$degree[pool])]
        if (!sampled[pick]) { found <- TRUE; break }
      }
      if (found) break
    }
    subject[i] <- pick
    recruiter[i] <- as.character(subject[pos])
    n_recruits[pos] <- n_recruits[pos] + 1L
    sampled[pick] <- TRUE
  }
  list(subject = subject, recruiter = recruiter)
}

# ---- assembling one study --------------------------------------------------

build <- function(N, n_sample, activity, homophily, seed, span_days = 270) {
  set.seed(seed)
  pop <- make_population(N, activity_levels[[activity]])
  edge_totals <- vapply(seq_len(m), function(g) sum(pop$degree[pop$group == g]),
                        numeric(1))
  flow <- scale_to_edge_totals(homophily_pattern(homophily_levels[[homophily]]),
                               edge_totals)
  theta <- flow / rowSums(flow)
  walk <- crawl(pop, n_sample, theta)

  idx <- walk$subject
  g <- pop$group[idx]

  # Recruitment dates. Interviews arrive as a Poisson process over the field
  # period and are recorded to the day, so timestamps TIE heavily -- which is
  # the realistic case, and the one where sorting on time alone would put
  # recruits above their recruiters.
  gaps <- rexp(n_sample, rate = n_sample / span_days)
  day <- floor(cumsum(gaps))
  time <- as.Date("2024-03-04") + day

  # Each indicator is NA exactly where the question does not apply, and the
  # applicability rules are not all the same:
  #
  #   diagnosed  -- asked of everyone HIV+.
  #   on_art     -- asked of the DIAGNOSED. You cannot be on treatment for a
  #                 diagnosis you do not have.
  #   suppressed -- measured on everyone HIV+, not only the treated. A viral
  #                 load is drawn from every diagnosed patient in a real
  #                 survey, and an untreated person is essentially never
  #                 suppressed, so the answer is "No" rather than missing.
  #                 (This also makes the third 95 report the way UNAIDS does:
  #                 suppression among ALL people living with HIV, 0.9^3 =
  #                 0.729 here, rather than among the treated subset.)
  #
  # Factors with labels, not 0/1 integers: rds_estimate() decides the estimand
  # from the DECLARED TYPE, so a labelled factor asks for prevalences without
  # a factor() wrapper at the call site, and prints as words. Affirmative level
  # LAST in each pair -- that keeps the 0/1 semantics these replace, makes the
  # binary diagnostic plots show the affirmative rather than its complement,
  # and gives glm() the negative level as its reference.
  yesno <- function(value, keep) {
    factor(ifelse(keep, ifelse(value, "Yes", "No"), NA_character_),
           levels = c("No", "Yes"))
  }
  is_pos <- is_positive[g]
  hiv <- factor(ifelse(is_pos, "Positive", "Negative"),
                levels = c("Negative", "Positive"))
  diagnosed <- yesno(g >= 3L, is_pos)
  on_art <- yesno(g >= 4L, g >= 3L)
  suppressed <- yesno(g == 5L, is_pos)

  dat <- data.frame(
    id = as.character(idx),
    recruiter_id = walk$recruiter,
    degree = pop$degree[idx],
    time = time,
    age = pop$age[idx],
    hiv = hiv,
    diagnosed = diagnosed,
    on_art = on_art,
    suppressed = suppressed,
    cascade = factor(cascade_levels[g], levels = cascade_levels),
    stringsAsFactors = FALSE
  )
  rownames(dat) <- NULL

  truth <- data.frame(
    N = N, n = n_sample, fraction = n_sample / N,
    activity = activity, homophily = homophily,
    group = cascade_levels,
    share = pop$size / N,
    mean_degree = vapply(seq_len(m),
                         function(k) mean(pop$degree[pop$group == k]),
                         numeric(1)),
    stringsAsFactors = FALSE
  )
  list(data = dat, truth = truth)
}

# ---- the five studies ------------------------------------------------------
#
# N, differential activity and homophily step up together, so each dataset is
# one coherent scenario rather than a cell of a factorial design. Sampling
# fractions run 0.50 down to 0.005, which is the span over which the
# finite-population correction goes from dominant to negligible.
# All five constants per scenario come from one pilot pass: 30 replicate
# studies per scenario at B = 150, under exactly the settings above. `sd` is
# the HCG estimator's sampling SD; `naive_mean` / `naive_sd` describe the
# unweighted sample prevalence. Both feed the seed selection below. The pilot
# also recorded, for the help page:
#
#   N        deg ratio  naive   HCG     bias     deff
#   1000     0.98       0.3963  0.3995  -0.0005  1.61
#   2500     1.23       0.4438  0.4005  +0.0005  1.53
#   5000     1.55       0.4936  0.3946  -0.0054  1.98
#   10000    2.03       0.5581  0.4005  +0.0005  2.01
#   100000   2.02       0.5777  0.3975  -0.0025  2.64
#
# "deg ratio" is the population HIV+/HIV- mean degree ratio -- the sole driver
# of the naive estimate's bias. Homophily does not appear in it at all, and
# should not: homophily inflates VARIANCE, which is what the deff column
# tracks. Rerun data-raw/ pilot if any generating setting changes.
spec <- list(
  list(name = "rdscascade1000",   N = 1000L,   activity = "none",
       homophily = "none",     sd = 0.0192,
       naive_mean = 0.3963, naive_sd = 0.0139),
  list(name = "rdscascade2500",   N = 2500L,   activity = "low",
       homophily = "none",     sd = 0.0251,
       naive_mean = 0.4438, naive_sd = 0.0154),
  list(name = "rdscascade5000",   N = 5000L,   activity = "moderate",
       homophily = "low",      sd = 0.0314,
       naive_mean = 0.4936, naive_sd = 0.0229),
  list(name = "rdscascade10000",  N = 10000L,  activity = "high",
       homophily = "low",      sd = 0.0314,
       naive_mean = 0.5581, naive_sd = 0.0264),
  list(name = "rdscascade100k",   N = 100000L, activity = "high",
       homophily = "moderate", sd = 0.0385,
       naive_mean = 0.5777, naive_sd = 0.0287)
)

n_sample <- 500L

# ---- choosing the seeds ----------------------------------------------------
#
# THESE ARE NOT ARBITRARY DRAWS, and the difference matters enough to state
# twice (here and in the help page).
#
# Each study is the first draw, scanning seeds in a fixed order, that is
# TYPICAL in both of the respects a reader will look at:
#
#   * the HCG estimate of HIV prevalence within one sampling SD of the truth
#     (`sd` above), so the worked examples do not open on a tail draw that
#     reads as a broken estimator -- the first unscreened generation shipped
#     draws 2.0 and 1.4 SD high; and
#   * the UNWEIGHTED sample prevalence within one SD of its scenario mean
#     (`naive_mean` / `naive_sd`), so the size-bias confound each scenario is
#     built to demonstrate is actually visible -- the first screened
#     generation drew a 100k sample whose naive estimate happened to land on
#     the truth, making high differential activity look inconsequential.
#
# The estimator is unbiased here -- measured bias over the pilot replicates is
# at most 0.005 in every scenario, on both the collapsed HIV analysis and the
# full five-state cascade -- so this selects for representativeness, not for
# accuracy.
#
# CONSEQUENCE: these datasets are centred by construction and must not be used
# to assess the estimator's variability or interval coverage. Simulate fresh
# draws for that; this script's build() is the way to do it.
pick_seed <- function(N, activity, homophily, sd, naive_mean, naive_sd,
                      candidates = 101:400) {
  truth <- sum(shares[2:5])
  for (s in candidates) {
    built <- build(N, n_sample, activity, homophily, s)
    if (abs(mean(built$data$hiv == "Positive") - naive_mean) > naive_sd) next
    est <- try(suppressMessages(suppressWarnings(
      rds_estimate(hiv, data = built$data, population_size = N))),
      silent = TRUE)
    if (inherits(est, "try-error")) next
    if (abs(est$estimate[["Positive"]] - truth) <= sd) return(s)
  }
  stop("no typical seed found for N = ", N)
}

truth_rows <- list()
for (s in spec) {
  s$seed <- pick_seed(s$N, s$activity, s$homophily, s$sd,
                      s$naive_mean, s$naive_sd)
  built <- build(s$N, n_sample, s$activity, s$homophily, s$seed)
  assign(s$name, built$data)
  truth_rows[[s$name]] <- cbind(dataset = s$name, built$truth)
  save(list = s$name, file = file.path("data", paste0(s$name, ".rda")),
       compress = "xz", version = 2)
  cat(sprintf("%-16s N=%6d f=%.3f  activity=%-8s homophily=%-8s  n=%d  seed=%d\n",
              s$name, s$N, n_sample / s$N, s$activity, s$homophily,
              nrow(built$data), s$seed))
}

rdscascade_truth <- do.call(rbind, truth_rows)
rownames(rdscascade_truth) <- NULL
save(rdscascade_truth, file = "data/rdscascade_truth.rda", compress = "xz",
     version = 2)

cat("\nrealized population shares (should be near the nominal cascade):\n")
print(round(xtabs(share ~ dataset + group, rdscascade_truth), 4))
cat("\nnominal:\n"); print(round(shares, 4))
