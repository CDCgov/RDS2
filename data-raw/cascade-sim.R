# The cascade simulator, shared by the data-raw generators.
#
# Sourced by rdscascade.R (five studies of one population at p(HIV+) = 0.4)
# and rdssites.R (three sites of one country at differing prevalence). It
# defines the population model, the RDS crawl, and build(); the callers
# supply N, sample size, the cascade parameters, and the two RDS knobs.
#
# The cascade shape is always five states. What varies between callers is
# p(HIV+) and the three conditional step probabilities, which is why `shares`
# is a function here rather than the global constant it began as.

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
cascade_shares <- function(p_hiv, p_step) {
  p_step <- rep_len(p_step, 3L)
  out <- c(
    hiv_negative     = 1 - p_hiv,
    undiagnosed      = p_hiv * (1 - p_step[1]),
    diagnosed_no_art = p_hiv * p_step[1] * (1 - p_step[2]),
    art_unsuppressed = p_hiv * p_step[1] * p_step[2] * (1 - p_step[3]),
    art_suppressed   = p_hiv * p_step[1] * p_step[2] * p_step[3]
  )
  stopifnot(abs(sum(out) - 1) < 1e-12)
  out
}
m <- 5L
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
# Centred on the population share, so the OVERALL mean degree stays near
# `mean_degree` whatever the cascade composition and only the spread between
# groups changes. That centring is why this depends on `shares`.
centre_activity <- function(shares) {
  a <- c(0, 1.5, 1.2, 1.0, 0.7)
  a - sum(shares * a)
}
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

make_population <- function(N, activity, shares, activity_shape) {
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

build <- function(N, n_sample, activity, homophily, seed,
                  p_hiv = 0.4, p_step = 0.9, span_days = 270) {
  shares <- cascade_shares(p_hiv, p_step)
  activity_shape <- centre_activity(shares)
  set.seed(seed)
  pop <- make_population(N, activity_levels[[activity]], shares,
                         activity_shape)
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

