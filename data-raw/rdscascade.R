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
# script deliberately does not wait for it: it needs a custom flow matrix,
# which the lambda knob in the prototype simulator cannot express.
#
# The population model, the crawl and build() live in cascade-sim.R, shared
# with rdssites.R. This file is the five studies and their seed screening.

suppressMessages(devtools::load_all("."))

set.seed(20260729)

source("data-raw/cascade-sim.R")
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
  truth <- sum(cascade_shares(0.4, 0.9)[2:5])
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
cat("\nnominal:\n"); print(round(cascade_shares(0.4, 0.9), 4))
