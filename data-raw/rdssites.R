# Generates the rdswest / rdsnorth / rdseast example datasets. Run from the
# package root:
#
#     Rscript data-raw/rdssites.R
#
# Three RDS studies in three regions of ONE country, built to make the pooling
# weight a live question. The rdscascade* studies cannot: they are five draws
# from populations that all sit at p(HIV+) = 0.4, so a site's population and
# its HIV-positive population are very nearly proportional and it does not
# matter which you pool by.
#
# Here they are not proportional, because prevalence and population size run
# in OPPOSITE directions:
#
#   site       N       prevalence   HIV+ population   share of N   share of HIV+
#   rdswest    12000   0.08          960              0.686        0.394
#   rdsnorth    4000   0.20          800              0.229        0.329
#   rdseast     1500   0.45          675              0.086        0.277
#
# West is a large, generalised-epidemic region with a strong treatment
# programme; east is a small region with a concentrated epidemic and a weak
# one. Weighting the second 95 by population says 0.897; weighting it by the
# people the indicator is actually about says 0.820. The second is right, and
# the difference is the reason these datasets exist.
#
# The simulator is shared with rdscascade.R; only the cascade parameters and
# the two RDS knobs differ per site.

suppressMessages(devtools::load_all("."))

set.seed(20260730)

source("data-raw/cascade-sim.R")

# ---- the three sites -------------------------------------------------------
#
# DIFFERENTIAL ACTIVITY is held at "moderate" everywhere. It is the knob that
# biases the unweighted estimate, so varying it would confound the thing these
# datasets exist to show -- a reader could not tell whether a site's
# naive-versus-weighted gap came from its epidemiology or its network. Held
# fixed, the three sites differ only in size, prevalence and programme
# performance.
#
# HOMOPHILY does vary, because it inflates VARIANCE and leaves the expected
# estimate alone, so it cannot confound the point estimates. East gets
# "moderate": a concentrated epidemic is a more clustered network, and east
# has the largest HIV-positive subsample to carry it. West gets "low" -- its
# HIV-positive group is the thinnest, and the extra design effect would be
# paid where there is least information to pay it with.
#
# The consequence is a second, honest lesson: east contributes the most
# information per person and the widest interval.
#
# The deeper cascade states are THIN in west (p(HIV+) = 0.08 split five ways
# leaves under a percent in the bottom states, a handful of subjects at
# n = 600). That is deliberate and left as is: rare-group pooling handles it
# for the transition fit, and these datasets are for pooling questions, where
# `hiv` and `diagnosed` are the variables of interest. Use rdscascade* when
# the full five-state cascade is the subject.
sites <- list(
  list(name = "rdswest",  N = 12000L, n = 600L, p_hiv = 0.08,
       p_step = c(0.95, 0.92, 0.90), activity = "moderate",
       homophily = "low"),
  list(name = "rdsnorth", N = 4000L,  n = 500L, p_hiv = 0.20,
       p_step = c(0.85, 0.85, 0.85), activity = "moderate",
       homophily = "low"),
  list(name = "rdseast",  N = 1500L,  n = 400L, p_hiv = 0.45,
       p_step = c(0.60, 0.70, 0.80), activity = "moderate",
       homophily = "moderate")
)

# ---- choosing the seeds ----------------------------------------------------
#
# Same intent as rdscascade.R: ship a TYPICAL draw rather than a lucky one.
# The criterion here is simpler because these datasets are not used to make
# claims about estimator accuracy -- the first seed whose HCG estimate of
# p(HIV+) lands within `tol` of the truth, in relative terms, so the tolerance
# means the same thing at 0.08 as at 0.45.
#
# As with rdscascade*, this rejects tail draws rather than inconvenient ones,
# and the same warning applies: DO NOT use these datasets to assess estimator
# variability or interval coverage. They are centred by construction.
pick_seed <- function(site, tol = 0.06, tries = 200L) {
  for (s in seq_len(tries)) {
    built <- build(site$N, site$n, site$activity, site$homophily, seed = s,
                   p_hiv = site$p_hiv, p_step = site$p_step)
    est <- suppressWarnings(suppressMessages(
      rds_estimate(hiv, data = built$data, population_size = site$N)))
    got <- est$estimate[["Positive"]]
    if (abs(got - site$p_hiv) / site$p_hiv <= tol) return(s)
  }
  stop("no typical seed found for ", site$name)
}

truth_rows <- list()
for (s in sites) {
  s$seed <- pick_seed(s)
  built <- build(s$N, s$n, s$activity, s$homophily, seed = s$seed,
                 p_hiv = s$p_hiv, p_step = s$p_step)
  assign(s$name, built$data)
  tr <- cbind(dataset = s$name, built$truth)
  tr$p_hiv <- s$p_hiv
  truth_rows[[s$name]] <- tr
  save(list = s$name, file = file.path("data", paste0(s$name, ".rda")),
       compress = "xz", version = 2)
  cat(sprintf("%-9s N=%6d n=%3d f=%.3f  p(HIV+)=%.2f  homophily=%-8s seed=%d\n",
              s$name, s$N, s$n, s$n / s$N, s$p_hiv, s$homophily, s$seed))
}

rdssites_truth <- do.call(rbind, truth_rows)
rownames(rdssites_truth) <- NULL
save(rdssites_truth, file = "data/rdssites_truth.rda", compress = "xz",
     version = 2)

# ---- the property these datasets exist for ---------------------------------
cat("\npopulation vs HIV-positive population:\n")
pos <- vapply(sites, function(s) s$N * s$p_hiv, numeric(1))
Ns <- vapply(sites, function(s) as.numeric(s$N), numeric(1))
dx <- vapply(sites, function(s) s$p_step[1], numeric(1))
names(pos) <- names(Ns) <- names(dx) <- vapply(sites, `[[`, "", "name")
print(round(rbind(N = Ns, `HIV+` = pos, `share of N` = Ns / sum(Ns),
                  `share of HIV+` = pos / sum(pos)), 4))
cat(sprintf("\nsecond 95 pooled by population      : %.4f\n", sum(Ns * dx) / sum(Ns)))
cat(sprintf("second 95 pooled by HIV+ population : %.4f\n", sum(pos * dx) / sum(pos)))
