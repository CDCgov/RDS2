# RDS2: Estimation for Respondent-Driven Sampling

Respondent-driven sampling (RDS) reaches populations that have no sampling
frame: a handful of seeds receive coupons, and the sample grows along the
social network. The resulting sample is not a random one — better-connected
people are reached more often — so estimation has to model the recruitment
process. RDS2 provides prevalence estimation, sample weights, and variance
estimation for RDS studies, built on the homophily configuration graph (HCG)
model.

The package covers the whole path from raw study data to a confidence
interval: reconstructing the recruitment tree from coupons, validating and
repairing it, estimating, bootstrapping, plotting diagnostics, pooling across
sites, and exporting replicate weights for the `survey` package.

## Installation

RDS2 is not yet on CRAN. From the directory containing the package source:

```sh
R CMD INSTALL RDS2
```

or, equivalently, `devtools::install("RDS2")`.

## Quick start

```r
library(RDS2)
data(rdscascade10000)

fit <- rds_estimate(hiv, data = rdscascade10000, population_size = 10000)
fit

fit <- rds_bootstrap(fit)
confint(fit)
```

`rds_estimate()` resolves `id`, `recruiter_id`, `degree`, and `time` from
same-named columns of `data`, validates the recruitment tree before
estimating, and returns an estimate carrying per-subject sample weights.
`rds_bootstrap()` adds standard errors, confidence intervals, and design
effects from a parametric bootstrap that holds the observed recruitment tree
fixed. The getting-started vignette walks this path in full on the same
dataset.

## The estimators

One interface, `rds_estimate()`, dispatches to two estimator families, each
with a finite-population form and a small-sample-fraction limit:

| `method` | finite population (`population_size = N`) | small-fraction limit |
|---|---|---|
| `"hcg"` (default) | dual-likelihood HCG | small-fraction HCG |
| `"ss"` | successive sampling (Gile) | Volz-Heckathorn (RDS-II) |

Supplying `population_size` selects the finite-population form; leaving it
`NULL` selects the limit. The `small_fraction` argument forces the limit
while still recording a known population size. The estimators vignette
describes the families, how their limits relate, and how to choose.

How the seeds were drawn is declared rather than assumed: `seed_design`
takes `"convenience"` (the default), `"srs"`, or `"ppd"` (proportional to
degree), and `seed_weights` carries design weights when the seeds are a
probability sample. The declaration flows through to the estimate and to how
`rds_bootstrap()` propagates seed uncertainty.

## What else is in the package

**Getting data in.** `rid_from_coupons()` reconstructs the recruitment tree
from coupon numbers. `rds_validate_tree()` checks ids, recruiter ids, and
interview times against each other and errors on inconsistencies rather than
warning. `repair_time()` imputes missing interview times from the tree and
moves temporally inverted ones forward, reporting what it did;
`condition_degree()` raises reported degrees that are smaller than the
network visible in the tree. `rds_wave()`, `rds_seed_id()`, and
`rds_n_recruits()` compute per-subject tree descriptives.

**Weights and downstream analysis.** `weights()` on an estimate returns
per-subject sample weights in the original row order; `rds_weights()`
computes them directly, and `vh_weights()` and `ss_inclusion_weights()`
expose the classical weight constructions. `rds_replicate_weights()` turns a
bootstrapped estimate into replicate weights for `svrepdesign()`, so
regression and domain estimation run in the `survey` package. Weighted
summaries (`wtd_mean()`, `wtd_var()`, `wtd_sd()`, `wtd_median()`,
`wtd_quantile()`) are included for quick work without `survey`.

**Diagnostics.** `rds_convergence_plot()`, `rds_recruitment_plot()`, and
`rds_tree_plot()` visualize how the estimate and the sample developed;
`rds_bottleneck_plot()` runs the convergence sweep within each seed's
recruitment chain, exposing chains that settled on different values. `rds_homophily()`
and `rds_differential_activity()` quantify the two structural features that
drive RDS bias.

**Pooling.** `rds_pool()` combines estimates from disjoint samples, with
`rds_pool_weights()` returning the combined weights.

**Simulation.** `rds_population()` prepares a population graph,
`generate_hcg()` draws a realized homophily configuration graph, and
`sample_rds()` crawls a population graph to produce a simulated study.

**Building blocks.** The estimator internals are exported for programmatic
use: `hcg()`, `hcg_exact()`, `hcg_small_fraction()`, `hcg_transition()`, and
`hcg_replicates()` for the HCG family; `ss_fixed_point()` for the
successive-sampling degree fit; `lb_bootstrap()` and `lb_replicates()` for
the latent bottleneck bootstrap.

## Vignettes

- **Estimating from an RDS study** (`getting-started`) — the whole path on
  one dataset: data in, diagnostics, estimate, confidence interval.
- **The estimators** (`estimators`) — the two families, their limits, and
  seed designs.
- **Data cleaning and diagnostics** (`diagnostics`) — coupons, validation,
  repair, and the diagnostic plots.
- **Aggregation, regression, and replicate weights** (`aggregation`) —
  pooling across samples and analysis with the `survey` package.

## Data

- `rdscascade1000`, `rdscascade2500`, `rdscascade5000`, `rdscascade10000`,
  `rdscascade100k` — five simulated studies of the same HIV care cascade at
  increasing population sizes, drawn from a homophily configuration graph;
  `rdscascade_truth` records the exact population composition behind each.
- `rdswest`, `rdsnorth`, `rdseast` — three studies in one country, designed
  for pooling; `rdssites_truth` records their population values.
- `rdsmadrona` — a simulated study from a Madrona-type population.
- `rdstime` — a simulated study with heavily tied recruitment times.

Because the populations are simulated, the truth behind every dataset is
known, which makes them useful for checking an analysis pipeline end to end.
