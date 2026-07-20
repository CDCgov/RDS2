# RDS2 — working skeleton: ported C, new Rcpp, and the dual-likelihood HCG

Two things live here now:

1. the original **build-recipe proof** (unmodified ported C alongside new
   Rcpp code — see the second half of this README), and
2. a minimal **R implementation of the likelihood-based estimators**:
   - `R/ss-likelihood.R` — `ss_degree_mle()`: the successive-sampling
     (PPSWOR) degree-distribution MLE, i.e. the deterministic replacement
     for the Monte Carlo draw inside Gile's SS. Feasible-start constrained
     Newton per SS_OPTIMIZATION.md Part II; seeds deplete the pool but
     contribute no likelihood factor.
   - `src/ss_weights.cpp` + `R/ss-weights.R` — **successive-sampling
     weights** from a fitted population degree distribution K.
     `ss_weights()` returns 1 / (per-unit inclusion probability under
     sequential PPSWOR of n draws), via one of:
     - `ss_inclusion_normal()` — **the default: fast, deterministic,
       bootstrap-ready.** Same integral as the exact method, but the
       Poisson-binomial count-below-t is approximated by a Normal with an
       Edgeworth skewness correction, so each quadrature node is O(#classes)
       instead of O(n^2). **~0.4-0.6 ms per call, independent of n** (1000
       evaluations in ~0.6 s); matches the exact convolution to < 5e-7 and
       stays within Monte Carlo standard error up to N = 50,000.
     - `ss_inclusion_mc()` — Monte Carlo, the C++ port of Gile's
       `getinclCstacked` (simulate n-draw without-replacement samples, tally
       inclusions).
     - `ss_inclusion_exact()` — deterministic gold standard, no simulation
       noise: exact Poisson-binomial convolution inside **adaptive
       Gauss–Kronrod** integration (Boost.Math via `BH`, header-only;
       `LinkingTo: Rcpp, BH`), with memoization of the shared per-t
       convolution across classes (85–95% cache hit rate). 2.5–3x faster
       than the retired fixed Simpson grid it replaced, returns a per-class
       error estimate, and holds the sum identity to 1e-10 where the fixed
       grid drifted to ~7e-4 (high fraction, small N). The retired
       fixed-grid version is kept compilable in
       `../ss_exact_fixed_grid.cpp` (`ss_inclusion_exact_fixed`); the
       comparison lives in `../test_boost_quad.R` (17 checks). Uses
       the equivalence *successive sampling == exponential order sampling*
       (Rosen 1997; = Efraimidis-Spirakis Algorithm A): assign each unit
       T_i ~ Exp(degree_i) and take the n smallest, so a unit is included iff
       at most n-1 others have a smaller T. Conditioning on T_i = t gives
       `pi_d = E_{t~Exp(d)}[P(B_{-d}(t) <= n-1)]`, where `B_{-d}(t)` is a
       Poisson-binomial (each other unit is "below t" with prob
       `1 - exp(-degree_j t)`) — a convolution of binomials over the degree
       classes, integrated by bracketed Simpson quadrature. Verified against
       the closed form on a 3-unit example (7/12, 5/6) and against Monte
       Carlo to within MC standard error at sampling fractions 0.002-0.80;
       bit-for-bit reproducible; sub-millisecond. See `../test_weights.R`
       (17 checks) and the note in `../SS_OPTIMIZATION.md`.
   - `R/hcg-dual.R` — three functions:
     - `reversible_theta_mle()` — the (R2) reversible fixed point for the
       transition matrix.
     - `hcg_small_fraction_estimate()` — the **n/N → 0 estimator**, both
       factors in their sampling-fraction-free forms and no iteration:
       reversible flow for transitions, harmonic mean (Volz–Heckathorn) for
       degrees, `y_hat[k] ∝ row_flow[k] / mean_degree[k]`. Matches
       `RDS:::hcg.estimate(small.fraction=TRUE)` exactly.
     - `hcg_dual_estimate()` — the **finite-population** dual-likelihood
       estimator of HCG_REVERSIBLE_THETA.md §6.7. **Block B (degrees) runs
       before block A (transitions)** — the ordering is what guarantees
       feasibility. Block B maximizes the selection factor per group via
       `ss_degree_mle()`; block A maximizes the transition factor (the
       paper's Eq. (4) in flow coordinates). The blocks alternate until the
       group mean degrees stabilize. At small n/N it delegates to
       `hcg_small_fraction_estimate()`.

   **Feasibility assurance (why B precedes A).** Block A's finite-population
   fit is feasible only when the prevalence floors
   `lb_k = maxdep_k / (N * dbar_k)` satisfy `sum_k lb_k <= 1`. Running block B
   first guarantees this for any `N > n`: block B's degree MLE enforces
   `K_d >= n_d`, hence `E_g = sum_d K_g_d * d >= S_g` (population edge-ends
   cover the sampled edge-ends — exactly the constraint one might add by
   hand), so `dbar_g = E_g/N_g >= S_g/N_g` and therefore `lb_k <= y_hat_k`,
   summing to `<= 1`. The mean degrees block B hands to block A already
   "pay for" the depletion. An initialization gate projects the starting
   prevalences onto `y_hat_k >= n_k/N` (so `N_k >= n_k`), which needs `N > n`;
   `N <= n` is a census (floors sum to `>= 1`, no simplex point covers them)
   and is rejected up front. Empirically fits down to `n/N ~ 0.96`; in the
   last sliver before census the alternation may settle into a low-amplitude
   `O(1e-5)` limit cycle (governed by block A's inner-optimizer tolerance)
   rather than meeting the tight convergence threshold. See
   HCG_REVERSIBLE_THETA.md §6.7 "Feasibility assurance" for the lemma.

   *History:* an earlier design ran A before B and errored near census on a
   closed-form `sum_lb >= 1` test; that was a false alarm from evaluating the
   floor at the small-fraction harmonic-mean initialization. Reordering to
   B-before-A (which feeds A a depletion-aware `dbar`) removes it. An even
   earlier `constrOptim` hard-KKT tier was also tried and removed.

   Tested by `../test_dual.R` (30 checks): definitional pool-walk loglik
   consistency, black-box optimality, the VH small-fraction limit, PPSWOR
   recovery with known truth (bias −0.02 vs harmonic mean's −0.31 at
   n/N = 0.4, agreeing with Gile's simulated SS), fauxmadrona vs
   `RDS:::hcg.estimate` across N = 1e6…600, Holes A/B/C, empty levels,
   degenerate degrees, near-census depletion, m = 1 reduction, an end-to-end
   HCG simulation at n/N = 0.35 (dual bias −0.008 vs RDS ML branch −0.007,
   truth 0.300), and the near-census infeasibility error (T16).

# Original skeleton notes: ported C (Gile) alongside new Rcpp code

Proof of concept for an RDS2 package that mixes **unmodified ported C** with
**new Rcpp/C++**. Not a real package — a verified recipe. Built, installed,
and run on R 4.5.1 / Rcpp 1.0.14 / clang (arm64), 2026-07-16.

Contents:

- `src/getinclCstacked.c`, `.h` — **the real Gile SS routine, copied verbatim
  from `RDS/src/`.** Not modified in any way.
- `src/revmle.cpp` — new C++: the reversible-MLE fixed point (R2), plus
  `gile_incl()`, an Rcpp wrapper that calls the ported C directly.
- `src/init_c.cpp` — **optional escape hatch** (see "Keeping `.C()`" below).
  Delete it if you take the recommended route.

## Build and test

```sh
Rscript -e 'Rcpp::compileAttributes("RDS2")'
mkdir -p /tmp/rdslib && R CMD INSTALL RDS2 --library=/tmp/rdslib
Rscript test.R          # from this directory
```

## How it works

R's build system dispatches on **file extension**:

```
clang   -std=gnu2x    -c getinclCstacked.c   # .c  -> CC
clang++ -std=gnu++17  -c revmle.cpp          # .cpp -> CXX
clang++ -dynamiclib -o RDS2.so RcppExports.o getinclCstacked.o revmle.o
```

Each file gets the right compiler; because *any* `.cpp` is present, R links
everything with the **C++ linker**. The C stays C — the C++ compiler never
touches it.

Setup is only:

- `DESCRIPTION`: `Imports: Rcpp` and `LinkingTo: Rcpp`
- `NAMESPACE`: `useDynLib(RDS2, .registration = TRUE)` and
  `importFrom(Rcpp, evalCpp)`

## The one real requirement: `extern "C"`

C++ mangles symbol names, C does not, so the C prototype must be declared
inside `extern "C"` or the link fails. See the top of `revmle.cpp`.

**Porting gotcha:** do *not* just `#include "getinclCstacked.h"` from C++ —
that header declares a `static` helper (`ProbSampleNoReplaceStacked`), and a
`static` declaration with no definition in the including translation unit is
a warning at best. Either declare the prototype directly in the `.cpp` (what
`revmle.cpp` does), or fix the header:

```c
#ifdef __cplusplus
extern "C" {
#endif
    /* ... public declarations only ... */
#ifdef __cplusplus
}
#endif
```

and move the `static` helper's declaration out of the public header.

## Recommended route: wrap the C, drop `.C()`

Wrap each ported C routine in a thin `// [[Rcpp::export]]` function and call
it via `.Call`. Rcpp then handles *all* registration, and you get NA
awareness, exceptions, and no manual copying. `.C()` gives none of that —
note `gile_incl()` must `clone()` its inputs precisely because the C routine
writes in place.

Verified: `rev_mle` (new C++) matches the R prototype to 1.1e-16;
`gile_incl` (ported C, called from C++) returns `Nk = 50 30 20`.

## Two traps (both hit and confirmed)

**1. Never port `RDS/src/R_init.c`.** `Rcpp::compileAttributes()`
auto-generates `R_init_RDS2` into `RcppExports.cpp`. Adding your own is a
hard link error:

```
duplicate symbol '_R_init_RDS2' in: R_init.o
ld: 1 duplicate symbols
```

Delete it. Rcpp owns the init.

**2. `.C()` silently stops working.** Rcpp's generated init does

```cpp
R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);   // 1st NULL = the .C slot
R_useDynamicSymbols(dll, FALSE);                          // no dynamic lookup
```

RDS currently survives on `R_useDynamicSymbols(info, TRUE)` with *nothing*
registered — i.e. pure dynamic lookup. Under Rcpp that is off, so
`.C("getinclCstacked", ..., PACKAGE="RDS2")` fails with
*"not available for .C()"*. This bites independently of trap 1.

## Keeping `.C()` (escape hatch, `src/init_c.cpp`)

Only if legacy callers must keep working during a migration. The hook is
`// [[Rcpp::init]]` — Rcpp picks it up and calls it from its generated init:

```cpp
// [[Rcpp::init]]
void register_legacy_c(DllInfo *dll) {
  static const R_CMethodDef CEntries[] = {
    {"getinclCstacked", (DL_FUNC) &getinclCstacked, 9}, {NULL, NULL, 0}};
  R_registerRoutines(dll, CEntries, NULL, NULL, NULL);
}
```

Rcpp generates:

```cpp
RcppExport void R_init_RDS2(DllInfo *dll) {
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    register_legacy_c(dll);            // <- our hook, called after
}
```

The second `R_registerRoutines` call does **not** clobber Rcpp's `.Call`
table — verified: `.Call` keeps `_RDS2_gile_incl, _RDS2_rev_mle` while `.C`
gains `getinclCstacked`, and both work. (This was worth checking; the
ordering makes it look like it should clobber.)

## Scope note for the real port

`getinclCstacked` is only one of several `.C` entry points in RDS. The full
list (from `grep -rE '\.C\("' R/`):

| routine | source | called from |
|---|---|---|
| `getinclCstacked` | `getinclCstacked.c` | `gile-ss-util.R:105` |
| `bsC` | `bsC.c` | `gile-bootstrap.R:450` |
| `gllcmpmeC` | `llmeC.c` | `llmeC.R:200` |
| `gllnbmeC` | `llmeC.c` | `llmeC.R:227` |
| `gnbmepdfC` | `llmeC.c` | `llmeC.R:261, 303` |
| `gcmpmepdfC` | `llmeC.c` | `llmeC.R:291` |

Same recipe for each — but that is six wrappers, not one. `RDSSample.c`,
`edgetree.c`, `changestat.c`, `edgelist.c` and `dpoilog.c` have no direct
`.C()` callers (they are linked in as support code / ergm-derived).
