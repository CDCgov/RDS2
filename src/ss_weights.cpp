#include <Rcpp.h>
#include <vector>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// Successive-sampling (sequential PPSWOR) inclusion probabilities by degree
// class, for RDS / Gile SS weights. Units are grouped into classes by degree;
// class c has `count[c]` members each of size (degree) `degree[c]`. A sample
// of `n` units is drawn one at a time with probability proportional to the
// degree of the remaining units. We return the per-unit inclusion probability
// for each class; the SS weight of a sampled unit is 1 / inclusion probability.
//
// Implementations in this file:
//   ss_inclusion_mc     -- Monte Carlo (the ported Gile approach, getinclCstacked)
//   ss_inclusion_normal -- fast deterministic (Normal + Edgeworth), the default
// The exact-convolution method lives in ss_weights_boost.cpp
// (ss_inclusion_exact, adaptive Gauss-Kronrod); the retired fixed-grid
// Simpson version is kept for posterity in ../../ss_exact_fixed_grid.cpp.
//
// Shared theory: successive sampling == order sampling with exponential keys
// T_i ~ Exp(degree_i) (Rosen 1997 / Efraimidis & Spirakis "Algorithm A").
// Unit i is included iff at most n-1 other units have a smaller T, so
//    pi_d = E_{t~Exp(d)}[ P(B_{-d}(t) <= n-1) ],
// with B_{-d}(t) Poisson-binomial (unit j below t with prob 1-exp(-degree_j t)).

// ---- Monte Carlo (port of Gile's getinclCstacked core) ------------------

//' Successive-sampling inclusion probabilities by Monte Carlo
//'
//' @param degree Distinct degree (size) values, one per class.
//' @param count Population count of units in each class.
//' @param n Sample size.
//' @param replicates Number of without-replacement samples to simulate.
//' @return Per-unit inclusion probability for each class.
// [[Rcpp::export]]
NumericVector ss_inclusion_mc(NumericVector degree, IntegerVector count,
                              int n, int replicates) {
  int D = degree.size();
  std::vector<double> included(D, 0.0);
  RNGScope scope;
  for (int r = 0; r < replicates; r++) {
    std::vector<int> remaining(count.begin(), count.end());
    double total_mass = 0.0;
    for (int c = 0; c < D; c++) total_mass += remaining[c] * degree[c];
    for (int draw = 0; draw < n; draw++) {
      double u = R::unif_rand() * total_mass;
      double cum = 0.0;
      int pick = D - 1;
      for (int c = 0; c < D; c++) {
        cum += remaining[c] * degree[c];
        if (u <= cum) { pick = c; break; }
      }
      included[pick] += 1.0;
      remaining[pick] -= 1;
      total_mass -= degree[pick];
    }
  }
  NumericVector inclusion(D);
  for (int c = 0; c < D; c++) {
    inclusion[c] = (count[c] > 0) ? (included[c] / replicates) / count[c] : 0.0;
  }
  return inclusion;
}

// ---- Deterministic (exponential order-sampling representation) ----------

// Expected count below t: m(t) = sum_c count[c] (1 - exp(-degree[c] t)).
static double mean_below(const NumericVector& degree, const NumericVector& count,
                         double t) {
  double m = 0.0;
  for (int c = 0; c < degree.size(); c++)
    m += count[c] * (1.0 - std::exp(-degree[c] * t));
  return m;
}
// Variance of the count below t.
static double var_below(const NumericVector& degree, const NumericVector& count,
                        double t) {
  double v = 0.0;
  for (int c = 0; c < degree.size(); c++) {
    double q = 1.0 - std::exp(-degree[c] * t);
    v += count[c] * q * (1.0 - q);
  }
  return v;
}

// Smallest t with mean_below(t) >= target (defined below).
static double t_at_mass(const NumericVector& degree, const NumericVector& count,
                        double target);

// Bracket the transition [t_lo, t_hi] (see ss_inclusion_exact). Shared by the
// exact and Normal-approximation routines.
static void transition_bracket(const NumericVector& degree,
                               const NumericVector& count, int n, double N,
                               double sd_width, double* t_lo, double* t_hi) {
  double d_min = *std::min_element(degree.begin(), degree.end());
  double t_center = t_at_mass(degree, count, n);
  double sd = std::sqrt(std::max(var_below(degree, count, t_center), 1.0));
  double upper_target = n + sd_width * sd;
  *t_lo = t_at_mass(degree, count, std::max(0.0, n - sd_width * sd));
  *t_hi = (upper_target < N - 0.5)
              ? t_at_mass(degree, count, upper_target)
              : 25.0 / d_min;
}
// Smallest t with mean_below(t) >= target (bisection; m is increasing).
static double t_at_mass(const NumericVector& degree, const NumericVector& count,
                        double target) {
  if (target <= 0.0) return 0.0;
  double lo = 0.0, hi = 1.0;
  while (mean_below(degree, count, hi) < target && hi < 1e12) hi *= 2.0;
  for (int it = 0; it < 200; it++) {
    double mid = 0.5 * (lo + hi);
    if (mean_below(degree, count, mid) < target) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

// ---- Fast deterministic (Normal + Edgeworth) ----------------------------

//' Successive-sampling inclusion probabilities, fast (Normal/Edgeworth)
//'
//' Same integral as ss_inclusion_exact, but the Poisson-binomial count-below-t
//' is approximated by a Normal with an Edgeworth skewness correction instead
//' of the exact binomial convolution. Each quadrature node is O(number of
//' degree classes) rather than O(n^2), so the whole computation is
//' microseconds -- suitable inside a bootstrap. The count-below is a sum of ~N
//' independent Bernoullis, so the approximation is excellent for populations
//' of more than a few hundred.
//' @param degree Distinct degree values, one per class.
//' @param count Population count of units in each class. May be REAL-VALUED
//'   (e.g. iterates of the self-consistent estimator, or MLE counts before
//'   rounding): every count enters the Normal/Edgeworth cumulants as a
//'   multiplicative weight, so the computation is well-defined and smooth in
//'   the counts. For integer counts >= 1 the result is identical to the
//'   historical integer-only version. The leave-one-out for a class with
//'   count < 1 removes the whole class mass (min(count, 1) of a unit's
//'   Bernoulli contribution) rather than a full unit.
//' @param n Sample size.
//' @param nodes Simpson nodes across the transition region.
//' @param sd_width Half-width of the bracket in standard deviations.
//' @return Per-unit inclusion probability for each class.
// [[Rcpp::export]]
NumericVector ss_inclusion_normal(NumericVector degree, NumericVector count,
                                  int n, int nodes = 200, double sd_width = 12.0,
                                  bool edgeworth = true) {
  int D = degree.size();
  double N = 0.0;
  for (int c = 0; c < D; c++) N += count[c];

  NumericVector inclusion(D);
  if (n >= N) {
    for (int d = 0; d < D; d++) inclusion[d] = (count[d] > 0) ? 1.0 : 0.0;
    return inclusion;
  }

  double t_lo, t_hi;
  transition_bracket(degree, count, n, N, sd_width, &t_lo, &t_hi);
  for (int d = 0; d < D; d++)
    inclusion[d] = (count[d] > 0) ? (1.0 - std::exp(-degree[d] * t_lo)) : 0.0;

  int M = nodes; if (M % 2 == 0) M++;
  double h = (t_hi - t_lo) / (M - 1);
  std::vector<double> q(D);

  for (int idx = 0; idx < M; idx++) {
    double t = t_lo + idx * h;
    // Cumulants of the full count-below-t: mean, variance, 3rd central moment.
    double mu = 0.0, var = 0.0, m3 = 0.0;
    for (int c = 0; c < D; c++) {
      double qc = 1.0 - std::exp(-degree[c] * t);
      q[c] = qc;
      double a = count[c] * qc;
      double b = a * (1.0 - qc);
      mu += a;
      var += b;
      m3 += b * (1.0 - 2.0 * qc);
    }
    double sw = ((idx == 0 || idx == M - 1) ? 1.0 : ((idx % 2 == 1) ? 4.0 : 2.0))
                * h / 3.0;
    for (int d = 0; d < D; d++) {
      if (count[d] <= 0.0) continue;
      double qd = q[d];
      // Leave one unit of class d out; for fractional count < 1 there is
      // less than one unit to remove, so remove min(count, 1) of it.
      double take = std::min(count[d], 1.0);
      double mud = mu - take * qd;
      double vard = var - take * qd * (1.0 - qd);
      double m3d = m3 - take * qd * (1.0 - qd) * (1.0 - 2.0 * qd);
      double cdf;
      if (vard <= 1e-12) {
        cdf = (n - 0.5 >= mud) ? 1.0 : 0.0;
      } else {
        double sdd = std::sqrt(vard);
        double z = (n - 0.5 - mud) / sdd;              // continuity-corrected
        double Phi = R::pnorm(z, 0.0, 1.0, 1, 0);
        cdf = Phi;
        if (edgeworth) {
          double phi = R::dnorm(z, 0.0, 1.0, 0);
          double skew = m3d / (vard * sdd);            // gamma_1 = m3 / sigma^3
          cdf -= phi * (skew / 6.0) * (z * z - 1.0);
        }
        cdf = std::min(std::max(cdf, 0.0), 1.0);
      }
      inclusion[d] += sw * degree[d] * std::exp(-degree[d] * t) * cdf;
    }
  }

  for (int d = 0; d < D; d++)
    inclusion[d] = std::min(std::max(inclusion[d], 0.0), 1.0);
  return inclusion;
}
