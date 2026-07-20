#include <Rcpp.h>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <vector>
#include <map>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// The exact successive-sampling inclusion probabilities (adaptive
// Gauss-Kronrod). This IS ss_inclusion_exact -- the package's gold-standard
// method; the retired fixed-grid Simpson version it replaced is kept for
// posterity in ../../ss_exact_fixed_grid.cpp.
//
// The integral (see ss_weights.cpp for the shared theory):
//    pi_v = int_0^inf  d_v e^{-d_v t} P(B_{-v}(t) <= n-1) dt,
// with B_{-v}(t) the leave-one-out Poisson-binomial evaluated by exact
// binomial convolution. Implementation notes:
//   * the t-integral over the bracketed transition uses adaptive
//     Gauss-Kronrod (boost::math::quadrature::gauss_kronrod<double, 15>)
//     with a per-class error estimate (2.5-3x faster than the retired
//     800-node fixed Simpson grid, and it holds the sum identity
//     sum(pi*K) = n to ~1e-10 where the fixed grid drifted to ~7e-4 at
//     high sampling fraction);
//   * because each class is integrated by its own adaptive call, the
//     expensive per-t convolution work (shared by all classes at that t) is
//     memoized on t: when the adaptive subdivisions coincide across classes
//     -- they usually do, since one transition drives them all -- each t is
//     computed once. The realized sharing is reported via attributes.
//
// The small static helpers are private copies (bq_ prefix) so this file is
// self-contained.

static std::vector<double> bq_binom_pmf(int K, double q, int cap) {
  if (K <= 0 || q <= 0.0) return std::vector<double>(1, 1.0);
  int L = std::min(K, cap);
  if (q >= 1.0) {
    std::vector<double> b(L + 1, 0.0);
    if (K <= cap) b[K] = 1.0;
    return b;
  }
  std::vector<double> b(L + 1, 0.0);
  int mode = (int)std::floor((K + 1) * q);
  int seed = std::min(std::max(mode, 0), L);
  double log_seed = R::lgammafn(K + 1) - R::lgammafn(seed + 1)
                    - R::lgammafn(K - seed + 1)
                    + seed * std::log(q) + (K - seed) * std::log(1.0 - q);
  b[seed] = std::exp(log_seed);
  double up = q / (1.0 - q);
  for (int k = seed; k < L; k++) b[k + 1] = b[k] * ((double)(K - k) / (k + 1)) * up;
  for (int k = seed; k > 0; k--) b[k - 1] = b[k] * ((double)k / (K - k + 1)) / up;
  return b;
}

static std::vector<double> bq_convolve(const std::vector<double>& a,
                                       const std::vector<double>& b, int cap) {
  int la = (int)a.size() - 1, lb = (int)b.size() - 1;
  std::vector<double> r(std::min(la + lb, cap) + 1, 0.0);
  for (int i = 0; i <= la; i++) {
    if (a[i] == 0.0) continue;
    int jmax = std::min(lb, cap - i);
    for (int j = 0; j <= jmax; j++) r[i + j] += a[i] * b[j];
  }
  return r;
}

static double bq_mean_below(const NumericVector& degree,
                            const IntegerVector& count, double t) {
  double m = 0.0;
  for (int c = 0; c < degree.size(); c++)
    m += count[c] * (1.0 - std::exp(-degree[c] * t));
  return m;
}

static double bq_var_below(const NumericVector& degree,
                           const IntegerVector& count, double t) {
  double v = 0.0;
  for (int c = 0; c < degree.size(); c++) {
    double q = 1.0 - std::exp(-degree[c] * t);
    v += count[c] * q * (1.0 - q);
  }
  return v;
}

static double bq_t_at_mass(const NumericVector& degree,
                           const IntegerVector& count, double target) {
  if (target <= 0.0) return 0.0;
  double lo = 0.0, hi = 1.0;
  while (bq_mean_below(degree, count, hi) < target && hi < 1e12) hi *= 2.0;
  for (int it = 0; it < 200; it++) {
    double mid = 0.5 * (lo + hi);
    if (bq_mean_below(degree, count, mid) < target) lo = mid; else hi = mid;
  }
  return 0.5 * (lo + hi);
}

// All leave-one-out cdfs P(B_{-v}(t) <= n-1), v = 1..D, at one t: the shared
// expensive step (binomial pmfs + prefix/suffix convolutions), O(n^2 D).
static std::vector<double> bq_all_cdfs(const NumericVector& degree,
                                       const IntegerVector& count,
                                       int n, double t) {
  int D = degree.size();
  std::vector<double> q(D);
  std::vector<std::vector<double> > B(D), prefix(D + 1), suffix(D + 1);
  for (int c = 0; c < D; c++) {
    q[c] = 1.0 - std::exp(-degree[c] * t);
    B[c] = bq_binom_pmf(count[c], q[c], n);
  }
  prefix[0] = std::vector<double>(1, 1.0);
  for (int c = 0; c < D; c++) prefix[c + 1] = bq_convolve(prefix[c], B[c], n);
  suffix[D] = std::vector<double>(1, 1.0);
  for (int c = D - 1; c >= 0; c--) suffix[c] = bq_convolve(B[c], suffix[c + 1], n);

  std::vector<double> cdf(D, 0.0);
  for (int v = 0; v < D; v++) {
    if (count[v] < 1) continue;
    std::vector<double> others = bq_convolve(prefix[v], suffix[v + 1], n);
    std::vector<double> pb =
        bq_convolve(others, bq_binom_pmf(count[v] - 1, q[v], n), n);
    double s = 0.0;
    for (int k = 0; k <= n - 1 && k < (int)pb.size(); k++) s += pb[k];
    cdf[v] = s;
  }
  return cdf;
}

//' Successive-sampling inclusion probabilities, exact (adaptive quadrature)
//'
//' The gold-standard method: exact Poisson-binomial convolution inside, and
//' adaptive Gauss-Kronrod (BH/Boost.Math) with per-class error control for
//' the t-integral. Attributes report the integration effort: `evaluations`
//' (integrand calls), `unique_t` (distinct t at which the shared convolution
//' actually ran), and `max_error` (largest Gauss-Kronrod error estimate
//' across classes).
//' @param degree Distinct degree values, one per class.
//' @param count Population count of units in each class.
//' @param n Sample size.
//' @param tol Gauss-Kronrod relative error target per class.
//' @param max_depth Maximum adaptive bisection depth.
//' @param sd_width Half-width of the transition bracket in standard
//'   deviations (as in `ss_inclusion_exact`).
// [[Rcpp::export]]
NumericVector ss_inclusion_exact(NumericVector degree,
                                       IntegerVector count,
                                       int n,
                                       double tol = 1e-9,
                                       int max_depth = 12,
                                       double sd_width = 12.0) {
  using boost::math::quadrature::gauss_kronrod;
  int D = degree.size();
  double N = 0.0;
  for (int c = 0; c < D; c++) N += count[c];

  NumericVector inclusion(D);
  if (n >= N) {
    for (int d = 0; d < D; d++) inclusion[d] = (count[d] > 0) ? 1.0 : 0.0;
    return inclusion;
  }

  // Same transition bracket as ss_inclusion_exact: guarantees the sharp
  // feature is inside the integration interval (adaptive quadrature can miss
  // a narrow spike in a much wider domain).
  double d_min = *std::min_element(degree.begin(), degree.end());
  double t_center = bq_t_at_mass(degree, count, n);
  double sd = std::sqrt(std::max(bq_var_below(degree, count, t_center), 1.0));
  double upper_target = n + sd_width * sd;
  double t_lo = bq_t_at_mass(degree, count, std::max(0.0, n - sd_width * sd));
  double t_hi = (upper_target < N - 0.5)
                    ? bq_t_at_mass(degree, count, upper_target)
                    : 25.0 / d_min;

  // Analytic lower tail (cdf = 1 below t_lo).
  for (int d = 0; d < D; d++)
    inclusion[d] = (count[d] > 0) ? (1.0 - std::exp(-degree[d] * t_lo)) : 0.0;

  // Memoized shared computation: all classes' cdfs at a given t. Classes are
  // integrated separately, but their adaptive grids largely coincide, so most
  // lookups after the first class are cache hits.
  std::map<double, std::vector<double> > cache;
  long evaluations = 0;
  auto cdf_of = [&](double t, int v) -> double {
    std::map<double, std::vector<double> >::iterator it = cache.find(t);
    if (it == cache.end()) {
      it = cache.insert(std::make_pair(t, bq_all_cdfs(degree, count, n, t)))
               .first;
    }
    return it->second[v];
  };

  double max_error = 0.0;
  for (int v = 0; v < D; v++) {
    if (count[v] < 1) continue;
    double dv = degree[v];
    auto integrand = [&](double t) {
      evaluations++;
      return dv * std::exp(-dv * t) * cdf_of(t, v);
    };
    double err = 0.0;
    double part = gauss_kronrod<double, 15>::integrate(
        integrand, t_lo, t_hi, max_depth, tol, &err);
    inclusion[v] += part;
    if (err > max_error) max_error = err;
  }

  for (int d = 0; d < D; d++)
    inclusion[d] = std::min(std::max(inclusion[d], 0.0), 1.0);
  inclusion.attr("evaluations") = (double)evaluations;
  inclusion.attr("unique_t") = (double)cache.size();
  inclusion.attr("max_error") = max_error;
  return inclusion;
}
