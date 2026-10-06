// The collapse map C(theta-star) of the latent bottleneck bootstrap, in C++.
//
// Reproduces R/lb-kernel.R's .lb_build_K + stationary law + collapse loops, which
// profiling (2026-10-06) showed to be 97% of .lb_fit's runtime: the R version
// built the m^2 x m^2 kernel with m^2 kronecker() calls at ~0.4 ms per call and
// a fit made ~26,000 calls. This routine is ~60-100x faster per call.
//
// ONE DELIBERATE CHANGE OF METHOD: the stationary law is an exact linear solve
// (LAPACK dgesv, the routine behind R's solve()) rather than 150 power-iteration
// steps. The color chain has eigenvalue r (the latent retention), so 150 steps
// left an error of r^150: 1e-15 at r = 0.8 but 9e-5 at r = 0.95, which the
// 1e-8 fixed-point tolerance then enforced against a wrong target. Measured
// against R's solve(): agreement to 1e-16 at every rate. The canonical document
// (studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md, section 1, M4, section 9)
// was updated first.
//
// State ordering is the package's: color (g, z) has index (g-1)*m + z in R, i.e.
// g*m + z here (0-based); rows of K are the current color, columns the next.
#include <Rcpp.h>
#include <R_ext/Lapack.h>
#include <vector>
#include <cmath>
using namespace Rcpp;

// K[(k,z) -> (gp,zp)] = H(z,zp) * q^{(zp)}_{k,gp},  q^{(zp)}_{k,gp} = ts(k,gp) W(zp,gp) / sum_j ts(k,j) W(zp,j)
static void build_K(const NumericMatrix& ts, const std::vector<double>& L,
                    const std::vector<double>& W, int m, std::vector<double>& K) {
  const int n = m * m;
  std::vector<double> norm(n);
  for (int k = 0; k < m; ++k)
    for (int zp = 0; zp < m; ++zp) {
      double s = 0;
      for (int j = 0; j < m; ++j) s += ts(k, j) * W[zp * m + j];
      norm[k * m + zp] = s;
    }
  for (int gp = 0; gp < m; ++gp)
    for (int zp = 0; zp < m; ++zp) {
      const int c = gp * m + zp;
      const double w = W[zp * m + gp];
      for (int k = 0; k < m; ++k) {
        const double q = w * ts(k, gp) / norm[k * m + zp];
        for (int z = 0; z < m; ++z) K[(k * m + z) + (size_t)n * c] = q * L[z * m + zp];
      }
    }
}

// Stationary law: pi^T (I - K) = 0 and sum(pi) = 1. A = (I - K)^T with its last
// row replaced by ones, b = e_n; LAPACK dgesv (LU with partial pivoting).
// Returns false when the system is singular, i.e. the chain is not irreducible.
static bool stationary(const std::vector<double>& K, int n, std::vector<double>& pi) {
  std::vector<double> A((size_t)n * n);
  pi.assign(n, 0.0);
  for (int i = 0; i < n; ++i)
    for (int j = 0; j < n; ++j)
      A[i + (size_t)n * j] = (i == j ? 1.0 : 0.0) - K[j + (size_t)n * i];
  for (int j = 0; j < n; ++j) A[(n - 1) + (size_t)n * j] = 1.0;
  pi[n - 1] = 1.0;
  std::vector<int> ipiv(n);
  int nrhs = 1, info = 0;
  F77_CALL(dgesv)(&n, &nrhs, A.data(), &n, ipiv.data(), pi.data(), &n, &info);
  return info == 0;
}

// C(g,h) = sum_z [pi(g,z) / sum_z' pi(g,z')] * sum_zp K[(g,z) -> (h,zp)]
static NumericMatrix collapse(const std::vector<double>& K, const std::vector<double>& pi, int m) {
  const int n = m * m;
  NumericMatrix C(m, m);
  for (int g = 0; g < m; ++g) {
    double tot = 0;
    for (int z = 0; z < m; ++z) tot += pi[g * m + z];
    for (int z = 0; z < m; ++z) {
      const double w = pi[g * m + z] / tot;
      const int i = g * m + z;
      for (int h = 0; h < m; ++h) {
        double s = 0;
        for (int zp = 0; zp < m; ++zp) s += K[i + (size_t)n * (h * m + zp)];
        C(g, h) += w * s;
      }
    }
  }
  return C;
}

// (M1) L(z,zp) = r delta + (1-r) mu_zp;  (M2) W(z,g) = sqrt(a_z) delta_gz / mu_g + 1 - sqrt(a_z)
static void tilt_and_latent(const NumericVector& mu, const NumericVector& a, double r, int m,
                            std::vector<double>& W, std::vector<double>& L) {
  W.assign(m * m, 0.0); L.assign(m * m, 0.0);
  for (int z = 0; z < m; ++z) {
    const double s = std::sqrt(a[z]);
    for (int g = 0; g < m; ++g) {
      W[z * m + g] = (g == z ? s / mu[g] : 0.0) + 1.0 - s;
      L[z * m + g] = (z == g ? r : 0.0) + (1.0 - r) * mu[g];
    }
  }
}

// [[Rcpp::export]]
List lb_collapse_cpp(NumericMatrix ts, NumericVector mu, NumericVector a, double r,
                     bool want_kernel = false) {
  const int m = ts.nrow(), n = m * m;
  std::vector<double> W, L, K((size_t)n * n), pi;
  tilt_and_latent(mu, a, r, m, W, L);
  build_K(ts, L, W, m, K);
  if (!stationary(K, n, pi)) return List::create(_["ok"] = false);
  NumericMatrix C = collapse(K, pi, m);
  if (!want_kernel) return List::create(_["ok"] = true, _["C"] = C);
  NumericMatrix Km(n, n);
  std::copy(K.begin(), K.end(), Km.begin());
  return List::create(_["ok"] = true, _["C"] = C, _["K"] = Km,
                      _["pi"] = NumericVector(pi.begin(), pi.end()));
}
