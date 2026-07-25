#include <Rcpp.h>
using namespace Rcpp;

// ---------------------------------------------------------------------
// Interop with the PORTED C CODE.
//
// getinclCstacked.c is compiled as C (by CC). This is C++ (compiled by
// CXX). C++ mangles symbol names; C does not. So the declaration must be
// wrapped in extern "C" or the linker will not find the symbol.
//
// NOTE: we declare the prototype here rather than #include-ing
// getinclCstacked.h, because that header declares a *static* helper
// (ProbSampleNoReplaceStacked). A `static` declaration with no definition
// in this translation unit is at best a warning, at worst an error. If you
// want to include the header instead, add the standard guard TO THE HEADER:
//     #ifdef __cplusplus
//     extern "C" {
//     #endif
//     ... declarations ...
//     #ifdef __cplusplus
//     }
//     #endif
// and move the static helper's declaration out of the public header.
// ---------------------------------------------------------------------
extern "C" {
  void getinclCstacked(int *nbyclass, double *size, double *props2,
                       int *offby, int *N, int *K, int *n,
                       int *samplesize, int *Nk);
}

//' Gile's SS inclusion probabilities (wrapper over the ported C routine)
//'
//' Calls the unmodified C implementation via .Call rather than .C, so the
//' routine is registered by Rcpp along with everything else.
// [[Rcpp::export]]
List gile_incl(IntegerVector nbyclass, NumericVector size, NumericVector props2,
               int offby, int N, int K, int n, int samplesize, IntegerVector Nk) {
  // copy: the C routine writes in place, and we must not mutate R's memory
  IntegerVector nby = clone(nbyclass);
  IntegerVector nk  = clone(Nk);
  NumericVector sz  = clone(size);
  NumericVector pr  = clone(props2);

  getinclCstacked(nby.begin(), sz.begin(), pr.begin(), &offby, &N, &K, &n,
                  &samplesize, nk.begin());

  return List::create(_["nbyclass"] = nby, _["Nk"] = nk);
}

//' Reversible (balance-constrained) MLE of the HCG flow matrix
//'
//' Fixed point (R2):  `F[k,l] <- (t[k,l]+t[l,k]) / (t[k,.]/f_k + t[l,.]/f_l)`
//' New C++ code, living in the same package as the ported C above.
// [[Rcpp::export]]
NumericMatrix rev_mle(NumericMatrix t, double tol = 1e-13, int maxit = 10000) {
  int m = t.nrow();
  NumericVector tr(m);
  for (int k = 0; k < m; k++) {
    double s = 0.0;
    for (int l = 0; l < m; l++) s += t(k, l);
    tr[k] = s;
  }
  NumericMatrix cc(m, m), F(m, m);
  for (int k = 0; k < m; k++)
    for (int l = 0; l < m; l++) {
      cc(k, l) = t(k, l) + t(l, k);
      F(k, l)  = cc(k, l) / 2.0;
    }

  for (int it = 0; it < maxit; it++) {
    NumericVector f(m);
    for (int k = 0; k < m; k++) {
      double s = 0.0;
      for (int l = 0; l < m; l++) s += F(k, l);
      f[k] = s;
    }
    double delta = 0.0;
    NumericMatrix Fn(m, m);
    for (int k = 0; k < m; k++)
      for (int l = 0; l < m; l++) {
        double v = 0.0;
        if (cc(k, l) > 0) {
          double dk = (f[k] > 0) ? tr[k] / f[k] : 0.0;
          double dl = (f[l] > 0) ? tr[l] / f[l] : 0.0;
          if (dk + dl > 0) v = cc(k, l) / (dk + dl);
        }
        Fn(k, l) = v;
        double d = std::fabs(v - F(k, l));
        if (d > delta) delta = d;
      }
    F = Fn;
    if (delta < tol) break;
  }
  return F;
}
