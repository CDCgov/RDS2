// C++ port of the reversible (balance-constrained) MLE fixed point for the
// HCG transition matrix -- the (R2) iteration
//   flow[k, l] <- pooled[k, l] / (row_total[k] / row_flow[k] +
//                                 row_total[l] / row_flow[l])
// with pooled = counts + t(counts); structural zeros stay exactly zero.
// Semantics identical to the R reference reversible_theta_mle_r in
// hcg-dual.R (agreement checked in test_dual.R): same initialization
// (pooled / 2 + 1e-12 on the support), same update order, row sums
// accumulated in long double to match R's rowSums(), max-abs convergence
// test against tol, iteration cap with converged flag. Dimnames are
// reattached by the R wrapper.
#include <Rcpp.h>
#include <cfloat>
#include <cmath>

// [[Rcpp::export]]
Rcpp::List reversible_theta_mle_cpp(const Rcpp::NumericMatrix& counts,
                                    double tol,
                                    int max_iterations) {
  const int m = counts.nrow();

  std::vector<double> row_total(m);
  for (int i = 0; i < m; ++i) {
    long double total = 0.0L;
    for (int j = 0; j < m; ++j) {
      total += counts(i, j);
    }
    row_total[i] = static_cast<double>(total);
  }

  Rcpp::NumericMatrix pooled(m, m);
  Rcpp::NumericMatrix flow(m, m);
  for (int j = 0; j < m; ++j) {
    for (int i = 0; i < m; ++i) {
      pooled(i, j) = counts(i, j) + counts(j, i);
      flow(i, j) = pooled(i, j) / 2.0 +
        (pooled(i, j) > 0.0 ? 1e-12 : 0.0);
    }
  }

  std::vector<double> row_flow(m), rate(m);
  double delta = R_PosInf;
  int iterations = 0;
  for (int iteration = 1; iteration <= max_iterations; ++iteration) {
    iterations = iteration;
    for (int i = 0; i < m; ++i) {
      long double total = 0.0L;
      for (int j = 0; j < m; ++j) {
        total += flow(i, j);
      }
      row_flow[i] = static_cast<double>(total);
      rate[i] = row_flow[i] > 0.0 ? row_total[i] / row_flow[i] : 0.0;
    }
    delta = 0.0;
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < m; ++i) {
        const double denominator = rate[i] + rate[j];
        const double updated =
          (pooled(i, j) > 0.0 && denominator > 0.0)
            ? pooled(i, j) / denominator : 0.0;
        const double change = std::fabs(updated - flow(i, j));
        if (change > delta) {
          delta = change;
        }
        flow(i, j) = updated;
      }
    }
    if (delta < tol) {
      break;
    }
  }

  Rcpp::NumericVector row_flow_out(m);
  for (int i = 0; i < m; ++i) {
    long double total = 0.0L;
    for (int j = 0; j < m; ++j) {
      total += flow(i, j);
    }
    row_flow_out[i] = static_cast<double>(total);
  }
  Rcpp::NumericMatrix theta(m, m);
  for (int j = 0; j < m; ++j) {
    for (int i = 0; i < m; ++i) {
      const double denominator =
        row_flow_out[i] > DBL_MIN ? row_flow_out[i] : DBL_MIN;
      theta(i, j) = flow(i, j) / denominator;
    }
  }

  return Rcpp::List::create(
    Rcpp::Named("theta") = theta,
    Rcpp::Named("flow") = flow,
    Rcpp::Named("row_flow") = row_flow_out,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = delta < tol
  );
}
