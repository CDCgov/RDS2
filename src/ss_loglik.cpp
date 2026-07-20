// C++ port of the successive-sampling (PPSWOR) selection log-likelihood --
// the inner objective of ss_degree_mle's Newton iterations, the hottest
// line of the dual-estimator profile after the flow objective was compiled.
// Semantics identical to the R reference ss_selection_loglik_r in
// ss-likelihood.R (agreement checked in test_dual.R):
//   * population_count below sampled_count (beyond a 1e-9 band) -> -Inf;
//   * any non-positive remaining edge-ends -> -Inf;
//   * any non-positive numerator factor (the (R5) log-barrier) -> -Inf;
//   * otherwise sum(log(K_j - offset)) - sum(log(remaining)).
// The ragged per-degree offset lists arrive flattened (offsets_flat with
// per-value lengths), precomputed once in ss_selection_data.
// Accumulations use long double to match R's sum().
#include <Rcpp.h>
#include <cmath>

// [[Rcpp::export]]
double ss_selection_loglik_cpp(const Rcpp::NumericVector& population_count,
                               const Rcpp::NumericVector& degree_value,
                               const Rcpp::NumericVector& sampled_count,
                               const Rcpp::NumericVector& depletion_before,
                               const Rcpp::NumericVector& offsets_flat,
                               const Rcpp::IntegerVector& offsets_lengths) {
  const int n_values = degree_value.size();
  const int n_draws = depletion_before.size();

  for (int j = 0; j < n_values; ++j) {
    if (population_count[j] < sampled_count[j] - 1e-9) {
      return R_NegInf;
    }
  }

  long double edge_ends_total = 0.0L;
  for (int j = 0; j < n_values; ++j) {
    edge_ends_total += degree_value[j] * population_count[j];
  }
  const double total = static_cast<double>(edge_ends_total);

  long double denominator = 0.0L;
  for (int i = 0; i < n_draws; ++i) {
    const double remaining = total - depletion_before[i];
    if (remaining <= 0.0) {
      return R_NegInf;
    }
    denominator += std::log(remaining);
  }

  long double numerator = 0.0L;
  int flat_position = 0;
  for (int j = 0; j < n_values; ++j) {
    long double value_sum = 0.0L;
    const int n_offsets = offsets_lengths[j];
    for (int o = 0; o < n_offsets; ++o) {
      const double factor = population_count[j] - offsets_flat[flat_position + o];
      if (factor <= 0.0) {
        return R_NegInf;
      }
      value_sum += std::log(factor);
    }
    flat_position += n_offsets;
    numerator += value_sum;
  }

  return static_cast<double>(numerator - denominator);
}
