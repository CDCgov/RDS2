// C++ engine for one HCG bootstrap replicate (hcg_bootstrap engine="cpp").
//
// Distributionally identical to the R engine -- the same seed-group,
// transition, and degree-table draws in the same recruitment order -- and
// driven by R's RNG (set.seed reproduces results), but it does NOT
// replicate the R engine's draw-for-draw stream: draws are plain
// cumulative-weight walks and binary searches over precomputed pool
// cumsums instead of sample.int's sorted-probability algorithm. Use
// engine="r" when bit-identity with RDS::HCG.bootstrap is required.
//
// Rows must be in recruitment order (every recruiter precedes its
// recruits); recruiter_index is 1-based with 0 marking seeds. Returns
// R_NilValue when a recruit's transition row has no positive mass (the
// caller retries the replicate, matching the R engine's abort semantics).
#include <Rcpp.h>
#include <algorithm>
#include <vector>

// Categorical draw from unnormalized non-negative weights with known
// positive total; falls back to the last positive index against
// floating-point shortfall in the cumulative walk.
static inline int draw_index(const double* weight, int m, double total) {
  const double u = unif_rand() * total;
  double cumulative = 0.0;
  int last_positive = 0;
  for (int k = 0; k < m; ++k) {
    if (weight[k] > 0.0) {
      cumulative += weight[k];
      last_positive = k;
      if (u < cumulative) {
        return k;
      }
    }
  }
  return last_positive;
}

// Size-biased draw from a group's observed-degree pool via its
// precomputed cumulative weights (pool_cumweight[hi - 1] is the total).
static inline double draw_pool(const Rcpp::NumericVector& pool_value,
                               const Rcpp::NumericVector& pool_cumweight,
                               int lo, int hi) {
  const double u = unif_rand() * pool_cumweight[hi - 1];
  const double* begin = &pool_cumweight[0] + lo;
  const double* end = &pool_cumweight[0] + hi;
  const int pick = lo + static_cast<int>(std::upper_bound(begin, end, u) -
                                         begin);
  return pool_value[pick < hi ? pick : hi - 1];
}

// [[Rcpp::export]]
SEXP hcg_boot_draw_cpp(const Rcpp::NumericMatrix& theta,
                       const Rcpp::NumericVector& y_hat,
                       const Rcpp::NumericVector& edge_ends,
                       const Rcpp::NumericVector& table_value,
                       const Rcpp::NumericVector& table_count,
                       const Rcpp::IntegerVector& table_offset,
                       const Rcpp::NumericVector& pool_value,
                       const Rcpp::NumericVector& pool_cumweight,
                       const Rcpp::IntegerVector& pool_offset,
                       const Rcpp::IntegerVector& recruiter_index,
                       const Rcpp::IntegerVector& seed_fixed_group,
                       const Rcpp::NumericVector& seed_fixed_degree,
                       bool small_fraction,
                       bool seed_depletion) {
  const int n = recruiter_index.size();
  const int m = y_hat.size();
  std::vector<double> running_count(table_count.begin(), table_count.end());
  std::vector<double> sampled_edge_ends(m, 0.0);
  std::vector<double> transition(m);
  Rcpp::IntegerVector group(n);
  Rcpp::NumericVector degree(n);

  double y_total = 0.0;
  for (int k = 0; k < m; ++k) {
    y_total += y_hat[k];
  }

  for (int i = 0; i < n; ++i) {
    if (recruiter_index[i] == 0) {
      // Seed: group from y_hat, or held at its observed value when
      // seed_fixed_group[i] > 0 (the conditional-on-seeds mode); degree
      // size-biased from the group's observed pool either way. Seeds
      // deplete nothing, as in the R engine.
      // TODO(remove-rds-compat): the draw-from-y_hat branch
      // (seed_fixed_group[i] == 0) and the seed_depletion flag below exist
      // only to reproduce RDS::HCG.bootstrap; simplify to fixed observed
      // groups with unconditional depletion when that contract is retired.
      const int g = seed_fixed_group[i] > 0
        ? seed_fixed_group[i] - 1
        : draw_index(&y_hat[0], m, y_total);
      group[i] = g + 1;
      // Design-weighted seed resampling (SEED_WEIGHTS.md section 6.2)
      // pins the seed's degree to the resampled tuple's value
      // (seed_fixed_degree[i] > 0); otherwise size-biased from the
      // group's observed pool, as always.
      degree[i] = seed_fixed_degree[i] > 0.0
        ? seed_fixed_degree[i]
        : draw_pool(pool_value, pool_cumweight,
                    pool_offset[g], pool_offset[g + 1]);
      if (seed_depletion && !small_fraction) {
        // Optionally let seeds consume their group's edge-ends and table
        // mass like any other sampled member (RDS's generator does not,
        // which biases replicate composition toward the seeded groups
        // when seeds are concentrated and the sampling fraction is
        // large). The drawn degree is an observed value, so it appears
        // in the group's table except when the empty-group global pool
        // was used.
        for (int j = table_offset[g]; j < table_offset[g + 1]; ++j) {
          if (table_value[j] == degree[i]) {
            running_count[j] = std::max(0.0, running_count[j] - 1.0);
            sampled_edge_ends[g] += degree[i];
            break;
          }
        }
      }
      continue;
    }

    const int from = group[recruiter_index[i] - 1] - 1;
    double transition_total = 0.0;
    for (int k = 0; k < m; ++k) {
      double p = theta(from, k);
      if (!small_fraction) {
        const double e = edge_ends[k];
        p = e > 0.0
          ? p * (e - sampled_edge_ends[k]) / e
          : 0.0;
      }
      if (!R_finite(p) || p < 0.0) {
        p = 0.0;
      }
      transition[k] = p;
      transition_total += p;
    }
    if (transition_total <= 0.0) {
      return R_NilValue;
    }
    const int to = draw_index(transition.data(), m, transition_total);
    group[i] = to + 1;

    const int lo = table_offset[to];
    const int hi = table_offset[to + 1];
    double weight_total = 0.0;
    for (int j = lo; j < hi; ++j) {
      if (running_count[j] > 0.0) {
        weight_total += running_count[j] * table_value[j];
      }
    }
    if (weight_total > 0.0) {
      const double u = unif_rand() * weight_total;
      double cumulative = 0.0;
      int pick = lo;
      for (int j = lo; j < hi; ++j) {
        if (running_count[j] > 0.0) {
          cumulative += running_count[j] * table_value[j];
          pick = j;
          if (u < cumulative) {
            break;
          }
        }
      }
      degree[i] = table_value[pick];
      if (!small_fraction) {
        running_count[pick] = std::max(0.0, running_count[pick] - 1.0);
        sampled_edge_ends[to] += degree[i];
      }
    } else {
      // Empty running table: size-biased draw from the observed pool.
      // Unreachable in finite-population mode with a coherent fit (an
      // empty table forces edge_ends = 0, which closes the group in the
      // transition step); kept for the small-fraction engine and safety.
      degree[i] = draw_pool(pool_value, pool_cumweight,
                            pool_offset[to], pool_offset[to + 1]);
      if (!small_fraction) {
        sampled_edge_ends[to] += degree[i];
      }
    }
  }

  return Rcpp::List::create(Rcpp::Named("group") = group,
                            Rcpp::Named("degree") = degree);
}
