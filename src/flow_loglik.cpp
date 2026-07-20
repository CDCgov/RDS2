// C++ port of the Eq. (4) transition negative log-likelihood at a flow
// matrix (the inner objective of hcg_transition_ml, evaluated hundreds of
// times per fit by L-BFGS-B). Semantics identical to the R closure
// flow_negative_loglik in hcg-dual.R:
//   * only the RECRUIT'S OWN availability u^i_{c_i} must be strictly
//     positive; other groups' availability is clamped at 0 (a fully
//     depleted group contributes nothing to the denominator);
//   * infeasible own-availability returns the sloped penalty
//     penalty_level * (1 + total violation / depletion_scale);
//   * a feasible but non-finite value returns penalty_level.
// Accumulations use long double to match R's sum().
#include <Rcpp.h>
#include <cfloat>
#include <cmath>

// [[Rcpp::export]]
Rcpp::List flow_negative_loglik_cpp(const Rcpp::NumericMatrix& flow,
                                    const Rcpp::NumericMatrix& depletion_by_group,
                                    const Rcpp::IntegerVector& recruiter_group,
                                    const Rcpp::IntegerVector& recruit_group,
                                    const Rcpp::NumericVector& mean_degree,
                                    double population_size,
                                    double penalty_level,
                                    double depletion_scale) {
  const int n_groups = flow.ncol();
  const int n_recruits = depletion_by_group.nrow();

  std::vector<double> row_flow(n_groups), edge_ends(n_groups);
  long double inverse_sum = 0.0L;
  for (int g = 0; g < n_groups; ++g) {
    long double total = 0.0L;
    for (int h = 0; h < n_groups; ++h) {
      total += flow(g, h);
    }
    row_flow[g] = static_cast<double>(total);
    if (row_flow[g] > 0.0) {
      inverse_sum += row_flow[g] / mean_degree[g];
    }
  }
  for (int g = 0; g < n_groups; ++g) {
    edge_ends[g] = row_flow[g] > 0.0
      ? population_size * row_flow[g] / static_cast<double>(inverse_sum)
      : 0.0;
  }

  // Own availability and the feasibility wall.
  long double violation = 0.0L;
  bool feasible = true;
  for (int i = 0; i < n_recruits; ++i) {
    const int own_group = recruit_group[i] - 1;
    const double own = edge_ends[own_group] - depletion_by_group(i, own_group);
    if (own <= 0.0) {
      feasible = false;
      if (-own > 0.0) {
        violation += -own;
      }
    }
  }
  if (!feasible) {
    const double value = penalty_level *
      (1.0 + static_cast<double>(violation) / depletion_scale);
    return Rcpp::List::create(Rcpp::Named("value") = value,
                              Rcpp::Named("feasible") = false);
  }

  // theta[g, h] = flow[g, h] / max(row_flow[g], DBL_MIN)
  std::vector<double> theta(n_groups * n_groups);
  for (int g = 0; g < n_groups; ++g) {
    const double denom = row_flow[g] > DBL_MIN ? row_flow[g] : DBL_MIN;
    for (int h = 0; h < n_groups; ++h) {
      theta[g + n_groups * h] = flow(g, h) / denom;
    }
  }

  long double sum_log_theta = 0.0L;
  long double sum_log_own = 0.0L;
  long double sum_log_denominator = 0.0L;
  for (int i = 0; i < n_recruits; ++i) {
    const int from = recruiter_group[i] - 1;
    const int own_group = recruit_group[i] - 1;
    long double denominator = 0.0L;
    double own_availability = 0.0;
    for (int k = 0; k < n_groups; ++k) {
      if (row_flow[k] <= 0.0) {
        continue;
      }
      double avail = edge_ends[k] - depletion_by_group(i, k);
      if (avail < 0.0) {
        avail = 0.0;
      }
      const double availability = avail / edge_ends[k];
      denominator += theta[from + n_groups * k] * availability;
      if (k == own_group) {
        own_availability = availability;
      }
    }
    sum_log_theta += std::log(theta[from + n_groups * own_group]);
    sum_log_own += std::log(own_availability);
    sum_log_denominator += std::log(static_cast<double>(denominator));
  }

  double value = -static_cast<double>(
    sum_log_theta + sum_log_own - sum_log_denominator);
  if (!std::isfinite(value)) {
    value = penalty_level;
  }
  return Rcpp::List::create(Rcpp::Named("value") = value,
                            Rcpp::Named("feasible") = true);
}

// Analytic gradient of the objective above with respect to the LOG free
// cells of the symmetric flow -- SS_OPTIMIZATION.md section III.7, equations
// (R11)-(R13), negated for the minimization convention and multiplied by the
// cell values for the log coordinates. free_cells is the n_cells x 2
// (1-based) index matrix of the supported upper-triangle cells, in the same
// order as the optimizer's parameter vector (cell 1 pinned; the caller drops
// component 1, which by the Euler identity is minus the sum of the rest).
// On the penalty branch (some own-availability <= 0) the gradient is that of
// the sloped violation-mass surrogate, so line-search excursions across the
// wall point back toward the region.
// [[Rcpp::export]]
Rcpp::NumericVector flow_loglik_gradient_cpp(
    const Rcpp::NumericMatrix& flow,
    const Rcpp::IntegerMatrix& free_cells,
    const Rcpp::NumericMatrix& depletion_by_group,
    const Rcpp::IntegerVector& recruiter_group,
    const Rcpp::IntegerVector& recruit_group,
    const Rcpp::NumericVector& mean_degree,
    double population_size,
    double penalty_level,
    double depletion_scale) {
  const int n_groups = flow.ncol();
  const int n_recruits = depletion_by_group.nrow();
  const int n_cells = free_cells.nrow();

  // Unordered (g, h) -> free-cell index lookup.
  std::vector<int> cell_of(n_groups * n_groups, -1);
  for (int j = 0; j < n_cells; ++j) {
    const int g = free_cells(j, 0) - 1;
    const int h = free_cells(j, 1) - 1;
    cell_of[g + n_groups * h] = j;
    cell_of[h + n_groups * g] = j;
  }

  std::vector<double> row_flow(n_groups), edge_ends(n_groups);
  long double normalizer = 0.0L;  // S = sum_j f_j / dbar_j
  for (int g = 0; g < n_groups; ++g) {
    long double total = 0.0L;
    for (int h = 0; h < n_groups; ++h) {
      total += flow(g, h);
    }
    row_flow[g] = static_cast<double>(total);
    if (row_flow[g] > 0.0) {
      normalizer += row_flow[g] / mean_degree[g];
    }
  }
  const double S = static_cast<double>(normalizer);
  for (int g = 0; g < n_groups; ++g) {
    edge_ends[g] = row_flow[g] > 0.0
      ? population_size * row_flow[g] / S : 0.0;
  }

  Rcpp::NumericVector gradient(n_cells);

  // Feasibility (own availability), and the penalty branch's E-gradient.
  bool feasible = true;
  std::vector<double> de_value(n_groups, 0.0);  // d(value)/d(E_k)
  for (int i = 0; i < n_recruits; ++i) {
    const int own_group = recruit_group[i] - 1;
    const double own = edge_ends[own_group] - depletion_by_group(i, own_group);
    if (own <= 0.0) {
      feasible = false;
      if (own < 0.0) {
        de_value[own_group] -= penalty_level / depletion_scale;
      }
    }
  }

  if (feasible) {
    // gamma_k (R12) and the per-cell direct channel, one O(n m) pass.
    std::vector<double> gamma(n_groups, 0.0);
    std::vector<double> avail_k(n_groups);
    for (int i = 0; i < n_recruits; ++i) {
      const int from = recruiter_group[i] - 1;
      const int own_group = recruit_group[i] - 1;
      // availabilities and v_i for this recruit
      long double v = 0.0L;
      for (int k = 0; k < n_groups; ++k) {
        double a = 0.0;
        if (row_flow[k] > 0.0) {
          const double u = edge_ends[k] - depletion_by_group(i, k);
          a = u > 0.0 ? u / edge_ends[k] : 0.0;
        }
        avail_k[k] = a;
        v += flow(from, k) * a;
      }
      const double v_i = static_cast<double>(v);
      const double own_avail = avail_k[own_group];
      // direct channel: +1/F at the observed cell, -a_k / v on row `from`
      gradient[cell_of[from + n_groups * own_group]] +=
        1.0 / flow(from, own_group);
      for (int k = 0; k < n_groups; ++k) {
        if (row_flow[k] <= 0.0) {
          continue;
        }
        const int j = cell_of[from + n_groups * k];
        if (j >= 0) {
          gradient[j] -= avail_k[k] / v_i;
        }
        // availability channel (R12), masked on the clamped set
        const double u = edge_ends[k] - depletion_by_group(i, k);
        if (u > 0.0) {
          const double bracket = (k == own_group ? 1.0 / own_avail : 0.0) -
            flow(from, k) / v_i;
          gamma[k] += depletion_by_group(i, k) /
            (edge_ends[k] * edge_ends[k]) * bracket;
        }
      }
    }
    // ell-convention -> minimized value: d(value)/dE = -gamma
    for (int k = 0; k < n_groups; ++k) {
      de_value[k] = -gamma[k];
    }
    // negate the direct channel likewise
    for (int j = 0; j < n_cells; ++j) {
      gradient[j] = -gradient[j];
    }
  }

  // beta chain (iii): d(value)/df_l, then assembly over cells, then log
  // coordinates. Shared by both branches.
  long double weighted = 0.0L;  // sum_k d(value)/dE_k * E_k
  for (int k = 0; k < n_groups; ++k) {
    weighted += de_value[k] * edge_ends[k];
  }
  std::vector<double> beta(n_groups, 0.0);
  for (int l = 0; l < n_groups; ++l) {
    if (row_flow[l] > 0.0) {
      beta[l] = (population_size / S) * de_value[l] -
        static_cast<double>(weighted) / (S * mean_degree[l]);
    }
  }
  for (int j = 0; j < n_cells; ++j) {
    const int g = free_cells(j, 0) - 1;
    const int h = free_cells(j, 1) - 1;
    double total = gradient[j] + beta[g];
    if (g != h) {
      total += beta[h];
    }
    gradient[j] = total * flow(g, h);  // d/d(log cell)
  }
  return gradient;
}
