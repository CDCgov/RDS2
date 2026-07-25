// C++ port of the SEEDED reversible fixed point -- the (S3) iteration of
// SEED_WEIGHTS.md §3.1, which augments (R2) with the design-weighted seed
// multinomial (S1). Lives here because it runs inside the parametric
// bootstrap (SEED_IMPLEMENTATION_PLAN.md Step 7); the R original is kept
// as reversible_theta_seeded_r in R/hcg-seeded.R and is the oracle
// (agreement checked in test_dual.R, T44).
//
// Semantics are a line-by-line transcription of that reference:
//   * support = pooled > 0, widened by the SEEDED-DIAGONAL rule (§4) --
//     every group with seed weight owns its diagonal, which self-collapses
//     when W_k <= t_k. ;
//   * nu = W. / sum_j(f_j / dbar_j), rate_k = (t_k. - W_k) / f_k, and the
//     cell update pooled / (rate_k + rate_l + nu (1/dbar_k + 1/dbar_l));
//   * opened diagonals take their exact first-order condition
//     f_k = (W_k - t_k.) dbar_k / nu, floored at 1e-12;
//   * unseeded (W = 0) runs the plain contraction with the flow-delta
//     test, seeded runs a monotone backtracking line search on the
//     augmented objective with an objective-improvement test.
//
// Summation order and accumulator width follow R's (column-major
// extraction, long double accumulation, sum() rounded to double before
// combining) so the two implementations agree to the last bit where the
// arithmetic permits.
#include <Rcpp.h>
#include <cfloat>
#include <cmath>
#include <vector>

namespace {

// rowSums() in long double, as R does.
void row_sums(const Rcpp::NumericMatrix& x, int m, std::vector<double>& out) {
  for (int i = 0; i < m; ++i) {
    long double total = 0.0L;
    for (int j = 0; j < m; ++j) {
      total += x(i, j);
    }
    out[i] = static_cast<double>(total);
  }
}

// The augmented objective: transition multinomial in theta plus the (S1)
// weighted seed multinomial in ybar. Constants dropped, exactly as in the
// reference implementation.
double augmented_loglik(const Rcpp::NumericMatrix& flow,
                        const Rcpp::NumericMatrix& counts,
                        const std::vector<double>& seed_tally,
                        const std::vector<double>& inv_dbar,
                        double tally_total,
                        bool any_observed,
                        int m,
                        std::vector<double>& row_flow_buf) {
  row_sums(flow, m, row_flow_buf);
  for (int i = 0; i < m; ++i) {
    if (seed_tally[i] > 0.0 && row_flow_buf[i] <= 0.0) {
      return R_NegInf;
    }
  }

  double value = 0.0;
  if (any_observed) {
    // theta = sweep(flow, 1, pmax(row_flow, .Machine$double.xmin), "/")
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < m; ++i) {
        if (counts(i, j) > 0.0) {
          const double denom =
            row_flow_buf[i] > DBL_MIN ? row_flow_buf[i] : DBL_MIN;
          if (flow(i, j) / denom <= 0.0) {
            return R_NegInf;
          }
        }
      }
    }
    long double total = 0.0L;
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < m; ++i) {
        if (counts(i, j) > 0.0) {
          const double denom =
            row_flow_buf[i] > DBL_MIN ? row_flow_buf[i] : DBL_MIN;
          total += counts(i, j) * std::log(flow(i, j) / denom);
        }
      }
    }
    value += static_cast<double>(total);
  }

  if (tally_total > 0.0) {
    long double scale_acc = 0.0L;
    for (int k = 0; k < m; ++k) {
      scale_acc += row_flow_buf[k] * inv_dbar[k];
    }
    const double scale_total = static_cast<double>(scale_acc);
    long double seed_acc = 0.0L;
    for (int k = 0; k < m; ++k) {
      if (seed_tally[k] > 0.0) {
        seed_acc += seed_tally[k] * std::log(row_flow_buf[k] * inv_dbar[k]);
      }
    }
    value = value + static_cast<double>(seed_acc) -
      tally_total * std::log(scale_total);
  }
  return value;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List reversible_theta_seeded_cpp(const Rcpp::NumericMatrix& counts,
                                       const Rcpp::NumericVector& seed_tally_in,
                                       const Rcpp::NumericVector& mean_degree,
                                       double tol,
                                       int max_iterations,
                                       Rcpp::Nullable<Rcpp::NumericMatrix> start) {
  const int m = counts.nrow();

  std::vector<double> seed_tally(m), inv_dbar(m), row_total(m);
  long double tally_acc = 0.0L;
  for (int k = 0; k < m; ++k) {
    seed_tally[k] = seed_tally_in[k];
    tally_acc += seed_tally_in[k];
    inv_dbar[k] = 1.0 / mean_degree[k];
  }
  const double tally_total = static_cast<double>(tally_acc);
  const bool seeded = tally_total > 0.0;

  row_sums(counts, m, row_total);

  Rcpp::NumericMatrix pooled(m, m);
  for (int j = 0; j < m; ++j) {
    for (int i = 0; i < m; ++i) {
      pooled(i, j) = counts(i, j) + counts(j, i);
    }
  }

  std::vector<char> support(m * m, 0);
  bool any_support = false;
  for (int j = 0; j < m; ++j) {
    for (int i = 0; i < m; ++i) {
      if (pooled(i, j) > 0.0) {
        support[i + j * m] = 1;
        any_support = true;
      }
    }
  }
  // SEEDED-DIAGONAL support rule (§4).
  std::vector<int> seed_diag_index;
  for (int k = 0; k < m; ++k) {
    if (seed_tally[k] > 0.0 && pooled(k, k) == 0.0) {
      seed_diag_index.push_back(k);
      support[k + k * m] = 1;
      any_support = true;
    }
  }
  std::vector<char> hole_b(m, 0);
  for (int k = 0; k < m; ++k) {
    long double prow = 0.0L;
    for (int j = 0; j < m; ++j) {
      prow += pooled(k, j);
    }
    hole_b[k] = (seed_tally[k] > 0.0 && prow == 0.0L) ? 1 : 0;
  }
  if (!any_support) {
    Rcpp::stop("no transition counts and no seed weight: nothing to fit");
  }

  bool any_observed = false;
  for (int j = 0; j < m && !any_observed; ++j) {
    for (int i = 0; i < m; ++i) {
      if (counts(i, j) > 0.0) { any_observed = true; break; }
    }
  }

  // Warm start: symmetric pooled counts, with any opened seeded diagonal
  // seeded proportional to its weight.
  Rcpp::NumericMatrix flow(m, m);
  if (start.isNotNull()) {
    Rcpp::NumericMatrix s(start.get());
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < m; ++i) {
        flow(i, j) = s(i, j);
      }
    }
  } else {
    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < m; ++i) {
        flow(i, j) = pooled(i, j) / 2.0 + (pooled(i, j) > 0.0 ? 1e-12 : 0.0);
      }
    }
    if (!seed_diag_index.empty()) {
      long double pooled_acc = 0.0L;
      bool any_pooled = false;
      for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) {
          pooled_acc += pooled(i, j);
          if (pooled(i, j) > 0.0) any_pooled = true;
        }
      }
      const double base_scale = any_pooled
        ? static_cast<double>(pooled_acc) / 2.0 : tally_total;
      const double denom = tally_total > 1.0 ? tally_total : 1.0;
      for (std::size_t z = 0; z < seed_diag_index.size(); ++z) {
        const int k = seed_diag_index[z];
        flow(k, k) = base_scale * seed_tally[k] / denom;
      }
    }
  }

  std::vector<double> row_flow(m), rate(m), loglik_buf(m);
  Rcpp::NumericMatrix proposal(m, m);
  Rcpp::NumericMatrix candidate(m, m);

  double loglik = seeded
    ? augmented_loglik(flow, counts, seed_tally, inv_dbar, tally_total,
                       any_observed, m, loglik_buf)
    : NA_REAL;
  int iterations = 0;
  bool converged = false;

  for (int iteration = 1; iteration <= max_iterations; ++iteration) {
    iterations = iteration;
    row_sums(flow, m, row_flow);
    double nu = 0.0;
    if (seeded) {
      long double scale_acc = 0.0L;
      for (int k = 0; k < m; ++k) {
        scale_acc += row_flow[k] * inv_dbar[k];
      }
      nu = tally_total / static_cast<double>(scale_acc);
    }
    for (int k = 0; k < m; ++k) {
      rate[k] = row_flow[k] > 0.0
        ? (row_total[k] - seed_tally[k]) / row_flow[k] : 0.0;
    }

    for (int j = 0; j < m; ++j) {
      for (int i = 0; i < m; ++i) {
        proposal(i, j) = flow(i, j);
        if (support[i + j * m] && pooled(i, j) > 0.0) {
          const double denominator =
            (rate[i] + rate[j]) + nu * (inv_dbar[i] + inv_dbar[j]);
          proposal(i, j) = denominator > 0.0
            ? pooled(i, j) / denominator : flow(i, j) * 10.0;
        }
      }
    }
    // Opened seeded diagonals, from their exact first-order condition.
    for (std::size_t z = 0; z < seed_diag_index.size(); ++z) {
      const int k = seed_diag_index[z];
      const double offdiag_mass = row_flow[k] - flow(k, k);
      const double target = (seed_tally[k] - row_total[k]) /
        (nu * inv_dbar[k]) - offdiag_mass;
      proposal(k, k) = target > 1e-12 ? target : 1e-12;
    }

    if (!seeded) {
      // Plain (R2) contraction: flow-delta convergence.
      double delta = 0.0;
      double max_flow = 0.0;
      for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) {
          const double updated =
            support[i + j * m] ? proposal(i, j) : flow(i, j);
          const double change = std::fabs(updated - flow(i, j));
          if (change > delta) delta = change;
          flow(i, j) = updated;
          if (updated > max_flow) max_flow = updated;
        }
      }
      if (delta < tol * (max_flow > 1.0 ? max_flow : 1.0)) {
        converged = true;
        break;
      }
    } else {
      // Monotone backtracking line search on the augmented objective.
      double gamma = 1.0;
      double loglik_new = R_NegInf;
      for (;;) {
        for (int j = 0; j < m; ++j) {
          for (int i = 0; i < m; ++i) {
            candidate(i, j) = support[i + j * m]
              ? std::exp((1.0 - gamma) * std::log(flow(i, j)) +
                         gamma * std::log(proposal(i, j)))
              : flow(i, j);
          }
        }
        loglik_new = augmented_loglik(candidate, counts, seed_tally, inv_dbar,
                                      tally_total, any_observed, m,
                                      loglik_buf);
        if (loglik_new >= loglik - 1e-13 * std::fabs(loglik) ||
            gamma < 1e-7) {
          break;
        }
        gamma /= 2.0;
      }
      const double improvement = loglik_new - loglik;
      for (int j = 0; j < m; ++j) {
        for (int i = 0; i < m; ++i) {
          flow(i, j) = candidate(i, j);
        }
      }
      loglik = loglik_new;
      if (improvement < tol * (1.0 + std::fabs(loglik))) {
        converged = true;
        break;
      }
    }
  }

  Rcpp::NumericVector row_flow_out(m);
  {
    std::vector<double> tmp(m);
    row_sums(flow, m, tmp);
    for (int k = 0; k < m; ++k) row_flow_out[k] = tmp[k];
  }
  Rcpp::NumericMatrix theta(m, m);
  for (int j = 0; j < m; ++j) {
    for (int i = 0; i < m; ++i) {
      const double denom =
        row_flow_out[i] > DBL_MIN ? row_flow_out[i] : DBL_MIN;
      theta(i, j) = flow(i, j) / denom;
    }
  }
  Rcpp::LogicalVector hole_b_out(m);
  for (int k = 0; k < m; ++k) hole_b_out[k] = hole_b[k] != 0;

  return Rcpp::List::create(
    Rcpp::Named("theta") = theta,
    Rcpp::Named("flow") = flow,
    Rcpp::Named("row_flow") = row_flow_out,
    Rcpp::Named("iterations") = iterations,
    Rcpp::Named("converged") = converged,
    Rcpp::Named("loglik") = seeded ? loglik : NA_REAL,
    Rcpp::Named("hole_b") = hole_b_out
  );
}
