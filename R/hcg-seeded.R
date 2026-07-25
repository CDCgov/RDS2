# Design-weighted seeds: the (S1) seed factor and the (S3) generalization
# of the reversible fixed point (SEED_WEIGHTS.md; SEED_IMPLEMENTATION_PLAN.md
# Step 1). Small-fraction branch only -- the finite-population Eq. (4)
# addend is Step 3.

# Internal: validate and normalize seed weights.
#
# The likelihood normalization convention (SEED_WEIGHTS.md section 5.3) is
# that sum(w) equals the seed sample's EFFECTIVE size, so valid supplied
# weights must have sum(w) > 1 (exactly 1 for a single seed, whose
# effective size can only be 1). Weights that violate this look like
# relative weights (sum <= 1) or expansion weights (sum > n_seeds); both
# are warned about and rescaled by dividing by sum(w^2)/sum(w), which
# lands the total exactly on Kish's n_eff = (sum w)^2 / sum(w^2) while
# preserving the relative structure.
#
# seed_weights is a full-length vector aligned with subject_id: a positive
# finite weight at every seed position, NA at every non-seed position.
# Returns NULL for NULL input, else list(weights, tally, n_eff, n_seeds)
# where tally is the per-group weighted seed count W_k (the (S1)
# sufficient statistic), in the order of levels(outcome).
normalize_seed_weights <- function(seed_weights, is_seed, outcome) {
  if (is.null(seed_weights)) {
    return(NULL)
  }
  if (length(seed_weights) != length(is_seed)) {
    stop("seed_weights must have one entry per subject (NA for non-seeds)",
         call. = FALSE)
  }
  has_weight <- !is.na(seed_weights)
  if (any(has_weight & !is_seed)) {
    stop("seed_weights supplied for non-seed subjects (seeds are the ",
         "subjects whose recruiter_id is not among subject_id)",
         call. = FALSE)
  }
  if (any(is_seed & !has_weight)) {
    stop("every seed needs a weight when seed_weights is supplied",
         call. = FALSE)
  }
  weights <- as.numeric(seed_weights[is_seed])
  if (!all(is.finite(weights)) || any(weights <= 0)) {
    stop("seed weights must be positive and finite", call. = FALSE)
  }
  n_seeds <- length(weights)
  total <- sum(weights)
  kish_total <- total^2 / sum(weights^2)
  rescale <- function(w) w * sum(w) / sum(w^2)
  if (n_seeds == 1L) {
    if (abs(total - 1) > 1e-8) {
      warning("single seed: its effective sample size is 1; rescaling the ",
              "seed weight to 1", call. = FALSE)
      weights <- 1
    }
  } else if (total <= 1 + 1e-12) {
    warning(sprintf(
      paste0("sum(seed_weights) = %.4g <= 1: weights look relative, not ",
             "normalized to an effective sample size; rescaling by ",
             "sum(w^2)/sum(w) so they total Kish's n_eff = %.4g"),
      total, kish_total
    ), call. = FALSE)
    weights <- rescale(weights)
  } else if (total > n_seeds * (1 + 1e-8)) {
    warning(sprintf(
      paste0("sum(seed_weights) = %.4g exceeds the number of seeds (%d): ",
             "weights look like expansion weights; rescaling by ",
             "sum(w^2)/sum(w) so they total Kish's n_eff = %.4g"),
      total, n_seeds, kish_total
    ), call. = FALSE)
    weights <- rescale(weights)
  }
  seed_outcome <- outcome[is_seed]
  tally <- vapply(
    levels(outcome),
    function(g) sum(weights[seed_outcome == g]),
    numeric(1)
  )
  list(weights = weights, tally = tally, n_eff = sum(weights),
       n_seeds = n_seeds)
}


# (A seed-informed warm start -- rescaling the recruitment fit to the
# effective-size blend of the recruitment and seed prevalences -- was tried
# and rejected: it is 10-20% SLOWER in wall-clock, because the upfront
# recruitment fit plus Sinkhorn scaling costs more than the few seeded
# iterations it saves. The line search recovers from the plain pooled/2
# start fast enough that a fancier start does not pay for itself, and it
# changed no converged estimate. See studies/random_seed/small_fraction.)

# Seed-weighted reversible (balance-constrained) MLE -- the (S3) fixed point.
# Implementation in C++ (src/reversible_theta_seeded.cpp), because this runs
# inside the parametric bootstrap; the R original is kept below as
# reversible_theta_seeded_r for reference and comparison (agreement checked
# in test_dual.R, T44). Validation and dimnames follow the reference.
reversible_theta_seeded <- function(transition_counts,
                                    seed_tally,
                                    mean_degree,
                                    tol = 1e-12,
                                    max_iterations = 10000L,
                                    start = NULL) {
  counts <- unclass(as.matrix(transition_counts))
  m <- nrow(counts)
  stopifnot(m == ncol(counts))
  seed_tally <- as.numeric(seed_tally)
  stopifnot(length(seed_tally) == m, all(seed_tally >= 0))
  mean_degree <- as.numeric(mean_degree)
  stopifnot(length(mean_degree) == m, all(is.finite(mean_degree)),
            all(mean_degree > 0))
  if (!is.null(start)) {
    start <- unclass(as.matrix(start))
    stopifnot(all(dim(start) == m))
  }
  fit <- reversible_theta_seeded_cpp(counts, seed_tally, mean_degree, tol,
                                     as.integer(max_iterations), start)
  dimnames(fit$theta) <- dimnames(counts)
  dimnames(fit$flow) <- dimnames(counts)
  names(fit$row_flow) <- rownames(counts)
  fit$seed_tally <- seed_tally
  names(fit$hole_b) <- rownames(counts)
  fit
}

# Reference R implementation of the seeded fixed point -- the original of
# the C++ port above, kept unexported for reference, comparison, and
# profiling.
#
#   flow[k, l] <- pooled[k, l] /
#     ((rt[k] - W[k]) / f[k] + (rt[l] - W[l]) / f[l] +
#      nu * (1 / dbar[k] + 1 / dbar[l])),
#   nu = sum(W) / sum_j(f[j] / dbar[j]),
#
# maximizing l_tr + l_seed with l_seed = sum_k W_k log ybar_k and
# ybar_k proportional to f_k / dbar_k.
#
# Two regimes, kept deliberately simple (the empirical study is in
# studies/random_seed/small_fraction: studies 4-5 and the solver probes):
#
#   * UNSEEDED (sum(W) == 0): the plain (R2) fixed point with flow-delta
#     convergence -- bit-for-bit identical to reversible_theta_mle
#     (test T29). Concave problem, a guaranteed contraction; needs nothing
#     more.
#
#   * SEEDED (sum(W) > 0): the same map with a MONOTONE line search. The
#     augmented objective is not concave (SEED_WEIGHTS.md (S9)), and when a
#     group is seed-heavy relative to its recruitment (t_k. < W_k, the
#     (S3) denominator goes negative -- routine under starfish, where short
#     chains make recruitments per group small next to the seed weight) the
#     raw map oscillates. Each sweep is therefore accepted through geometric
#     backtracking toward the current iterate (log-linear interpolation
#     preserves symmetry, positivity, and the support), so the objective
#     never decreases. This was validated as the reliable choice: fixed and
#     severity-adaptive damping and a cheaper residual-norm merit all left a
#     few percent of extreme seed-heavy cases non-converged or stranded at
#     the wrong point, while objective backtracking converges every case.
#     Convergence is declared when the objective stops improving -- which is
#     FREE, since the line search already evaluates it -- so no separate
#     plateau or gradient machinery is needed. The multistart of an earlier
#     draft was removed: under a valid probability seed design (weights
#     spread roughly in proportion to prevalence) the objective is
#     effectively unimodal (0 of 765 valid-design draws showed a second
#     basin); genuine multimodality appears only when seed weight is
#     concentrated in one group (max(W)/sum(W) -> 1), a degenerate design
#     the method should not be used on (SEED_WEIGHTS.md section 3.4).
#
# Cells with a nonpositive denominator are proposed as a 10x expansion (the
# unconstrained cell wants to grow); the line search sizes the actual step.
# Hole B support: a group with seed weight but no transition counts in
# either direction gets its DIAGONAL cell opened (theta_kk = 1) and updated
# by its exact first-order condition f_k = W_k * dbar_k / nu, so its
# prevalence comes out proportional to its seed weight (test T33). `start`
# is an optional starting flow (uniqueness checks); the default warm start
# is the symmetric pooled counts, as unseeded.
reversible_theta_seeded_r <- function(transition_counts,
                                      seed_tally,
                                      mean_degree,
                                      tol = 1e-12,
                                      max_iterations = 10000L,
                                      start = NULL) {
  counts <- unclass(as.matrix(transition_counts))
  m <- nrow(counts)
  stopifnot(m == ncol(counts))
  seed_tally <- as.numeric(seed_tally)
  stopifnot(length(seed_tally) == m, all(seed_tally >= 0))
  mean_degree <- as.numeric(mean_degree)
  stopifnot(length(mean_degree) == m, all(is.finite(mean_degree)),
            all(mean_degree > 0))
  tally_total <- sum(seed_tally)
  seeded <- tally_total > 0
  inv_dbar <- 1 / mean_degree
  row_total <- rowSums(counts)
  pooled <- counts + t(counts)

  support <- pooled > 0
  # SEEDED-DIAGONAL support rule: every group with seed weight gets its
  # diagonal cell opened (theta_kk) if the data did not already open it.
  # The diagonal is the group's only PRIVATE cell -- off-diagonal cells
  # are shared with a partner row, so without it a seeded group whose
  # support is all cross-cells has its row sum TIED to its partners' and
  # surplus seed weight (W_k > t_k.) cannot be expressed: with a single
  # recruitment linking a seeded and an unseeded group, the constrained
  # fit splits the seed weight equally between them (measured; see
  # studies/random_seed/conflict). The open diagonal is self-regulating:
  # its first-order condition (t_k. - W_k)/f_k + nu/dbar_k = 0 has an
  # interior solution iff W_k > t_k., and collapses to the boundary at 0
  # otherwise -- so on ordinary data (every row's recruitment count
  # exceeding its seed weight) this changes nothing beyond numerical
  # dust. Hole B (zero pooled row) is the t_k. = 0 special case.
  seed_diag <- seed_tally > 0 & diag(pooled) == 0
  seed_diag_index <- which(seed_diag)
  if (length(seed_diag_index)) {
    support[cbind(seed_diag_index, seed_diag_index)] <- TRUE
  }
  hole_b <- seed_tally > 0 & rowSums(pooled) == 0
  hole_b_index <- which(hole_b)
  if (!any(support)) {
    stop("no transition counts and no seed weight: nothing to fit",
         call. = FALSE)
  }

  # Augmented objective (constants dropped): transition multinomial in theta
  # plus the (S1) weighted seed multinomial in ybar. Only evaluated on the
  # seeded path (the line-search merit and the convergence test).
  augmented_loglik <- function(flow) {
    row_flow <- rowSums(flow)
    if (any(seed_tally > 0 & row_flow <= 0)) {
      return(-Inf)
    }
    value <- 0
    observed <- counts > 0
    if (any(observed)) {
      theta <- sweep(flow, 1, pmax(row_flow, .Machine$double.xmin), "/")
      if (any(theta[observed] <= 0)) {
        return(-Inf)
      }
      value <- value + sum(counts[observed] * log(theta[observed]))
    }
    if (tally_total > 0) {
      scale_total <- sum(row_flow * inv_dbar)
      positive <- seed_tally > 0
      value <- value +
        sum(seed_tally[positive] *
              log(row_flow[positive] * inv_dbar[positive])) -
        tally_total * log(scale_total)
    }
    value
  }

  # Warm start: symmetric pooled counts (as unseeded), with any Hole B
  # diagonal seeded proportional to its weight so a seeds-only group starts
  # positive. An explicit `start` (a symmetric flow on the same support)
  # overrides it (uniqueness checks).
  if (is.null(start)) {
    flow <- pooled / 2 + 1e-12 * (pooled > 0)
    if (length(seed_diag_index)) {
      base_scale <- if (any(pooled > 0)) sum(pooled) / 2 else tally_total
      flow[cbind(seed_diag_index, seed_diag_index)] <-
        base_scale * seed_tally[seed_diag_index] / max(tally_total, 1)
    }
  } else {
    flow <- unclass(as.matrix(start))
    stopifnot(all(dim(flow) == m))
  }

  loglik <- if (seeded) augmented_loglik(flow) else NA_real_
  iterations <- 0L
  converged <- FALSE
  for (iteration in seq_len(max_iterations)) {
    iterations <- iteration
    row_flow <- rowSums(flow)
    nu <- if (seeded) tally_total / sum(row_flow * inv_dbar) else 0
    rate <- ifelse(row_flow > 0, (row_total - seed_tally) / row_flow, 0)
    denominator <- outer(rate, rate, "+") +
      nu * outer(inv_dbar, inv_dbar, "+")
    proposal <- flow
    usable <- support & pooled > 0 & denominator > 0
    proposal[usable] <- pooled[usable] / denominator[usable]
    expand <- support & pooled > 0 & denominator <= 0
    proposal[expand] <- flow[expand] * 10
    if (length(seed_diag_index)) {
      # Opened seeded diagonals, from the exact first-order condition:
      # interior at f_k = (W_k - t_k.) dbar_k / nu, so the diagonal cell
      # targets that row sum minus the row's off-diagonal mass; a
      # nonpositive target means W_k <= t_k. (no surplus) and the cell
      # collapses toward the boundary. Hole B (t_k. = 0, no off-diagonal
      # mass) reduces to f_k = W_k dbar_k / nu, as before.
      offdiag_mass <- rowSums(flow)[seed_diag_index] -
        flow[cbind(seed_diag_index, seed_diag_index)]
      target <- (seed_tally[seed_diag_index] -
                   row_total[seed_diag_index]) /
        (nu * inv_dbar[seed_diag_index]) - offdiag_mass
      proposal[cbind(seed_diag_index, seed_diag_index)] <-
        pmax(target, 1e-12)
    }

    if (!seeded) {
      # Plain (R2) contraction: flow-delta convergence, bit-exact vs
      # reversible_theta_mle.
      new_flow <- flow
      new_flow[support] <- proposal[support]
      delta <- max(abs(new_flow - flow))
      flow <- new_flow
      if (delta < tol * max(1, max(flow))) {
        converged <- TRUE
        break
      }
    } else {
      # Monotone backtracking line search on the augmented objective.
      gamma <- 1
      repeat {
        candidate <- flow
        candidate[support] <- exp((1 - gamma) * log(flow[support]) +
                                    gamma * log(proposal[support]))
        loglik_new <- augmented_loglik(candidate)
        if (loglik_new >= loglik - 1e-13 * abs(loglik) || gamma < 1e-7) {
          break
        }
        gamma <- gamma / 2
      }
      improvement <- loglik_new - loglik
      flow <- candidate
      loglik <- loglik_new
      # Converge when the objective stops improving (free -- the line
      # search already evaluated it). Catches both the ordinary optimum
      # and the weakly identified within-row theta ridge, where the map
      # crawls without moving y_hat or the objective.
      if (improvement < tol * (1 + abs(loglik))) {
        converged <- TRUE
        break
      }
    }
  }

  row_flow <- rowSums(flow)
  theta <- sweep(flow, 1, pmax(row_flow, .Machine$double.xmin), "/")
  dimnames(theta) <- dimnames(counts)
  dimnames(flow) <- dimnames(counts)
  names(row_flow) <- rownames(counts)
  list(
    theta = theta,
    flow = flow,
    row_flow = row_flow,
    iterations = iterations,
    converged = converged,
    loglik = if (seeded) loglik else NA_real_,
    seed_tally = seed_tally,
    hole_b = hole_b
  )
}
