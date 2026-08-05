# Dual-likelihood HCG estimation.
#
# The full HCG likelihood factors, per non-seed subject, into
#   (selection: which individual, PPSWOR within the recruit's group) x
#   (transition: which group, the paper's Eq. (4) factor).
# The published estimator keeps only the transition factor and estimates the
# group mean degrees from a Monte Carlo successive-sampling draw. Here both
# factors are maximized:
#   block A -- transitions: the reversible (balance-constrained) MLE of theta,
#     giving prevalence y_hat[k] proportional to row_flow[k] / mean_degree[k];
#   block B -- degrees: ss_fixed_point() (Gile's estimating equation
#     solved deterministically -- see SS_MLE_SOLVER.md section 9), per group,
#     with the group sizes N_g fixed at block A's values.
# The two blocks are alternated. See HCG_REVERSIBLE_THETA.md sections 4 and
# 6.7, and SS_OPTIMIZATION.md Part III.

# Internal: detect the two structural degeneracies of the transition table,
# exact mirror images of each other in the reversible fixed point:
#
#   never_in : a sampled group with ZERO INCOMING off-diagonal counts.
#     f_g -> 0 is an exact ray; the prevalence collapses toward the
#     smallest value consistent with the feasibility lower bound (at small
#     fraction, toward zero). Routine when all seeds sit in one group and
#     chains are short.
#   never_out: a sampled group that recruits (rt_g > 0) but with ZERO
#     OUTGOING off-diagonal counts -- every recruitment stayed inside the
#     group, so t_gg / rt_g = 1 and the diagonal flow cell alone
#     regenerates the row sum: f_g -> Inf is an exact ray and the
#     prevalence is driven toward the LARGEST value consistent with the
#     upper feasibility bound (toward one at small fraction). Exposed by
#     small low-degree groups under high homophily.
#
# In both cases the group's prevalence is not identified by the
# recruitment structure, and (unlike never_in at high fraction, where the
# depletion information plus multistart recover an interior mode) never_out
# is not rescuable: the likelihood is monotone along the ray up to the
# boundary. A group with NO recruitments at all (rt_g = 0) is the benign
# third case -- shape imputed, scale identified by incoming -- and is not
# flagged.
warn_structural_degeneracies <- function(transition_counts, sampled_counts,
                                         seed_tally = NULL) {
  counts <- unclass(as.matrix(transition_counts))
  if (nrow(counts) < 2) {
    return(invisible(list(never_in = integer(0), never_out = integer(0))))
  }
  sampled <- as.numeric(sampled_counts) > 0
  incoming <- colSums(counts) - diag(counts)
  outgoing <- rowSums(counts) - diag(counts)
  row_total <- rowSums(counts)
  never_in <- which(incoming == 0 & sampled)
  never_out <- which(outgoing == 0 & row_total > 0 & sampled)
  if (!is.null(seed_tally)) {
    # Design-weighted seeds repair both rays (SEED_WEIGHTS.md section 4):
    # a group with seed weight is identified by the seed factor even with
    # no incoming counts (its f_g -> 0 ray costs the objective -Inf), and
    # a within-only recruiting group's f_g -> Inf ray is blocked whenever
    # any OTHER group carries seed weight (it would drive their
    # prevalences to zero). Only warn where the ray survives.
    tally <- as.numeric(seed_tally)
    never_in <- never_in[tally[never_in] <= 0]
    never_out <- never_out[sum(tally) - tally[never_out] <= 0]
  }
  # The reserved missing-data level is an internal device; naming it in a
  # user-facing warning ("group ~~~excluded~~~ recruited only within itself")
  # is noise about a group the user never created and never sees in output.
  never_in <- never_in[!(colnames(counts)[never_in] %in% .rds_reserved)]
  never_out <- never_out[!(rownames(counts)[never_out] %in% .rds_reserved)]
  if (length(never_in)) {
    warning(
      "group(s) ", paste(colnames(counts)[never_in], collapse = ", "),
      " were sampled but never recruited into from another group: their ",
      "prevalence is identified only through reversibility-imputed flow ",
      "and may collapse toward zero (were all seeds placed there?)",
      call. = FALSE
    )
  }
  if (length(never_out)) {
    warning(
      "group(s) ", paste(rownames(counts)[never_out], collapse = ", "),
      " recruited only within themselves (no outgoing cross-group ",
      "recruitments): their prevalence is not identified and is driven ",
      "toward the largest value the feasibility bounds allow",
      call. = FALSE
    )
  }
  invisible(list(never_in = never_in, never_out = never_out))
}

#' Reversible (balance-constrained) MLE of the HCG transition matrix
#'
#' Fixed point (R2): `flow[k, l] <- pooled[k, l] / (row_total[k] / row_flow[k]`
#' `+ row_total[l] / row_flow[l])`, where pooled = counts + t(counts). The
#' fitted chain satisfies the HCG flow-balance identity exactly; structural
#' zeros (`pooled[k, l] == 0`) stay exactly zero.
#'
#' @param transition_counts Square matrix of recruiter-group by
#'   recruit-group counts (rows = recruiter's group).
#' @param tol Convergence tolerance on the flow matrix.
#' @param max_iterations Cap on fixed-point iterations.
#' @return List with `theta` (row-stochastic), the symmetric `flow` matrix,
#'   and its row sums `row_flow` (proportional to group edge-end totals).
#' @examples
#' data(rdsmadrona)
#' # Recruiter-group by recruit-group counts.
#' counts <- with(rdsmadrona, table(disease[match(recruiter_id, id)], disease))
#' fit <- hcg_transition(counts)
#' fit$theta          # row-stochastic mixing matrix
#' rowSums(fit$flow)  # proportional to group edge-end totals
#' @export
hcg_transition <- function(transition_counts,
                                 tol = 1e-12,
                                 max_iterations = 10000L) {
  counts <- unclass(as.matrix(transition_counts))
  stopifnot(nrow(counts) == ncol(counts))
  # Implementation in C++ (src/reversible_theta.cpp); the R original is
  # kept below as hcg_transition_r for reference and comparison
  # (bit-for-bit agreement checked in test_dual.R). Dimnames follow the
  # reference: theta and flow carry the count matrix's dimnames, row_flow
  # its row names.
  fit <- reversible_theta_mle_cpp(counts, tol, as.integer(max_iterations))
  dimnames(fit$theta) <- dimnames(counts)
  dimnames(fit$flow) <- dimnames(counts)
  names(fit$row_flow) <- rownames(counts)
  fit
}

# Reference R implementation of the reversible fixed point -- the original
# of the C++ port above, kept unexported for reference, comparison, and
# profiling.
hcg_transition_r <- function(transition_counts,
                                   tol = 1e-12,
                                   max_iterations = 10000L) {
  counts <- unclass(as.matrix(transition_counts))
  stopifnot(nrow(counts) == ncol(counts))
  row_total <- rowSums(counts)
  pooled <- counts + t(counts)

  flow <- pooled / 2 + 1e-12 * (pooled > 0)
  delta <- Inf
  iterations <- 0L
  for (iteration in seq_len(max_iterations)) {
    iterations <- iteration
    row_flow <- rowSums(flow)
    rate <- ifelse(row_flow > 0, row_total / row_flow, 0)
    denominator <- outer(rate, rate, "+")
    flow_new <- ifelse(pooled > 0 & denominator > 0,
      pooled / denominator, 0
    )
    delta <- max(abs(flow_new - flow))
    flow <- flow_new
    if (delta < tol) {
      break
    }
  }

  row_flow <- rowSums(flow)
  theta <- sweep(flow, 1, pmax(row_flow, .Machine$double.xmin), "/")
  dimnames(theta) <- dimnames(counts)
  list(
    theta = theta,
    flow = flow,
    row_flow = row_flow,
    iterations = iterations,
    converged = delta < tol
  )
}

# Internal: package a fitted flow matrix into the transition-fit return shape.
finalize_transition_fit <- function(flow, log_likelihood, method) {
  row_flow <- rowSums(flow)
  list(
    flow = flow,
    row_flow = row_flow,
    theta = sweep(flow, 1, pmax(row_flow, .Machine$double.xmin), "/"),
    log_likelihood = log_likelihood,
    method = method
  )
}

# Internal: the finite-population transition likelihood (the paper's Eq. (4))
# in flow coordinates. theta = flow / rowSums(flow) with flow symmetric, so
# the search lives on the balance manifold; structural zeros (no pooled count
# in either direction) are pinned at exactly zero; the overall scale of flow
# is unidentified and the first free cell is pinned at 1. Group edge-end
# totals are e_k = N * f_k / sum_j(f_j / mean_degree_j) (the flow-coordinate
# version of N_k dbar_k), and u^i_k = e_k minus the degrees of previously
# sampled members of group k -- seeds deplete, as everywhere else.
#
# The population-consistency lower bound e_k >= maxdep_k (no group can have
# fewer population edge-ends than were sampled from it) is a lower bound on
# each group's prevalence, lb_k = maxdep_k / (N * dbar_k). A feasible flow
# exists iff these floors fit on the simplex, sum_k lb_k < 1 -- a closed-form
# test evaluated up front. If it fails (near census), the function errors; if
# it holds, penalized L-BFGS-B over log-flow finds the interior.
# Project a symmetric flow into the feasible region of the finite-population
# transition likelihood (Eq. (4)): each active group's implied edge-end total
# e_k = N * f_k / sum_j(f_j / dbar_j) must exceed its sampled depletion
# maxdep_k. The region is nonempty by the caller's closed-form test
# (sum of the prevalence floors < 1), but a flow built without reference to
# depletion -- the reversible fit, or a previous pass's fit at different mean
# degrees -- routinely sits outside it at high sampling fraction. Starting
# the optimizer outside is not self-correcting: the infeasibility penalty
# measures total violation mass, which has a spurious minimum at "starve the
# smallest group to feed the large ones" -- reached at the log-cell box
# corner, where the objective is numerically flat and L-BFGS-B converges
# stranded outside the region. Started inside, every accepted iterate stays
# inside (the penalty level exceeds any feasible value).
#
# The projection: water-fill the flow's implied prevalences onto the floors
# lb_k = maxdep_k / (N * dbar_k), with margin so the result is strictly
# interior, then rescale the flow to the repaired row sums by symmetric
# Sinkhorn scaling flow * outer(s, s), which preserves symmetry and the
# support pattern. Returns the flow unchanged when it is already feasible.
feasible_flow <- function(flow, mean_degree, population_size, maxdep) {
  row_totals <- rowSums(flow)
  active <- row_totals > 0
  inverse_sum <- sum(row_totals[active] / mean_degree[active])
  edge_ends <- ifelse(active, population_size * row_totals / inverse_sum, 0)
  if (all(edge_ends[active] > maxdep[active])) {
    return(flow)
  }

  lower_bounds <- ifelse(active & mean_degree > 0,
    maxdep / (population_size * mean_degree), 0
  )
  total_floor <- sum(lower_bounds)
  margin <- min(0.25, 0.5 * (1 - total_floor) / total_floor)
  floors <- lower_bounds * (1 + margin)

  prevalence <- ifelse(active & mean_degree > 0,
    row_totals / mean_degree, 0
  )
  prevalence <- prevalence / sum(prevalence)
  repeat {
    below <- prevalence < floors - 1e-15
    if (!any(below) || all(below)) {
      break
    }
    prevalence[below] <- floors[below]
    free <- !below
    prevalence[free] <- (1 - sum(floors[below])) *
      prevalence[free] / sum(prevalence[free])
  }

  target_row_flow <- prevalence * mean_degree
  target_row_flow <- target_row_flow / sum(target_row_flow)
  scaling <- rep(1, length(row_totals))
  for (sinkhorn_pass in seq_len(200L)) {
    scaled_rows <- rowSums(flow * outer(scaling, scaling))
    adjustment <- ifelse(active & scaled_rows > 0,
      sqrt(target_row_flow / scaled_rows), 1
    )
    scaling <- scaling * adjustment
    if (max(abs(adjustment - 1)) < 1e-12) {
      break
    }
  }
  flow * outer(scaling, scaling)
}

# Reference R implementation of the Eq. (4) negative log-likelihood at a
# flow matrix -- the original of the C++ port in src/flow_loglik.cpp, kept
# for reference and comparison (same signature as flow_negative_loglik_cpp;
# agreement is checked in test_dual.R). hcg_transition_ml calls the compiled
# version, which is ~13x faster and is what the L-BFGS-B loop hits ~1000
# times per fit.
flow_negative_loglik_r <- function(flow,
                                   depletion_by_group,
                                   recruiter_group,
                                   recruit_group,
                                   mean_degree,
                                   population_size,
                                   penalty_level,
                                   depletion_scale) {
  row_flow <- rowSums(flow)
  positive <- row_flow > 0
  inverse_sum <- sum(row_flow[positive] / mean_degree[positive])
  edge_ends <- ifelse(positive,
    population_size * row_flow / inverse_sum, 0
  )
  theta <- sweep(flow, 1, pmax(row_flow, .Machine$double.xmin), "/")

  available <- sweep(-depletion_by_group, 2, edge_ends, "+")
  own_available <- available[cbind(seq_along(recruit_group),
                                   recruit_group)]
  if (any(own_available <= 0)) {
    return(list(
      value = penalty_level *
        (1 + sum(pmax(-own_available, 0)) / depletion_scale),
      feasible = FALSE
    ))
  }
  availability <- sweep(pmax(available, 0), 2,
    ifelse(positive, edge_ends, 1), "/"
  ) * rep(positive, each = nrow(available))
  recruit_cell <- cbind(recruiter_group, recruit_group)
  own_availability <- availability[cbind(seq_along(recruit_group),
                                         recruit_group)]
  denominator <- rowSums(theta[recruiter_group, , drop = FALSE] *
                           availability)
  value <- -(sum(log(theta[recruit_cell])) + sum(log(own_availability)) -
               sum(log(denominator)))
  list(
    value = if (is.finite(value)) value else penalty_level,
    feasible = TRUE
  )
}

hcg_transition_ml <- function(flow_start,
                              recruiter_group,
                              recruit_group,
                              depletion_by_group,
                              mean_degree,
                              population_size,
                              seed_tally = NULL) {
  n_groups <- ncol(depletion_by_group)
  # Design-weighted seeds (SEED_WEIGHTS.md (S2), section 3): the seed
  # factor is a function of the flow's row sums, so it enters block A as
  # an additive term on the same objective. Computed R-side around the
  # C++ Eq. (4) kernel: it is O(m^2) per evaluation against the kernel's
  # O(n m), so porting it buys nothing. seed_tally = NULL (or all-zero)
  # leaves every code path bit-identical to the unseeded fit.
  seeded <- !is.null(seed_tally) && sum(seed_tally) > 0
  if (seeded) {
    seed_tally <- as.numeric(seed_tally)
    stopifnot(length(seed_tally) == n_groups, all(seed_tally >= 0))
    if (any(seed_tally > 0 & rowSums(flow_start) <= 0)) {
      stop("hcg_transition_ml: seed weight in a group with no flow ",
           "support; use the seeded reversible fit as the warm start",
           call. = FALSE)
    }
    tally_total <- sum(seed_tally)
    seed_positive <- seed_tally > 0
  }
  free_cells <- which(upper.tri(flow_start, diag = TRUE) & flow_start > 0,
                      arr.ind = TRUE)
  n_cells <- nrow(free_cells)
  # The FIRST free cell is pinned at 1 for scale. On the seeded path the
  # support can contain opened seeded diagonals (SEED_WEIGHTS.md section
  # 4) whose optimum is the boundary at zero; pinning such a cell would
  # force every other cell toward the +30 box and distort the fit. Pin
  # the largest warm-start cell instead -- never a collapsing diagonal.
  # (Unseeded calls keep the original order bit-for-bit.)
  if (seeded && n_cells > 1L) {
    pin <- which.max(flow_start[free_cells])
    if (pin != 1L) {
      free_cells <- rbind(free_cells[pin, , drop = FALSE],
                          free_cells[-pin, , drop = FALSE])
    }
  }
  if (n_cells <= 1L) {
    # Flow is fixed up to scale; theta equals the reversible fit -- nothing
    # to refit. (Not a fallback: the finite-population correction is a no-op
    # for this support.)
    return(NULL)
  }

  # Build a symmetric flow matrix from the raw free-cell values.
  build_flow <- function(cell_values) {
    flow <- matrix(0, n_groups, n_groups)
    flow[free_cells] <- cell_values
    flow[free_cells[, c(2, 1), drop = FALSE]] <- cell_values
    flow
  }

  maxdep <- apply(depletion_by_group, 2, max)
  depletion_scale <- max(depletion_by_group, 1)
  penalty_level <- 1e6

  # Feasibility is decidable in closed form, before any optimization. Every
  # active group needs population prevalence at least
  #   lb_k = maxdep_k / (N * dbar_k)     (population edge-ends >= sampled)
  # and these floors must fit on the simplex, so a feasible flow exists iff
  # sum_k lb_k < 1. When it does not, the sampling fraction is too high (near
  # census) for the successive-sampling model -- error rather than return a
  # meaningless fit.
  active <- rowSums(flow_start) > 0
  lower_bounds <- ifelse(active & mean_degree > 0,
    maxdep / (population_size * mean_degree), 0
  )
  if (sum(lower_bounds) > 1) {
    stop(sprintf(
      paste0(
        "hcg_transition_ml: no feasible transition matrix at ",
        "population_size = %g. The observed depletion forces the group ",
        "prevalences to sum to at least %.3f (> 1): the sampling fraction ",
        "is too high (near census) for the successive-sampling model. ",
        "Increase population_size, or analyze the sample as a census."
      ),
      population_size, sum(lower_bounds)
    ), call. = FALSE)
  }

  # The optimizer must START inside the (nonempty) region: an infeasible
  # start strands L-BFGS-B in the penalty's spurious basin (see
  # feasible_flow). Project the supplied start if it violates any floor.
  flow_start <- feasible_flow(flow_start, mean_degree, population_size,
                              maxdep)

  # Core Eq. (4) negative log-likelihood at a flow matrix. Only the RECRUIT'S
  # OWN availability u^i_{c_i} must be strictly positive (the sampled member
  # had to be available); other groups' availability may legitimately touch 0
  # -- a fully-depleted group simply contributes nothing to the denominator.
  # (An earlier version penalized any u^i_k <= 0 wholesale, which spuriously
  # walled off every state with some group at its sampled-count floor --
  # routine at high sampling fraction.) Infeasible own-availability gets a
  # sloped penalty so the smooth L-BFGS-B path can climb back in.
  # Implementation in C++ (src/flow_loglik.cpp): this closure is the inner
  # objective of the L-BFGS-B loop below (line-search evaluations; gradient
  # steps use the analytic flow_loglik_gradient_cpp). The compiled version
  # is ~13x faster than the sweep()-based R original, kept above as
  # flow_negative_loglik_r for reference and comparison.
  flow_negative_loglik <- function(flow) {
    flow_negative_loglik_cpp(
      flow, depletion_by_group, recruiter_group, recruit_group,
      mean_degree, population_size, penalty_level, depletion_scale
    )
  }

  # Penalized L-BFGS-B over log-flow (cell 1 pinned to 1 for scale), started
  # from the (feasibility-repaired) supplied flow. The analytic gradient
  # (SS_OPTIMIZATION.md section III.7, (R11)-(R13); src/flow_loglik.cpp)
  # replaces finite differences, cutting the objective-evaluation count
  # ~6x; component 1 is dropped because cell 1 is pinned (by the Euler
  # identity it is minus the sum of the others).
  # Seed factor in flow coordinates ((S2), negative-loglik convention):
  #   -l_seed = -(sum_k W_k log f_k - W. log(sum_j f_j / dbar_j)),
  # and its analytic gradient (S5) in LOG cell coordinates,
  #   d(-l_seed)/d(log F_p) = -F_p * (g_a + [a != b] g_b),
  #   g_k = W_k / f_k - nu / dbar_k,  nu = W. / sum_j(f_j / dbar_j).
  # Both are smooth and scale-free (degree-0 homogeneous), so the pinned
  # first cell and the penalty machinery are untouched.
  seed_negative_loglik <- function(flow) {
    row_flow <- rowSums(flow)
    scale_total <- sum(row_flow / mean_degree)
    -(sum(seed_tally[seed_positive] * log(row_flow[seed_positive])) -
        tally_total * log(scale_total))
  }
  seed_gradient_log <- function(flow) {
    row_flow <- rowSums(flow)
    nu <- tally_total / sum(row_flow / mean_degree)
    per_group <- ifelse(row_flow > 0,
                        seed_tally / row_flow - nu / mean_degree, 0)
    a <- free_cells[, 1]
    b <- free_cells[, 2]
    -flow[free_cells] * ifelse(a == b, per_group[a],
                               per_group[a] + per_group[b])
  }

  log_objective <- function(parameters) {
    flow <- build_flow(exp(c(0, parameters)))
    value <- flow_negative_loglik(flow)$value
    if (seeded) {
      value <- value + seed_negative_loglik(flow)
    }
    value
  }
  log_gradient <- function(parameters) {
    flow <- build_flow(exp(c(0, parameters)))
    gradient <- flow_loglik_gradient_cpp(
      flow, free_cells, depletion_by_group,
      recruiter_group, recruit_group, mean_degree, population_size,
      penalty_level, depletion_scale
    )
    if (seeded) {
      gradient <- gradient + seed_gradient_log(flow)
    }
    gradient[-1]
  }
  start_cells <- flow_start[free_cells] / flow_start[free_cells][1]
  start <- log(start_cells)[-1]
  if (seeded) {
    # A collapsed warm-start diagonal (~1e-12) can start just outside the
    # box relative to the pinned cell; clamp (the boundary IS collapse).
    start <- pmax(pmin(start, 30), -30)
  }
  fit <- stats::optim(start, log_objective, gr = log_gradient,
                      method = "L-BFGS-B",
                      lower = rep(-30, length(start)),
                      upper = rep(30, length(start)),
                      control = list(maxit = 500, factr = 1e4))
  fit_flow <- build_flow(exp(c(0, fit$par)))

  # The region is nonempty, so this should always hold. If it does not, the
  # optimizer stranded (support pathology or ill-conditioning) -- surface it
  # rather than returning an infeasible fit.
  if (!isTRUE(flow_negative_loglik(fit_flow)$feasible)) {
    stop(paste0(
      "hcg_transition_ml: L-BFGS-B failed to reach the (nonempty) feasible ",
      "region. This is unexpected; please report the data that triggered it."
    ), call. = FALSE)
  }
  finalize_transition_fit(fit_flow, -fit$value, "lbfgsb")
}

#' Small-sample-fraction HCG estimator
#'
#' The n/N -> 0 estimator, in which both factors take their
#' sampling-fraction-free forms and no depletion correction (hence no block
#' iteration) is needed:
#'   * transitions -- the reversible (balance-constrained) fixed point (R2)
#'     for theta;
#'   * degrees -- the harmonic mean (Volz-Heckathorn) of the sampled degrees
#'     per group.
#' Prevalence is then `y_hat[k]` proportional to `row_flow[k] / mean_degree[k]`.
#' This is the n/N -> 0 limit of `hcg_exact`, and the estimator that
#' function delegates to when `small_fraction` is TRUE.
#'
#' @param id,recruiter_id Identifiers; recruiter_id of a seed is any
#'   value not appearing in subject_id.
#' @param degree Reported network sizes (positive).
#' @param outcome Group membership (coerced to factor; empty levels are kept
#'   and estimated at exactly zero prevalence).
#' @param population_size Optional known N; used only to report `group_size`
#'   (the prevalence estimate itself is scale-free).
#' @param seed_weights Optional design weights for RANDOMLY SELECTED seeds:
#'   a vector with one entry per subject, a positive
#'   weight at every seed position and NA at every non-seed position.
#'   Supplying weights asserts the seeds are a probability sample from the
#'   target population -- a strictly stronger design assumption, NOT a free
#'   improvement; convenience-chosen seeds must use the default NULL, which
#'   preserves seed conditioning. Weights should be normalized so
#'   their sum is the seed sample's effective size (section 5.3); sums
#'   <= 1 or > n_seeds are warned about and Kish-rescaled.
#' @param seed_design Declared seed design, `"srs"` or `"ppd"`. This
#'   estimator only stores it (as `seed_design_declared`) for
#'   [rds_weights()] and the bootstrap; the finite-population path is where
#'   it does real work. Meaningful only with `seed_weights`.
#' @param data Optional data frame that the variable arguments are resolved
#'   against. Absent, or lacking the named column, they resolve in the caller,
#'   which is the raw-vector call style.
#' @param weights If `TRUE`, compute per-subject sample weights and attach
#'   them to the fit. `FALSE` by default: weights are extra work, not a
#'   by-product of fitting.
#' @return List with `theta`, `y_hat` (prevalence), `mean_degree`,
#'   `transition_counts`, and -- if `population_size` is given -- `group_size`.
#'   With seed weights: also `seed_tally` (the weighted per-group seed
#'   count W), `seed_n_eff`, and `seed_chi_sq` -- the chi-square divergence
#'   of the fitted prevalence from the weighted seed share (the (S9)
#'   non-concavity magnitude, and a design-quality signal: large values
#'   flag seed weight concentrated away from prevalence, the regime the
#'   estimator is least reliable in; Inf when a group has fitted prevalence
#'   but no seed weight).
#' @examples
#' data(rdsmadrona)
#' # No population size: the n/N -> 0 limit.
#' hcg_small_fraction(disease, data = rdsmadrona)
#'
#' # Supplying N does NOT change the estimate -- it only sets the reporting
#' # scale, adding group_size and putting weights on the population scale.
#' fit <- hcg_small_fraction(disease, data = rdsmadrona, population_size = 1e6)
#' fit$group_size
#' @export
hcg_small_fraction <- function(outcome,
                               id,
                               recruiter_id,
                               degree,
                               data = NULL,
                               population_size = NULL,
                               seed_design = if (is.null(seed_weights)) "convenience" else "srs",
                               seed_weights = NULL,
                               weights = FALSE) {
  # NOTE: seed_design is NOT touched here. Its default is a promise that
  # reads seed_weights, so forcing it before the data-mask resolution below
  # would evaluate the CALLER's unevaluated expression -- which for the
  # masked call style (data = d, seed_weights = sw, sw a column of d) fails
  # with "object 'sw' not found". It is forced after that resolution.
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree), seed_weights = missing(seed_weights))
  outcome <- .getvar(enquo(outcome), data, "outcome")
  subject_id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data,
                        "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          enquo(recruiter_id), data, "recruiter_id")
  degree <- .getvar(if (.m[["degree"]]) NULL else enquo(degree), data,
                    "degree")
  seed_weights <- if (.m[["seed_weights"]]) NULL else
    .mask_eval(enquo(seed_weights), data)
  # Forced HERE, not in the signature: see the note at the top of the body.
  seed_design <- .check_seed_design(seed_design, seed_weights)

  stopifnot(
    length(subject_id) == length(recruiter_id),
    length(subject_id) == length(degree),
    length(subject_id) == length(outcome),
    all(is.finite(degree)),
    all(degree > 0)
  )
  outcome <- as.factor(outcome)
  groups <- levels(outcome)
  is_seed <- !(recruiter_id %in% subject_id)
  if (all(is_seed)) {
    stop("no non-seed subjects: nothing to estimate")
  }
  # Convenience form: a declared design with no weights supplied generates
  # them. Done BEFORE normalize_seed_weights() rather than inside it, so
  # generated weights face exactly the same validation as supplied ones.
  seed_weights <- .seed_weights_from_design(seed_weights, degree, is_seed,
                                            seed_design, population_size)
  seed_norm <- normalize_seed_weights(seed_weights, is_seed, outcome)

  # Degrees: the Volz-Heckathorn mean degree per group, from `.vh_fit()`.
  # Computed before the transition fit because the seeded fixed point (S3)
  # needs the group mean degrees (its nu term); order is irrelevant on the
  # unseeded path.
  #
  # WITHOUT seed weights this is exactly the harmonic mean of the group's
  # non-seed degrees, as it always was and bit-identically so -- weights
  # proportional to 1/d make that the closed-form solution.
  #
  # WITH them it is not. A seed channel breaks the 1/d proportionality, so
  # the mean degree becomes a fixed point (the Hajek mean of the degrees
  # under the weights it determines) with no closed form, and `.vh_fit()`
  # solves it. Freezing the harmonic mean here instead was a real defect:
  # `hcg_exact` adopts its per-group solver's mean degree every outer
  # iteration, so the two estimators disagreed by ~5% in the weights and did
  # NOT converge as N grew. Ladder rung 4 in test-seed-conditioning.R is
  # what pins them together now.
  harmonic_mean <- function(x) length(x) / sum(1 / x)
  overall_mean_degree <- harmonic_mean(degree[!is_seed])
  mean_degree <- vapply(
    groups,
    function(g) {
      group_degrees <- degree[!is_seed & outcome == g]
      if (length(group_degrees)) {
        harmonic_mean(group_degrees)
      } else {
        overall_mean_degree
      }
    },
    numeric(1)
  )

  # Seeded only: the group mean degree given a prevalence vector. EVERY
  # design quantity here is GLOBALLY pinned (decision E2), exactly as block
  # B pins its per-group solves in hcg_exact -- a group slice must not
  # re-derive a property of the seed design from its own members, because
  # the design never looked at the outcome:
  #   * recruits' imputed channel: the global rate on the N_g scale,
  #     n_s * y_g flat under srs, shaped by degree over the OVERALL mean
  #     degree sum(y * dbar) under ppd (the N_g-scaled mirror of block B's
  #     seed_rate). An earlier version re-derived the rate from the group's
  #     own seed count (two estimators 3.8% apart in the weights); the ppd
  #     shape divisor was likewise the group's own dbar until 2026-08-03.
  #   * seeds' own channel: the global Hajek numerator, y_g * n_eff / w_s
  #     (the N_g-scaled mirror of block B's seed_scale). Normalizing within
  #     the slice (sum(w_g)/w_s) made a design probability depend on the
  #     group split, reduced a lone seed's channel to exactly 1 whatever
  #     its weight, and held the two estimators 1.5e-3 apart in y_hat at
  #     EVERY N under skewed prevalence -- invisible to the balanced rung-4
  #     data, where seed shares track prevalences (measured 2026-08-03; the
  #     global pin agrees with hcg_exact at N = 1e8 to 7e-8, the
  #     conditioned control's own convergence floor).
  #   * a group holding seeds and no recruits: the n_B -> 0 limit of block
  #     B's degenerate exit, the design-weighted mean of its own seed
  #     degrees -- not the overall recruit mean, which answers a different
  #     question. (An empty group -- an unused factor level -- keeps the
  #     overall fallback, mirroring the unseeded vapply above.)
  n_seeds_total <- sum(is_seed)
  sw_full_sf <- if (is.null(seed_norm)) NULL else {
    v <- rep(NA_real_, length(degree)); v[is_seed] <- seed_norm$weights; v
  }
  seeded_mean_degree <- function(y) {
    dbar_overall <- sum(y * mean_degree)
    vapply(seq_along(groups), function(gi) {
      in_g <- outcome == groups[gi]
      dg <- degree[in_g]
      sg <- is_seed[in_g]
      if (!length(dg)) return(overall_mean_degree)
      w_raw <- sw_full_sf[in_g][sg]
      if (!any(!sg)) return(sum(w_raw * dg[sg]) / sum(w_raw))
      # Both channels are pinned globally, so they are loop-invariant: the
      # fixed point iterates only the recruit channel's own dbar.
      a <- numeric(length(dg))
      a[sg] <- if (length(w_raw)) y[gi] * seed_norm$n_eff / w_raw else numeric(0)
      a[!sg] <- if (identical(seed_design, "ppd")) {
        n_seeds_total * y[gi] * dg[!sg] / dbar_overall
      } else {
        n_seeds_total * y[gi]
      }
      n_b <- sum(!sg)
      dbar <- mean_degree[gi]
      for (it in seq_len(200L)) {
        w <- 1 / (a + n_b * dg / dbar)
        upd <- sum(dg * w) / sum(w)
        if (abs(upd - dbar) < 1e-12 * max(1, dbar)) { dbar <- upd; break }
        dbar <- upd
      }
      dbar
    }, numeric(1))
  }

  # Transitions: reversible (balance-constrained) fixed point -- (R2), or
  # its seed-weighted generalization (S3) when design weights are supplied.
  recruiter_outcome <- outcome[match(recruiter_id, subject_id)]
  transition_counts <- table(recruiter_outcome, outcome)
  warn_structural_degeneracies(
    transition_counts, table(outcome),
    seed_tally = if (!is.null(seed_norm)) seed_norm$tally else NULL
  )
  # One pass is: fit the flow at the current mean degrees, then read the
  # prevalence off it.
  #
  # Prevalence: y_hat[k] proportional to row_flow[k] / mean_degree[k]; a group
  # with no transitions (row_flow 0) gets exactly zero. (With seed weights a
  # seeds-only group has row_flow > 0 through its Hole B diagonal cell, and
  # its prevalence comes out proportional to its seed tally.)
  one_pass <- function(md) {
    tf <- if (is.null(seed_norm)) {
      hcg_transition(transition_counts)
    } else {
      reversible_theta_seeded(transition_counts, seed_norm$tally, md)
    }
    yu <- ifelse(md > 0, tf$row_flow / md, 0)
    list(fit = tf, y = yu / sum(yu))
  }
  pass <- one_pass(mean_degree)
  theta_fit <- pass$fit
  y_hat <- pass$y
  md_iterations <- 1L

  # UNSEEDED: dbar does not depend on y_hat -- weights proportional to 1/d
  # make the harmonic mean the exact closed form -- so the single pass above
  # IS the answer and this loop never runs. Bit-identical to the
  # pre-2026-08-03 code, and it costs exactly one flow fit as it always did.
  #
  # SEEDED: a seed channel breaks that proportionality, so dbar becomes a
  # fixed point AND its imputed component needs y_hat, which is derived from
  # dbar. Alternate them, exactly as hcg_exact does, and judge convergence on
  # the absolute change in y_hat -- the reported quantity -- rather than on
  # the dbar it derives from.
  if (!is.null(seed_norm)) {
    for (it in seq_len(100L)) {
      md_new <- seeded_mean_degree(y_hat)
      pass <- one_pass(md_new)
      change <- max(abs(pass$y - y_hat))
      mean_degree <- md_new
      theta_fit <- pass$fit
      y_hat <- pass$y
      md_iterations <- md_iterations + 1L
      if (change < 1e-10) break
    }
  }
  row_flow <- theta_fit$row_flow
  names(y_hat) <- groups
  names(mean_degree) <- groups

  result <- list(
    theta = theta_fit$theta,
    y_hat = y_hat,
    mean_degree = mean_degree,
    data = data.frame(id = subject_id,
                      recruiter_id = recruiter_id,
                      degree = degree, outcome = outcome,
                      stringsAsFactors = FALSE),
    estimation_mode = "small_fraction",
    transition_method = if (is.null(seed_norm)) {
      "reversible"
    } else {
      "reversible_seeded"
    },
    transition_counts = transition_counts,
    is_seed = is_seed,
    # From the transition fit, on BOTH branches. The small-fraction estimator
    # has no outer iteration of its own -- y_hat is a closed-form function of
    # the row flows -- but the theta it reads is fitted iteratively, and that
    # is the only thing here that can fail to converge. Reporting a constant
    # TRUE claimed a guarantee the fit had not made: hcg_transition() takes
    # ~100 iterations on ordinary data and can hit its cap.
    iterations = theta_fit$iterations,
    converged = theta_fit$converged
  )
  if (!is.null(seed_norm)) {
    seed_share <- seed_norm$tally / sum(seed_norm$tally)
    positive_share <- seed_share > 0
    result$seed_tally <- seed_norm$tally
    result$seed_n_eff <- seed_norm$n_eff
    result$seed_loglik <- theta_fit$loglik
    result$seed_chi_sq <- if (any(y_hat > 1e-12 & !positive_share)) {
      Inf
    } else {
      sum(y_hat[positive_share]^2 / seed_share[positive_share]) - 1
    }
    # Normalized per-subject seed weights (NA off seeds), stored so
    # downstream consumers -- rds_weights, the bootstrap -- can
    # derive everything seed-related from the fit alone. Only the
    # relative structure matters downstream.
    seed_weights_full <- rep(NA_real_, length(subject_id))
    seed_weights_full[is_seed] <- seed_norm$weights
    result$seed_weights <- seed_weights_full
  }
  result$seed_design_declared <- seed_design
  if (!is.null(population_size)) {
    group_size <- population_size * y_hat
    names(group_size) <- groups
    result$group_size <- group_size
  }
  .finalize_fit(result, weights)
}

#' Dual-likelihood HCG estimator (finite-population)
#'
#' Estimates HCG prevalence by alternating the per-group successive-sampling
#' degree MLE (block B) with the transition MLE (block A) until the group
#' mean degrees stabilize; block B runs first so block A always sees a
#' depletion-aware mean degree. When the sampling fraction is small this
#' reduces to
#' `hcg_small_fraction`, which the function delegates to. Inputs must
#' be in recruitment order (order by recruitment time, then wave, before
#' calling). Seeds are detected as subjects whose recruiter id is not among
#' the subject ids; they deplete the pools but contribute no likelihood
#' factor, and their degrees are excluded from the mean-degree estimates.
#'
#' @param id,recruiter_id Identifiers; recruiter_id of a seed is any
#'   value not appearing in subject_id.
#' @param degree Reported network sizes (positive).
#' @param outcome Group membership (coerced to factor; empty levels are kept
#'   and estimated at exactly zero prevalence).
#' @param population_size Known population size N (must exceed the sample size).
#' @param tol Convergence tolerance on the maximum absolute change in the
#'   prevalence estimate `y_hat` between successive outer iterations.
#' @param max_iterations Cap on block alternations.
#' @param time Recruitment time, used only to verify that the rows are in
#'   recruitment order (the estimator never otherwise reads it). Required: the
#'   requirement is otherwise invisible in the signature, and violating it
#'   returns a wrong-but-finite answer. If the rows are already ordered, pass
#'   `time = seq_along(id)` to say so explicitly.
#' @param data Optional data frame that the variable arguments are resolved
#'   against. Absent, or lacking the named column, they resolve in the caller,
#'   which is the raw-vector call style.
#' @param weights If `TRUE`, compute per-subject sample weights and attach
#'   them to the fit. `FALSE` by default: weights are extra work, not a
#'   by-product of fitting.
#' @param verbose If `TRUE`, report block-alternation progress.
#' @param nodes Quadrature nodes passed to the block-B degree fit;
#'   nodes is adaptively increased over the iterations to improve convergence.
#' @param seed_weights Optional design weights for randomly selected seeds
#'   (see `hcg_small_fraction` for the contract and warnings).
#'   On the finite-population path the seed factor is added to block A's
#'   Eq. (4) objective, the seeded reversible
#'   fixed point supplies block A's warm start, and block B's degree solver
#'   runs the joint dual-frame estimating equation with the group's seed
#'   weights; the return value gains
#'   `seed_tally`, `seed_n_eff`, and `seed_chi_sq`.
#' @param seed_design Declared seed design, `"srs"` or `"ppd"`; shapes the
#'   recruits' imputed seed channel in block B's degree solver (see
#'   [ss_fixed_point()]) and is stored on the fit as
#'   `seed_design_declared` so [rds_weights()] and the bootstrap read the
#'   same declaration. Meaningful only with `seed_weights`.
#' @return List with `theta`, `y_hat` (prevalence), `mean_degree`,
#'   `group_size`, the fitted `flow` matrix, per-group `degree_fits`, and
#'   diagnostics.
#' @examples
#' data(rdsmadrona)
#' # The finite-population branch, requested directly rather than via hcg().
#' # rows of rdsmadrona are already in recruitment order; say so explicitly
#' fit <- hcg_exact(disease, data = rdsmadrona,
#'                  time = seq_len(nrow(rdsmadrona)), population_size = 1000)
#' coef(fit)
#' fit$mean_degree
#' @export
hcg_exact <- function(outcome,
                      id,
                      recruiter_id,
                      degree,
                      time,
                      data = NULL,
                      population_size,
                      tol = 1e-4,
                      max_iterations = 100L,
                      verbose = FALSE,
                      nodes = 128,
                      seed_design = if (is.null(seed_weights)) "convenience" else "srs",
                      seed_weights = NULL,
                      weights = FALSE) {
  # seed_design is NOT touched until seed_weights is resolved below: its
  # default is a promise reading seed_weights, and forcing it early would
  # evaluate the caller's unevaluated (possibly data-masked) expression.
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree), seed_weights = missing(seed_weights),
          time = missing(time))
  outcome <- .getvar(enquo(outcome), data, "outcome")
  subject_id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data,
                        "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          enquo(recruiter_id), data, "recruiter_id")
  degree <- .getvar(if (.m[["degree"]]) NULL else enquo(degree), data,
                    "degree")
  seed_weights <- if (.m[["seed_weights"]]) NULL else
    .mask_eval(enquo(seed_weights), data)
  # Forced HERE, not in the signature: see the note at the top of the body.
  seed_design <- .check_seed_design(seed_design, seed_weights)

  # `time` is required here and used ONLY to verify that the rows are in
  # recruitment order -- the estimator never otherwise reads it. It is an
  # argument rather than an assumption because the requirement is invisible in
  # the signature otherwise, and violating it returns a wrong-but-finite
  # answer rather than an error.
  if (.m[["time"]]) {
    stop("hcg_exact() requires `time`: the finite-population estimator reads the sample as a sequence, so it needs to know what defines that order. Pass the recruitment time; if the rows are already in recruitment order, say so with time = seq_along(id). rds_estimate() handles the sorting for you. (The small-fraction estimator is order-free and needs no time.)",
         call. = FALSE)
  }
  time <- .getvar(enquo(time), data, "time")
  .check_time_class(time)
  .assert_recruitment_order(time, subject_id, recruiter_id, "hcg_exact()")

  stopifnot(
    length(subject_id) == length(recruiter_id),
    length(subject_id) == length(degree),
    length(subject_id) == length(outcome),
    all(is.finite(degree)),
    all(degree > 0)
  )
  outcome <- as.factor(outcome)
  groups <- levels(outcome)
  n_groups <- length(groups)
  is_seed <- !(recruiter_id %in% subject_id)
  if (all(is_seed)) {
    stop("no non-seed subjects: nothing to estimate")
  }
  # Design-weighted seeds on the finite-population path (SEED_WEIGHTS.md
  # section 3): normalize once; the tally W enters block A's objective in
  # hcg_transition_ml, and the seeded reversible fixed point supplies the
  # warm start (it opens a Hole B group's diagonal support, which the
  # Eq. (4) refit then keeps).
  # Convenience form: a declared design with no weights supplied generates
  # them. Done BEFORE normalize_seed_weights() rather than inside it, so
  # generated weights face exactly the same validation as supplied ones.
  seed_weights <- .seed_weights_from_design(seed_weights, degree, is_seed,
                                            seed_design, population_size)
  seed_norm <- normalize_seed_weights(seed_weights, is_seed, outcome)
  seed_tally <- if (is.null(seed_norm)) NULL else seed_norm$tally
  # Per-subject normalized seed weights (NA off seeds), in the form block B's
  # joint solver takes; only the relative structure matters there, so the
  # Kish rescale inside normalize_seed_weights() is harmless.
  sw_full <- rep(NA_real_, length(subject_id))
  if (!is.null(seed_norm)) sw_full[is_seed] <- seed_norm$weights
  n_seeds_total <- sum(is_seed)

  # Initial mean degrees: harmonic mean of non-seed degrees per group (the
  # paper's section 5.1 estimator, and the n/N -> 0 optimum of block B).
  # Computed before the transition warm start because the seeded fixed
  # point needs them.
  harmonic_mean <- function(x) length(x) / sum(1 / x)
  overall_mean_degree <- harmonic_mean(degree[!is_seed])
  mean_degree <- vapply(
    groups,
    function(g) {
      group_degrees <- degree[!is_seed & outcome == g]
      if (length(group_degrees)) {
        harmonic_mean(group_degrees)
      } else {
        overall_mean_degree
      }
    },
    numeric(1)
  )

  # Block A warm start: the reversible fixed point (seed-weighted when
  # weights are supplied), which the finite-population Eq. (4) refits each
  # pass at the current mean degrees.
  recruiter_outcome <- outcome[match(recruiter_id, subject_id)]
  transition_counts <- table(recruiter_outcome, outcome)
  degeneracies <-
    warn_structural_degeneracies(transition_counts, table(outcome),
                                 seed_tally = seed_tally)
  never_recruited_into <- degeneracies$never_in
  theta_fit <- if (is.null(seed_tally)) {
    hcg_transition(transition_counts)
  } else {
    reversible_theta_seeded(transition_counts, seed_tally, mean_degree)
  }
  row_flow <- theta_fit$row_flow

  # The block-A multistart is needed exactly when the degenerate f_g -> 0
  # ray exists, i.e. when some sampled group has zero incoming off-diagonal
  # counts; otherwise the reversible warm start is sound and the extra
  # optimization would be wasted (notably inside bootstrap refits).
  run_multistart <- length(never_recruited_into) > 0
  sampled_edge_mass <- vapply(
    groups,
    function(g) sum(degree[outcome == g]),
    numeric(1)
  )

  # Per-group edge-end depletion just before each non-seed recruit (seeds
  # deplete too), for the finite-population Eq. (4) factor.
  group_index <- as.integer(outcome)
  depletion_running <- matrix(0, length(subject_id) + 1L, n_groups)
  for (i in seq_along(subject_id)) {
    depletion_running[i + 1L, ] <- depletion_running[i, ]
    depletion_running[i + 1L, group_index[i]] <-
      depletion_running[i, group_index[i]] + degree[i]
  }
  nonseed_rows <- which(!is_seed)
  depletion_by_group <- depletion_running[nonseed_rows, , drop = FALSE]
  recruiter_group <- as.integer(recruiter_outcome[nonseed_rows])
  recruit_group <- group_index[nonseed_rows]

  sampled_size <- as.numeric(table(outcome))
  names(sampled_size) <- groups
  updatable <- row_flow > 0 &
    vapply(
      groups,
      function(g) any(outcome == g),
      logical(1)
    )

  degree_fits <- setNames(vector("list", n_groups), groups)
  y_unnormalized <- ifelse(mean_degree > 0, row_flow / mean_degree, 0)
  y_hat <- y_unnormalized / sum(y_unnormalized)

  # There is deliberately NO warm start from a previous fit here. It was
  # implemented, measured, and removed: the alternation cold-starts from
  # quantities computed on THIS data (block A at the reversible-theta fixed
  # point of these transition counts, block B at these degrees' VH shape),
  # and one cold pass lands orders of magnitude closer to this dataset's
  # optimum than any other dataset's fit does. In the slow-converging
  # regimes the iteration count is set by the contraction rate of the map,
  # which no starting point improves.

  # Initialization gate: each group's implied population must cover its
  # sample, y_hat_k * N >= n_k. The floors sum to n / N, so they fit on the
  # simplex only when N > n; N <= n is a census (or an impossible
  # sub-sample population) and cannot be estimated.
  prevalence_floor <- sampled_size / population_size
  if (sum(prevalence_floor) >= 1) {
    stop(sprintf(
      paste0(
        "population_size = %g is not larger than the sample size %d: the ",
        "group sample-share floors n_k/N cannot fit on the simplex. This is ",
        "a census (or smaller); there is nothing to estimate."
      ),
      population_size, sum(sampled_size)
    ), call. = FALSE)
  }
  
  # Project prevalences onto the floor (water-filling: violated groups are
  # pinned to n_k/N and the remaining mass is rescaled among the rest,
  # iterated until none violate). Leaves y unchanged where the floor is
  # already met. Applied at initialization AND after every block-A update:
  # block A's lb constraints bound group edge-ends, not persons, so its
  # derived prevalences can dip below a group's sample fraction; without
  # re-projecting, the per-group max(group_size, sampled_size) clamp in
  # block B inflates the effective group sizes past N, and block A's
  # feasibility floors can then sum past 1 -- a spurious near-census
  # refusal (the floors are only guaranteed to fit on the simplex when the
  # group sizes themselves do).
  project_to_floor <- function(y) {
    repeat {
      below <- y < prevalence_floor - 1e-15
      if (!any(below) || all(below)) {
        return(y)
      }
      y[below] <- prevalence_floor[below]
      free <- !below
      y[free] <- (1 - sum(prevalence_floor[below])) * y[free] / sum(y[free])
    }
  }
  y_hat <- project_to_floor(y_hat)

  flow <- theta_fit$flow
  group_size <- population_size * y_hat
  converged <- FALSE
  iterations <- 0L
  estimation_mode <- "finite_population"
  transition_method <- NA_character_

  for (iteration in seq_len(max_iterations)) {
    iterations <- iteration
    
    # Block B: per-group degree MLE at the block-A group sizes.
    new_mean_degree <- mean_degree
    for (g in seq_len(n_groups)) {
      if (!updatable[g]) {
        next
      }
      # Seeds are CONDITIONED ON, not excluded (SEED_CONDITIONING_PLAN2.md).
      # A seed is not a successive-sampling draw: under a probability seed
      # design it is not degree biased, so feeding its degree to the
      # estimating equation as a draw dragged the fitted distribution toward
      # it (measured 8% low on heavy tails under SRS seeds at n/N = 0.02).
      # But its degree is still a KNOWN population member's degree. The
      # solver's `seeds` argument does both at once: the estimating equation
      # runs on recruit tallies at n_B draws from the pool of
      # target_size - m_g, and the seeds' observed occupancy is added back
      # exactly, so K = K' + S and the support covers every observed degree.
      #
      # The conditioning boundary, so nobody "fixes" an apparent
      # inconsistency: a seed's OUTCOME feeds the transition counts and its
      # DEGREE feeds the edge-end depletion above -- facts about the realized
      # process, both stay. What a seed never does is enter the degree
      # estimating equation as a draw, because it was not one.
      in_group <- outcome == groups[g]
      target_size <- max(group_size[g], sum(in_group))
      # Warm-start
      # each pass from the previous outer iteration's fitted counts (the
      # classes are identical across passes; only the target size moves,
      # and ss_fixed_point rescales the start to the new size) -- the
      # fixed point moves little between passes, so later passes converge
      # in a few iterations instead of restarting from VH.
      previous_fit <- degree_fits[[g]]
      # Double the quadrature for the second half of the budget. A coarse
      # kernel can hold the alternation in a period-2 cycle whose amplitude
      # exceeds `tol`, so it never converges and burns the whole budget: at 64
      # nodes a replicate oscillated between two y_hat phases 0.0016 apart,
      # unchanged from iteration 49 to 1001. Refining once the fit is clearly
      # not settling breaks the cycle and costs nothing on the ~92% of fits
      # that converge in single-digit iterations.
      iter_frac <- iterations / max_iterations
      fit_nodes <- nodes * ((iter_frac > .333) + 1) * ((iter_frac > .666) + 1)* ((iter_frac > .9) + 1)
      # The recruits' imputed seed channel is a GLOBAL rate (E2): the seed
      # design draws from the whole population, so a group slice must not
      # re-derive it from its own m_g. Flat n_s/N under srs/undeclared;
      # per-degree n_s/(N dbar) under ppd, at the current outer iterate's
      # overall mean degree.
      seed_rate_g <- if (is.null(seed_norm)) NULL else {
        if (identical(seed_design, "ppd")) {
          n_seeds_total / (population_size * sum(y_hat * mean_degree))
        } else {
          n_seeds_total / population_size
        }
      }
      # The SEEDS' own channel is global for the same reason (E2 applied to
      # the observed side): pi_T is a property of the seed design, which is
      # blind to the outcome, so a group must not Hajek-normalize its own
      # slice -- that would make a design probability depend on the fitted
      # y_hat, and would annihilate the design weight of any seed alone in
      # its group (sum(w_g)/w_s == 1 identically). Pinning the numerator over
      # all seeds is what makes hcg_exact agree with hcg_small_fraction,
      # which already normalizes globally (ladder rung 4).
      seed_scale_global <- if (is.null(seed_norm)) NULL else
        sum(seed_norm$weights) / population_size
      fit <- ss_fixed_point(
        degrees = degree[in_group],
        population_size = target_size,
        seeds = is_seed[in_group],
        seed_weights = if (!is.null(seed_norm)) sw_full[in_group] else NULL,
        seed_design = seed_design,
        seed_rate = seed_rate_g,
        seed_scale = seed_scale_global,
        start = if (!is.null(previous_fit)) {
          previous_fit$population_count
        } else {
          NULL
        },
        nodes = fit_nodes
      )
      degree_fits[[g]] <- fit
      if (is.finite(fit$mean_degree)) {
        new_mean_degree[g] <- fit$mean_degree
        # Feasibility (B-before-A lemma, HCG_REVERSIBLE_THETA.md section
        # 6.7): block A needs the group's fitted edge-ends N_g * dbar_g to
        # cover its sampled depletion. Under K = K' + S this holds BY
        # CONSTRUCTION -- sum(d*S) is exactly the seeds' edge-ends and the
        # clip K'_d >= n_d gives the recruits' -- so the old explicit floor
        # is now an assertion: a violation means a solver bug, not a
        # near-census fit.
        floor_g <- sampled_edge_mass[g] / target_size
        if (new_mean_degree[g] < floor_g - 1e-8) {
          warning(sprintf(
            paste0("group %s: fitted mean degree %.4f fell below the ",
                   "sampled edge-end floor %.4f; this should be impossible ",
                   "under seed conditioning and indicates a solver problem"),
            groups[g], new_mean_degree[g], floor_g), call. = FALSE)
          new_mean_degree[g] <- floor_g
        }
      }
    }
    
    change <- max(abs(new_mean_degree - mean_degree) /
                    pmax(mean_degree, .Machine$double.eps))
    mean_degree <- new_mean_degree

    # Prevalence and group sizes at the current mean degrees. Convergence is
    # judged on the ABSOLUTE change in y_hat between successive iterations:
    # y_hat is the reported quantity (the d-bar change it derives from is
    # amplified 30-50x through the transition refit on weakly identified
    # data, making d-bar the wrong variable to watch), and an absolute
    # metric avoids noise-chasing in the relative changes of very rare
    # groups.
    y_unnormalized <- ifelse(mean_degree > 0, row_flow / mean_degree, 0)
    y_proposed <- project_to_floor(y_unnormalized / sum(y_unnormalized))
    change_y_hat <- max(abs(y_hat - y_proposed))
    y_hat <- y_proposed
    group_size <- population_size * y_hat
    
    

    # Block A: transition MLE (Eq. (4)) at the current mean degrees, refit
    # each pass because Eq. (4) depends on the mean degrees through the group
    # edge-end totals; warm-started at the previous pass's fitted flow
    # (projected into the feasible region if the new mean degrees moved the
    # floors past it). It errors if no feasible flow exists (near census),
    # and returns NULL only for degenerate support, where the reversible
    # theta is already the answer.
    transition_fit <- hcg_transition_ml(
      flow_start = flow,
      recruiter_group = recruiter_group,
      recruit_group = recruit_group,
      depletion_by_group = depletion_by_group,
      mean_degree = mean_degree,
      population_size = population_size,
      seed_tally = seed_tally
    )
    if (run_multistart && !is.null(transition_fit)) {
      # Multistart guard, EVERY iteration: when some group has no incoming
      # off-diagonal counts, the reversible warm start sits on the exact
      # f_g -> 0 ray of the quasi-symmetry fixed point and L-BFGS-B can
      # strand at an extreme-homophily local mode hundreds of nats below
      # the optimum (studies/bootstrap: the g1-seeded short-chain cells).
      # Probe the other basin with a proportional-mixing start -- the
      # outer product of sampled edge-mass, masked to the reversible
      # support -- and keep whichever fits better. Probing only on the
      # first pass is not enough: as the mean degrees co-adapt, the
      # warm-started iterate can migrate back into the bad basin. The
      # small margin keeps near-ties on the warm start for stability.
      mixing_flow <- outer(sampled_edge_mass, sampled_edge_mass)
      mixing_flow[theta_fit$flow <= 0] <- 0
      alternative_fit <- hcg_transition_ml(
        flow_start = mixing_flow,
        recruiter_group = recruiter_group,
        recruit_group = recruit_group,
        depletion_by_group = depletion_by_group,
        mean_degree = mean_degree,
        population_size = population_size,
        seed_tally = seed_tally
      )
      if (!is.null(alternative_fit) &&
          alternative_fit$log_likelihood >
            transition_fit$log_likelihood + 1e-6) { # Why 1e-6?:  L-BFGS-B runs that resolve objective values only to about factr * eps * |delta| ~= 1e-9. this makes sure we only switch on non noise differences.
        transition_fit <- alternative_fit
      }
    }
    if (!is.null(transition_fit)) {
      theta_fit$theta <- transition_fit$theta
      flow <- transition_fit$flow
      row_flow <- transition_fit$row_flow
      transition_method <- transition_fit$method
    }


    if (verbose) {
      cat(sprintf(
        "  iteration %d: max relative mean-degree change %.3e\n",
        iteration, change
      ))
      cat(sprintf(
        "  iteration %d: max absolute y_hat change %.3e\n",
        iteration, change_y_hat
      ))
      print(y_hat)
    }
    # Iteration 1 compares against the initialization, before block A has
    # ever updated the flow -- its change says nothing about the fixed
    # point, so convergence is never declared on it.
    if (iteration > 1L && change_y_hat < tol) {
      converged <- TRUE
      break
    }
  }

  # Final block-A pass at the converged mean degrees.
  y_unnormalized <- ifelse(mean_degree > 0, row_flow / mean_degree, 0)
  y_hat <- y_unnormalized / sum(y_unnormalized)
  group_size <- population_size * y_hat
  names(y_hat) <- groups
  names(mean_degree) <- groups
  names(group_size) <- groups

  result <- list(
    theta = theta_fit$theta,
    y_hat = y_hat,
    mean_degree = mean_degree,
    group_size = group_size,
    flow = flow,
    data = data.frame(id = subject_id,
                      recruiter_id = recruiter_id,
                      degree = degree, outcome = outcome,
                      stringsAsFactors = FALSE),
    estimation_mode = estimation_mode,
    transition_method = transition_method,
    transition_counts = transition_counts,
    degree_fits = degree_fits,
    is_seed = is_seed,
    iterations = iterations,
    converged = converged,
    final_dbar_change = change,
    final_y_hat_change = change_y_hat
  )
  if (!is.null(seed_norm)) {
    seed_share <- seed_norm$tally / sum(seed_norm$tally)
    positive_share <- seed_share > 0
    result$seed_tally <- seed_norm$tally
    result$seed_n_eff <- seed_norm$n_eff
    result$seed_chi_sq <- if (any(y_hat > 1e-12 & !positive_share)) {
      Inf
    } else {
      sum(y_hat[positive_share]^2 / seed_share[positive_share]) - 1
    }
    # Normalized per-subject seed weights (NA off seeds); see the
    # small-fraction estimator.
    result$seed_weights <- sw_full
  }
  # The declared design, for rds_weights and the bootstrap (E2 coherence:
  # the imputation and any parametric seed redraw must read the SAME field).
  result$seed_design_declared <- seed_design
  .finalize_fit(result, weights)
}
