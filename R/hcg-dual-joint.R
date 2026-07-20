# EXPERIMENTAL: dual-likelihood HCG with the EXACT JOINT block B of
# SS_OPTIMIZATION.md III.4/III.5 -- kept fully separate from the shipped
# hcg_dual_estimate() (which uses the modular per-group block B). May or may
# not be deployed; see ../test_joint.R for the comparison battery.
#
# Difference from the modular estimator: block B maximizes
#   l_sel(K) + l_tr(theta; E(K))
# over ALL groups' degree counts jointly (theta held fixed at block A's
# value), subject to the m constraints sum_d K^(g)_d = N_g -- rather than
# maximizing l_sel alone group by group. The transition factor l_tr depends
# on K only through the m edge-end totals E_g = sum_d d K^(g)_d, so the
# joint Hessian is Diag(a) + D C D^T (R10): inverted by Woodbury with a
# DIAGONAL inner D^T A^-1 D (disjoint column support), and the m-constraint
# KKT system reduces to an m x m solve (III.4). At m = 1 this collapses to
# the Sherman-Morrison Newton of Part II.

# Internal: the transition log-likelihood as a function of the edge-end
# totals E (theta FIXED), plus its analytic gradient. Terms not involving E
# (log theta[r, c]) are dropped: they do not affect block B's maximization.
#   l_tr(E) = sum_i [ log u_{i,c_i} - log E_{c_i} - log S_i ],
#   u_{ik} = E_k - dep_{ik},  S_i = sum_k theta[r_i, k] u_{ik} / E_k.
hcg_transition_of_e <- function(edge_totals, theta, recruiter_group,
                                recruit_group, depletion_by_group) {
  u <- sweep(-depletion_by_group, 2, edge_totals, "+")
  own <- cbind(seq_along(recruit_group), recruit_group)
  # Only the RECRUIT'S OWN availability must be strictly positive (the
  # sampled member had to be available). Other groups' u may legitimately
  # touch 0 -- a fully-depleted group contributes zero availability to the
  # denominator, which Eq. (4) handles naturally. Rejecting any(u <= 0)
  # wholesale spuriously -Infs every state where some group sits at its
  # sampled-count floor (routine at high sampling fraction) and stalls the
  # monotone acceptance.
  if (any(u[own] <= 0)) {
    return(list(value = -Inf, gradient = NULL))
  }
  u_clamped <- pmax(u, 0)
  ratio <- sweep(u_clamped, 2, edge_totals, "/")
  s_i <- rowSums(theta[recruiter_group, , drop = FALSE] * ratio)
  if (any(s_i <= 0)) {
    return(list(value = -Inf, gradient = NULL))
  }
  value <- sum(log(u[own])) - sum(log(edge_totals[recruit_group])) -
    sum(log(s_i))
  # gradient: d l / d E_g =
  #   sum_{i: c_i = g} (1/u_{ig} - 1/E_g)
  #   - sum_i theta[r_i, g] * 1{u_{ig} > 0} * dep_{ig} / (E_g^2 * S_i)
  # (clamped entries are flat in E_g: subgradient 0 on the depleted side)
  m <- length(edge_totals)
  own_term <- vapply(seq_len(m), function(g) {
    rows <- recruit_group == g
    if (!any(rows)) return(0)
    sum(1 / u[rows, g] - 1 / edge_totals[g])
  }, numeric(1))
  denom_term <- colSums(
    theta[recruiter_group, , drop = FALSE] * (u > 0) *
      sweep(depletion_by_group, 2, edge_totals^2, "/") / s_i
  )
  list(value = value, gradient = own_term - denom_term)
}

# Internal: m x m Hessian of l_tr in E, by central differences of the
# analytic gradient (m <= ~10, so this is cheap and avoids second-derivative
# algebra).
hcg_transition_hessian_e <- function(edge_totals, theta, recruiter_group,
                                     recruit_group, depletion_by_group) {
  m <- length(edge_totals)
  hess <- matrix(0, m, m)
  for (g in seq_len(m)) {
    h <- max(1e-4 * edge_totals[g], 1e-2)
    up <- edge_totals; up[g] <- up[g] + h
    dn <- edge_totals; dn[g] <- dn[g] - h
    grad_up <- hcg_transition_of_e(up, theta, recruiter_group,
                                   recruit_group, depletion_by_group)$gradient
    grad_dn <- hcg_transition_of_e(dn, theta, recruiter_group,
                                   recruit_group, depletion_by_group)$gradient
    if (is.null(grad_up) || is.null(grad_dn)) return(NULL)
    hess[, g] <- (grad_up - grad_dn) / (2 * h)
  }
  (hess + t(hess)) / 2
}

# Internal: the joint block-B solver (III.4). Maximizes
# l_sel(K) + l_tr(E(K)) over the stacked free coordinates of all groups,
# subject to sum_d K^(g)_d = N_g for each group, by feasible-start Newton
# with the Woodbury inverse of H = Diag(a) + D C D^T and the m-constraint
# KKT reduction. Warm-started from `initial_counts` (typically the modular
# per-group solution, already feasible).
hcg_joint_block_b <- function(selections, initial_counts, group_sizes,
                              theta, recruiter_group, recruit_group,
                              depletion_by_group,
                              tol = 1e-9, max_iterations = 60L) {
  m <- length(selections)
  free_sets <- lapply(selections, function(s) which(lengths(s$offsets) > 0))
  n_free <- vapply(free_sets, length, integer(1))
  offset_at <- cumsum(c(0L, n_free))
  total_free <- sum(n_free)
  counts <- initial_counts

  edge_totals_of <- function(counts) {
    vapply(seq_len(m), function(g) {
      sum(selections[[g]]$degree_value * counts[[g]])
    }, numeric(1))
  }
  joint_loglik <- function(counts) {
    sel <- 0
    for (g in seq_len(m)) {
      val <- ss_selection_loglik(counts[[g]], selections[[g]])
      if (!is.finite(val)) return(-Inf)
      sel <- sel + val
    }
    tr <- hcg_transition_of_e(edge_totals_of(counts), theta, recruiter_group,
                              recruit_group, depletion_by_group)$value
    sel + tr
  }
  put_free <- function(counts, x) {
    for (g in seq_len(m)) {
      if (n_free[g] > 0) {
        counts[[g]][free_sets[[g]]] <-
          x[(offset_at[g] + 1):(offset_at[g] + n_free[g])]
      }
    }
    counts
  }
  get_free <- function(counts) {
    unlist(lapply(seq_len(m), function(g) counts[[g]][free_sets[[g]]]))
  }

  if (total_free == 0L) {
    return(list(counts = counts, edge_totals = edge_totals_of(counts),
                converged = TRUE, iterations = 0L,
                log_likelihood = joint_loglik(counts)))
  }

  x <- get_free(counts)
  converged <- FALSE
  iterations <- 0L

  for (iteration in seq_len(max_iterations)) {
    iterations <- iteration
    counts <- put_free(counts, x)
    edge_totals <- edge_totals_of(counts)

    # Per-group selection pieces (as in ss_degree_mle, but sigma's from the
    # CURRENT E) and the transition pieces in E.
    grad <- numeric(total_free)
    curvature <- numeric(total_free)      # a_d < 0, stacked
    sigma2 <- numeric(m)
    degree_stacked <- numeric(total_free) # D's nonzero entries
    group_of <- integer(total_free)
    for (g in seq_len(m)) {
      s <- selections[[g]]
      if (n_free[g] == 0) next
      rows <- (offset_at[g] + 1):(offset_at[g] + n_free[g])
      remaining <- edge_totals[g] - s$depletion_before
      sigma1 <- sum(1 / remaining)
      sigma2[g] <- sum(1 / remaining^2)
      fs <- free_sets[[g]]
      grad[rows] <- vapply(seq_along(fs), function(j) {
        sum(1 / (counts[[g]][fs[j]] - s$offsets[[fs[j]]]))
      }, numeric(1)) - s$degree_value[fs] * sigma1
      curvature[rows] <- vapply(seq_along(fs), function(j) {
        -sum(1 / (counts[[g]][fs[j]] - s$offsets[[fs[j]]])^2)
      }, numeric(1))
      degree_stacked[rows] <- s$degree_value[fs]
      group_of[rows] <- g
    }
    transition <- hcg_transition_of_e(edge_totals, theta, recruiter_group,
                                      recruit_group, depletion_by_group)
    hess_e <- hcg_transition_hessian_e(edge_totals, theta, recruiter_group,
                                       recruit_group, depletion_by_group)
    if (!is.finite(transition$value) || is.null(hess_e)) break
    grad <- grad + degree_stacked * transition$gradient[group_of]

    # Woodbury pieces for H = Diag(a) + D C D^T. D^T A^-1 D is diagonal
    # (disjoint support); C = Diag(sigma2) + hess_e.
    middle_c <- diag(sigma2, m) + hess_e
    dtaid <- vapply(seq_len(m), function(g) {
      rows <- group_of == g
      if (!any(rows)) return(0)
      sum(degree_stacked[rows]^2 / curvature[rows])
    }, numeric(1))
    woodbury_core <- tryCatch(
      solve(solve(middle_c) + diag(dtaid, m)),
      error = function(e) NULL
    )
    if (is.null(woodbury_core)) break
    h_inverse <- function(v) {
      av <- v / curvature
      dt_av <- vapply(seq_len(m), function(g) {
        rows <- group_of == g
        if (!any(rows)) return(0)
        sum(degree_stacked[rows] * av[rows])
      }, numeric(1))
      correction <- (degree_stacked / curvature) *
        as.numeric(woodbury_core %*% dt_av)[group_of]
      av - correction
    }

    # m-constraint KKT reduction: G's column g is the indicator of group g's
    # rows; nu solves (G' H^-1 G) nu = -G' H^-1 grad.
    p <- h_inverse(grad)
    h_inv_g <- vapply(seq_len(m), function(g) {
      as.numeric(group_of == g)
    }, numeric(total_free))
    h_inv_g <- apply(h_inv_g, 2, h_inverse)
    gt_hinv_g <- t(h_inv_g) %*%
      vapply(seq_len(m), function(g) as.numeric(group_of == g),
             numeric(total_free))
    gt_p <- vapply(seq_len(m), function(g) sum(p[group_of == g]), numeric(1))
    nu <- tryCatch(solve(gt_hinv_g, -gt_p), error = function(e) NULL)
    if (is.null(nu)) break
    step <- -(p + as.numeric(h_inv_g %*% nu))

    decrement <- -sum(grad * step)
    if (is.finite(decrement) && abs(decrement) < tol) {
      converged <- TRUE
      break
    }

    current <- joint_loglik(put_free(counts, x))
    step_size <- 1
    improved <- FALSE
    for (halving in 1:50) {
      candidate <- x + step_size * step
      if (joint_loglik(put_free(counts, candidate)) > current) {
        x <- candidate
        improved <- TRUE
        break
      }
      step_size <- step_size / 2
    }
    if (!improved) break
  }

  counts <- put_free(counts, x)
  list(counts = counts, edge_totals = edge_totals_of(counts),
       converged = converged, iterations = iterations,
       log_likelihood = joint_loglik(counts))
}

#' Dual-likelihood HCG estimator with the exact joint block B (EXPERIMENTAL)
#'
#' Identical to `hcg_dual_estimate` except block B is the joint conditional
#' MLE of SS_OPTIMIZATION.md III.4/III.5: all groups' degree counts are
#' maximized together against `l_sel + l_tr` (transition matrix held fixed at
#' block A's value), instead of maximizing `l_sel` alone group by group. The
#' per-group modular solution is used as the warm start for each joint solve.
#' Interface and return shape match `hcg_dual_estimate`.
#'
#' @inheritParams hcg_dual_estimate
#' @return As `hcg_dual_estimate`, plus `joint_block_b` diagnostics.
hcg_dual_estimate_joint <- function(subject_id,
                                    recruiter_id,
                                    degree,
                                    outcome,
                                    population_size,
                                    block_b = c("joint", "modular"),
                                    small_fraction = NULL,
                                    tol = 1e-8,
                                    max_iterations = 100L,
                                    verbose = FALSE) {
  block_b <- match.arg(block_b)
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
  if (is.null(small_fraction)) {
    small_fraction <- length(subject_id) / population_size < 0.01
  }
  if (small_fraction) {
    return(hcg_small_fraction_estimate(
      subject_id, recruiter_id, degree, outcome, population_size
    ))
  }

  recruiter_outcome <- outcome[match(recruiter_id, subject_id)]
  transition_counts <- table(recruiter_outcome, outcome)
  theta_fit <- reversible_theta_mle(transition_counts)
  row_flow <- theta_fit$row_flow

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

  harmonic_mean <- function(x) length(x) / sum(1 / x)
  overall_mean_degree <- harmonic_mean(degree[!is_seed])
  mean_degree <- vapply(groups, function(g) {
    group_degrees <- degree[!is_seed & outcome == g]
    if (length(group_degrees)) harmonic_mean(group_degrees)
    else overall_mean_degree
  }, numeric(1))

  sampled_size <- as.numeric(table(outcome))
  names(sampled_size) <- groups
  updatable <- row_flow > 0 &
    vapply(groups, function(g) any(!is_seed & outcome == g), logical(1))
  if (!all(updatable)) {
    stop(paste0(
      "hcg_dual_estimate_joint (experimental) requires every level to have ",
      "transitions and non-seed members; use hcg_dual_estimate for data ",
      "with empty or seeds-only groups"
    ))
  }

  # Per-group selection data, once.
  selections <- lapply(seq_len(n_groups), function(g) {
    in_group <- group_index == g
    ss_selection_data(degree[in_group], is_seed[in_group])
  })

  y_unnormalized <- ifelse(mean_degree > 0, row_flow / mean_degree, 0)
  y_hat <- y_unnormalized / sum(y_unnormalized)
  prevalence_floor <- sampled_size / population_size
  if (sum(prevalence_floor) >= 1) {
    stop(sprintf(
      paste0("population_size = %g is not larger than the sample size %d: ",
             "nothing to estimate"),
      population_size, sum(sampled_size)
    ), call. = FALSE)
  }
  repeat {
    below <- y_hat < prevalence_floor - 1e-15
    if (!any(below) || all(below)) break
    y_hat[below] <- prevalence_floor[below]
    free <- !below
    y_hat[free] <- (1 - sum(prevalence_floor[below])) *
      y_hat[free] / sum(y_hat[free])
  }
  group_size <- population_size * y_hat

  # Monotone outer loop. The alternation's proposals come from moving
  # subproblems (N_g and block A's floating-E slice), so raw alternation has
  # no monotonicity guarantee and can cycle. But the TOTAL log-likelihood
  #   l(theta, K) = l_sel(K) + l_tr(theta; E(K))
  # is a fixed function of (theta, K) -- it never references N_g -- so each
  # full pass is treated as a PROPOSAL and accepted only at a step length
  # (halving from 1) at which l improves. Cycles in value are impossible;
  # if no step length improves, the loop has reached a blockwise optimum
  # along the proposal segment and stops (flagged `stalled`).
  total_loglik <- function(counts, theta) {
    sel <- 0
    for (g in seq_len(n_groups)) {
      val <- ss_selection_loglik(counts[[g]], selections[[g]])
      if (!is.finite(val)) return(-Inf)
      sel <- sel + val
    }
    edge_totals <- vapply(seq_len(n_groups), function(g) {
      sum(selections[[g]]$degree_value * counts[[g]])
    }, numeric(1))
    tr <- hcg_transition_of_e(edge_totals, theta, recruiter_group,
                              recruit_group, depletion_by_group)$value
    if (!is.finite(tr)) return(-Inf)
    sel + tr +
      sum(log(theta[cbind(recruiter_group, recruit_group)]))
  }

  converged <- FALSE
  stalled <- FALSE
  iterations <- 0L
  transition_method <- NA_character_
  joint_info <- NULL

  # State: counts (list), normalized flow, theta, row_flow, mean_degree.
  current_flow <- theta_fit$flow / sum(theta_fit$flow)
  current_counts <- lapply(seq_len(n_groups), function(g) {
    in_group <- group_index == g
    ss_degree_mle(degree[in_group],
                  pmax(group_size, sampled_size)[g],
                  is_seed[in_group])$population_count
  })
  current_ll <- total_loglik(current_counts, theta_fit$theta)

  for (iteration in seq_len(max_iterations)) {
    iterations <- iteration

    # --- proposal: one full block-B + block-A pass from the current state
    target_sizes <- pmax(group_size, sampled_size)
    initial_counts <- lapply(seq_len(n_groups), function(g) {
      in_group <- group_index == g
      ss_degree_mle(degree[in_group], target_sizes[g],
                    is_seed[in_group])$population_count
    })
    if (block_b == "joint") {
      joint_info <- hcg_joint_block_b(
        selections = selections,
        initial_counts = initial_counts,
        group_sizes = target_sizes,
        theta = theta_fit$theta,
        recruiter_group = recruiter_group,
        recruit_group = recruit_group,
        depletion_by_group = depletion_by_group
      )
      proposal_counts <- joint_info$counts
      proposal_mean_degree <- joint_info$edge_totals / target_sizes
    } else {
      # block_b = "modular": the per-group selection-only fits ARE the
      # proposal (the same block B the shipped estimator uses); the monotone
      # acceptance below is the only difference from hcg_dual_estimate.
      proposal_counts <- initial_counts
      proposal_mean_degree <- vapply(seq_len(n_groups), function(g) {
        sum(selections[[g]]$degree_value * initial_counts[[g]])
      }, numeric(1)) / target_sizes
    }
    transition_fit <- hcg_transition_ml(
      flow_start = theta_fit$flow,
      recruiter_group = recruiter_group,
      recruit_group = recruit_group,
      depletion_by_group = depletion_by_group,
      mean_degree = proposal_mean_degree,
      population_size = population_size
    )
    proposal_flow <- if (is.null(transition_fit)) current_flow else {
      transition_fit$flow / sum(transition_fit$flow)
    }
    if (!is.null(transition_fit)) {
      transition_method <- transition_fit$method
    }

    # --- acceptance, PER BLOCK: halve each block's step until the total
    # likelihood improves, banking each block's gain independently. Coupling
    # both blocks into one segment was tried and REJECTED: when the theta
    # move is harmful, it drowns the K gains at every shared step length and
    # the loop stalls at iteration 1.
    improvement <- 0

    # Block B's move (theta fixed at the current value).
    step_size <- 1
    for (halving in 1:14) {
      blend_counts <- lapply(seq_len(n_groups), function(g) {
        (1 - step_size) * current_counts[[g]] +
          step_size * proposal_counts[[g]]
      })
      blend_ll <- total_loglik(blend_counts, theta_fit$theta)
      if (blend_ll > current_ll + 1e-12) {
        improvement <- improvement + (blend_ll - current_ll)
        current_counts <- blend_counts
        current_ll <- blend_ll
        break
      }
      step_size <- step_size / 2
    }

    # Block A's move (counts fixed at the just-accepted value).
    step_size <- 1
    for (halving in 1:14) {
      blend_flow <- (1 - step_size) * current_flow +
        step_size * proposal_flow
      blend_theta <- sweep(blend_flow, 1,
                           pmax(rowSums(blend_flow), .Machine$double.xmin),
                           "/")
      blend_ll <- total_loglik(current_counts, blend_theta)
      if (blend_ll > current_ll + 1e-12) {
        improvement <- improvement + (blend_ll - current_ll)
        current_flow <- blend_flow
        current_ll <- blend_ll
        theta_fit$theta <- blend_theta
        theta_fit$flow <- blend_flow
        row_flow <- rowSums(blend_flow)
        break
      }
      step_size <- step_size / 2
    }

    if (improvement <= 0) {
      stalled <- TRUE
      converged <- TRUE     # neither block direction improves the total
      break                 # likelihood: blockwise optimum, stop
    }

    edge_totals <- vapply(seq_len(n_groups), function(g) {
      sum(selections[[g]]$degree_value * current_counts[[g]])
    }, numeric(1))
    new_mean_degree <- edge_totals / target_sizes
    change <- max(abs(new_mean_degree - mean_degree) /
                    pmax(mean_degree, .Machine$double.eps))
    mean_degree <- new_mean_degree

    y_unnormalized <- ifelse(mean_degree > 0, row_flow / mean_degree, 0)
    y_hat <- y_unnormalized / sum(y_unnormalized)
    group_size <- population_size * y_hat

    if (verbose) {
      cat(sprintf(
        "  iteration %d: step %.4f, loglik %.6f (+%.2e), dbar change %.3e\n",
        iteration, step_size, current_ll, improvement, change))
    }
    if (change < tol || improvement < 1e-9) {
      converged <- TRUE
      break
    }
  }
  y_unnormalized <- ifelse(mean_degree > 0, row_flow / mean_degree, 0)
  y_hat <- y_unnormalized / sum(y_unnormalized)
  group_size <- population_size * y_hat
  names(y_hat) <- groups
  names(mean_degree) <- groups
  names(group_size) <- groups

  list(
    theta = theta_fit$theta,
    y_hat = y_hat,
    mean_degree = mean_degree,
    group_size = group_size,
    estimation_mode = paste0("finite_population_", block_b, "_monotone"),
    transition_method = transition_method,
    transition_counts = transition_counts,
    joint_block_b = if (is.null(joint_info)) NULL else
      joint_info[c("converged", "iterations", "log_likelihood")],
    is_seed = is_seed,
    iterations = iterations,
    converged = converged,
    stalled = stalled
  )
}
