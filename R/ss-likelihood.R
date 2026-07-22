# Likelihood-based successive sampling (PPSWOR) estimation of a population
# degree distribution -- the maximization replacement for Gile's simulated SS.
#
# Model: subjects are drawn from a finite pool without replacement, with
# probability proportional to degree. If the population holds
# `population_count[j]` members of degree `degree_value[j]`, the probability
# that draw i has degree d_i is
#
#   (remaining members of degree d_i) * d_i / (remaining edge-ends).
#
# Seeds are special: their selection is not modelled (seed choice may be
# degree-biased), but they still deplete the pool, so they contribute no
# likelihood factor while decrementing the running counts.
#
# Derivations: SS_OPTIMIZATION.md Part II; HCG_REVERSIBLE_THETA.md section 6.
# The optimizer is feasible-start equality-constrained Newton (R8) with a
# Sherman-Morrison Hessian solve (R6) and a backtracking line search; the
# likelihood's own log-barrier keeps the bounds inactive (no active set).

# Internal: walk the recruitment-ordered degree sequence once, recording for
# each distinct degree value the "offsets" (how many members of that degree
# had already been drawn when each non-seed draw at that degree occurred),
# the total sampled count per degree, and the edge-end depletion before each
# non-seed draw. Seeds advance the counts but contribute no offsets.
ss_selection_data <- function(degrees, is_seed) {
  degree_value <- sort(unique(degrees))
  value_index <- match(degrees, degree_value)
  n_values <- length(degree_value)

  offsets <- vector("list", n_values)
  sampled_count <- integer(n_values)
  depletion_before <- numeric(sum(!is_seed))
  edge_ends_drawn <- 0
  draw <- 0L

  for (i in seq_along(degrees)) {
    j <- value_index[i]
    if (!is_seed[i]) {
      draw <- draw + 1L
      offsets[[j]] <- c(offsets[[j]], sampled_count[j])
      depletion_before[draw] <- edge_ends_drawn
    }
    sampled_count[j] <- sampled_count[j] + 1L
    edge_ends_drawn <- edge_ends_drawn + degrees[i]
  }

  list(
    degree_value = degree_value,
    offsets = offsets,
    sampled_count = sampled_count,
    depletion_before = depletion_before,
    # Flattened offsets for the C++ likelihood: one concatenated vector plus
    # per-degree-value lengths, precomputed once here so every Newton
    # evaluation avoids walking the ragged list.
    offsets_flat = as.numeric(unlist(offsets)),
    offsets_lengths = lengths(offsets),
    sampled_count_num = as.numeric(sampled_count)
  )
}

# Internal: the selection log-likelihood at a full population-count vector
# (both free and pinned coordinates). Returns -Inf outside the domain, which
# is what lets the line search enforce every bound without an active set:
#   * population_count >= sampled_count  (cannot sample more than exist)
#   * each numerator factor positive     (the log-barrier of (R5))
#   * remaining edge-ends positive.
# Implementation in C++ (src/ss_loglik.cpp), ~the hottest line of the dual
# estimator's profile; the R original is kept below as
# ss_selection_loglik_r for reference and comparison (agreement checked in
# test_dual.R).
ss_selection_loglik_cpp <- function(population_count, selection) {
  ss_selection_loglik_cpp(
    population_count, selection$degree_value, selection$sampled_count_num,
    selection$depletion_before, selection$offsets_flat,
    selection$offsets_lengths
  )
}

# Reference R implementation of the selection log-likelihood -- the original
# of the C++ port above, kept for reference, comparison, and profiling.
# NOTE: experiments that change the objective (e.g. the commented-out barrier
# below) must be mirrored in src/ss_loglik.cpp, or applied here AND the
# active path switched to this function, or they will have no effect --
# ss_degree_mle calls ss_selection_loglik, which is the C++ path.
ss_selection_loglik_r <- ss_selection_loglik <- function(population_count, selection) {
  numerator <- 0
  if (any(population_count < selection$sampled_count - 1e-9)) {
    return(-Inf)
  }
  #numerator <- numerator + .0001 * sum(log(population_count-selection$sampled_count ))
  edge_ends_total <- sum(selection$degree_value * population_count)
  remaining <- edge_ends_total - selection$depletion_before
  if (length(remaining) && any(remaining <= 0)) {
    return(-Inf)
  }

  for (j in seq_along(selection$degree_value)) {
    draw_offsets <- selection$offsets[[j]]
    if (length(draw_offsets)) {
      factors <- population_count[j] - draw_offsets
      if (any(factors <= 0)) {
        return(-Inf)
      }else
        numerator <- numerator + sum(log(factors))
    }
  }
  numerator - sum(log(remaining))
}

# Internal: the (R7) concavity certificate on the constraint's tangent space.
# Always evaluated in COUNT coordinates regardless of the search
# parameterization -- (R7) is a property of the problem, not of the
# coordinates the optimizer happens to walk in.
ss_concavity_margin <- function(hessian_diagonal, free_degree, degree_value,
                                population_count, selection) {
  weight <- 1 / abs(hessian_diagonal)
  edge_ends_total <- sum(degree_value * population_count)
  sigma2 <- sum(1 / (edge_ends_total - selection$depletion_before)^2)
  sigma2 * (
    sum(free_degree^2 * weight) -
      sum(free_degree * weight)^2 / sum(weight)
  )
}

#' Maximum-likelihood population degree distribution under successive sampling
#'
#' Fits the population counts K_d at each observed degree value, subject to
#' sum(K_d) = population_size, by maximizing the PPSWOR selection likelihood.
#' This is the deterministic, likelihood-based replacement for the Monte Carlo
#' draw inside Gile's SS estimator.
#'
#' @param degrees Sampled degrees, in recruitment order.
#' @param population_size Known (or currently assumed) population size N.
#' @param is_seed Logical, same length as degrees; seeds deplete the pool but
#'   contribute no likelihood factor. Default: no seeds.
#' @param tol Convergence tolerance on the Newton decrement.
#' @param max_iterations Cap on Newton iterations.
#' @param selection_data Optional cached result of ss_seed_selection_data to improve speed.
#' @param parameterization Search coordinates. `"count"` (default) optimizes
#'   K_d directly, as derived in HCG_REVERSIBLE_THETA.md section 6.4.
#'   `"logslack"` optimizes u_d = log(K_d - sampled_count_d), which makes the
#'   bound K_d >= n_d structurally unreachable rather than enforced by the
#'   `-Inf` cliff in `ss_selection_loglik` -- see SS_MLE_SOLVER.md section 5b.
#'   The chain rule preserves the diagonal-plus-rank-one Hessian (R6), so the
#'   Sherman-Morrison solve and the (R8) KKT reduction carry over with the
#'   rank-one vector d -> d*s and the constraint vector 1 -> s.
#' @return A list with the fitted degree distribution and diagnostics; the
#'   headline quantity is `mean_degree` = (total edge-ends) / N.
ss_degree_mle <- function(degrees,
                          population_size,
                          is_seed = NULL,
                          tol = 1e-10,
                          max_iterations = 100L,
                          selection_data = NULL,
                          parameterization = c("count", "logslack")) {
  parameterization <- match.arg(parameterization)
  if (is.null(is_seed)) {
    is_seed <- rep(FALSE, length(degrees))
  }
  stopifnot(
    length(degrees) > 0,
    all(is.finite(degrees)),
    all(degrees > 0),
    length(is_seed) == length(degrees),
    is.finite(population_size)
  )
  if (population_size < length(degrees)) {
    stop("population_size is smaller than the number sampled")
  }
  if(is.null(selection_data)){
    selection <- ss_selection_data(degrees, is_seed)
  } else{
    selection <- selection_data
  }
  degree_value <- selection$degree_value
  sampled_count <- selection$sampled_count
  n_nonseed_by_degree <- lengths(selection$offsets)

  # Degrees seen only among seeds carry no likelihood factor; the likelihood
  # is strictly decreasing in their K_d, so the MLE pins them at the bound.
  is_free <- n_nonseed_by_degree > 0
  population_count <- as.numeric(sampled_count)

  no_information <- !any(is_free)
  if (no_information) {
    return(list(
      degree_value = degree_value,
      population_count = population_count,
      mean_degree = NA_real_,
      harmonic_mean_degree = NA_real_,
      log_likelihood = NA_real_,
      iterations = 0L,
      converged = FALSE,
      concavity_margin = NA_real_,
      pinned = !is_free
    ))
  }

  free <- which(is_free)
  free_degree <- degree_value[free]
  free_tally <- n_nonseed_by_degree[free]
  free_target <- population_size - sum(population_count[!is_free])

  # Warm start at the VH (inverse-degree) shape on top of the sampled counts:
  # feasible by construction, and the exact optimum in the n/N -> 0 limit.
  vh_shape <- (free_tally / free_degree) / sum(free_tally / free_degree)
  slack <- free_target - sum(sampled_count[free])
  population_count[free] <- sampled_count[free] + slack * vh_shape

  harmonic_mean_degree <-
    sum(free_tally) / sum(free_tally / free_degree)

  converged <- FALSE
  iterations <- 0L
  concavity_margin <- NA_real_

  if (length(free) == 1L) {
    # The constraint fully determines the single free count.
    population_count[free] <- free_target
    converged <- TRUE
  } else if (parameterization == "count") {
    for (iteration in seq_len(max_iterations)) {
      iterations <- iteration
      edge_ends_total <- sum(degree_value * population_count)
      remaining <- edge_ends_total - selection$depletion_before
      sigma1 <- sum(1 / remaining)
      sigma2 <- sum(1 / remaining^2)

      gradient <- vapply(
        seq_along(free),
        function(j) {
          sum(1 / (population_count[free[j]] - selection$offsets[[free[j]]]))
        },
        numeric(1)
      ) - free_degree * sigma1

      hessian_diagonal <- vapply(
        seq_along(free),
        function(j) {
          -sum(1 / (population_count[free[j]] - selection$offsets[[free[j]]])^2)
        },
        numeric(1)
      )

      # Sherman-Morrison solve against H = Diag(a) + sigma2 * d d^T,
      # then the single-constraint KKT reduction (R8).
      scaled_degree <- free_degree / hessian_diagonal
      denominator <- 1 + sigma2 * sum(free_degree^2 / hessian_diagonal)
      solve_h <- function(x) {
        x / hessian_diagonal -
          sigma2 * scaled_degree * sum(scaled_degree * x) / denominator
      }
      newton_p <- solve_h(gradient)
      newton_r <- solve_h(rep(1, length(free)))
      multiplier <- -sum(newton_p) / sum(newton_r)
      newton_step <- -(newton_p + multiplier * newton_r)
      # (R6) is Diag(a) + sigma2*d d', which is indefinite on the constraint's
      # tangent space whenever the (R7) certificate fails -- routine under
      # heavy-tailed degrees (studies/contra_gile: concavity margin up to 59).
      # Sherman-Morrison inverts it without complaint and returns a DESCENT
      # direction; the line search then rejects every step and the loop exits
      # at the warm start with converged = FALSE. Flipping restores ascent
      # (g'(-s) = -g's > 0) and preserves feasibility (1'(-s) = -1's = 0).
      directional <- sum(gradient * newton_step)
      if (!is.finite(directional) || directional <= 0) {
        newton_step <- -newton_step
        directional <- -directional
      }
      if (!is.finite(directional) || directional <= 0) {
        # Degenerate (Hessian solve gave a direction orthogonal to g). Fall
        # back to the tangent-space projected gradient, which is an ascent
        # direction unless g is constant across free coordinates -- and
        # g_d = nu for all free d is exactly the KKT condition.
        newton_step <- gradient - mean(gradient)
        directional <- sum(gradient * newton_step)
        if (!is.finite(directional) || directional <= 0) {
          converged <- TRUE
          break
        }
      }
      newton_decrement <- -sum(gradient * newton_step)
      if (is.finite(newton_decrement) && abs(newton_decrement) < tol) {
        converged <- TRUE
        break
      }

      # Backtracking line search; -Inf outside the domain does the bound work.
      current_loglik <- ss_selection_loglik(population_count, selection)
      step_size <- 1
      improved <- FALSE
      for (halving in 1:60) {
        candidate <- population_count
        candidate[free] <- population_count[free] + step_size * newton_step
        if (ss_selection_loglik(candidate, selection) > current_loglik) {
          population_count <- candidate
          improved <- TRUE
          break
        }
        step_size <- step_size / 2
      }
      if (!improved) {
        break
      }
    }

    concavity_margin <- ss_concavity_margin(
      hessian_diagonal, free_degree, degree_value, population_count, selection)

  } else {
    # --- log-slack reparameterization: u = log(K - sampled_count) -----------
    # K_d = b_d + exp(u_d) > b_d holds structurally, so the K >= n_d cliff in
    # ss_selection_loglik can never fire and the line search cannot stall on
    # it (SS_MLE_SOLVER.md section 5b). Chain rule:
    #   g^u = g * s,   H^u = Diag(a*s^2 + g*s) + sigma2 (d*s)(d*s)'
    # -- still diagonal-plus-rank-one, so the Sherman-Morrison solve is
    # unchanged with the rank-one vector d -> d*s. The equality
    # sum(K) = free_target becomes sum(exp(u)) = slack_target (nonlinear), but
    # the STEP constraint stays linear (s'du = 0), so (R8) applies with
    # 1 -> s, and feasibility is restored exactly by a common additive shift
    # in u (which rescales every s_d by a constant).
    bound <- as.numeric(sampled_count[free])
    slack_target <- free_target - sum(bound)

    if (slack_target <= 0) {
      # Census: no slack to distribute, every free count sits at its bound.
      # log(0) is not representable, so short-circuit rather than reparameterize.
      population_count[free] <- bound
      converged <- TRUE
      hessian_diagonal <- vapply(
        seq_along(free),
        function(j) {
          -sum(1 / (population_count[free[j]] - selection$offsets[[free[j]]])^2)
        },
        numeric(1)
      )
    } else {
      restore <- function(v) v + log(slack_target / sum(exp(v)))
      u <- restore(log(pmax(population_count[free] - bound, 1e-12)))
      population_count[free] <- bound + exp(u)

      for (iteration in seq_len(max_iterations)) {
        iterations <- iteration
        s <- exp(u)
        edge_ends_total <- sum(degree_value * population_count)
        remaining <- edge_ends_total - selection$depletion_before
        sigma1 <- sum(1 / remaining)
        sigma2 <- sum(1 / remaining^2)

        gradient <- vapply(
          seq_along(free),
          function(j) {
            sum(1 / (population_count[free[j]] - selection$offsets[[free[j]]]))
          },
          numeric(1)
        ) - free_degree * sigma1

        hessian_diagonal <- vapply(
          seq_along(free),
          function(j) {
            -sum(1 / (population_count[free[j]] - selection$offsets[[free[j]]])^2)
          },
          numeric(1)
        )

        # Chain rule into u. Unlike (R6a) in count coordinates, a*s^2 + g*s
        # carries NO sign guarantee -- the second term is positive wherever
        # g > 0 -- so clamp strictly negative before dividing.
        gradient_u <- gradient * s
        degree_u <- free_degree * s
        hessian_u <- pmin(hessian_diagonal * s^2 + gradient * s, -1e-300)

        scaled_degree <- degree_u / hessian_u
        denominator <- 1 + sigma2 * sum(degree_u^2 / hessian_u)
        solve_h <- function(x) {
          x / hessian_u -
            sigma2 * scaled_degree * sum(scaled_degree * x) / denominator
        }
        newton_p <- solve_h(gradient_u)
        newton_r <- solve_h(s)                    # (R8) with 1 -> s
        multiplier <- -sum(s * newton_p) / sum(s * newton_r)
        newton_step <- -(newton_p + multiplier * newton_r)

        # Same ascent guard as the count branch; still needed here because
        # the rank-one term can flip the direction even after the clamp.
        directional <- sum(gradient_u * newton_step)
        if (!is.finite(directional) || directional <= 0) {
          newton_step <- -newton_step
          directional <- -directional
        }
        if (!is.finite(directional) || directional <= 0) {
          newton_step <- gradient_u - mean(gradient_u)
          directional <- sum(gradient_u * newton_step)
          if (!is.finite(directional) || directional <= 0) {
            converged <- TRUE
            break
          }
        }
        if (is.finite(directional) && directional < tol) {
          converged <- TRUE
          break
        }

        current_loglik <- ss_selection_loglik(population_count, selection)
        step_size <- 1
        improved <- FALSE
        for (halving in 1:60) {
          u_try <- u + step_size * newton_step
          if (all(is.finite(u_try))) {
            # -700 guards exp() underflow to exactly 0, which would freeze
            # that coordinate for the rest of the run (g^u = g*s = 0).
            u_try <- restore(pmax(u_try, -700))
            candidate <- population_count
            candidate[free] <- bound + exp(u_try)
            if (ss_selection_loglik(candidate, selection) > current_loglik) {
              population_count <- candidate
              u <- u_try
              improved <- TRUE
              break
            }
          }
          step_size <- step_size / 2
        }
        if (!improved) {
          break
        }
      }
    }

    concavity_margin <- ss_concavity_margin(
      hessian_diagonal, free_degree, degree_value, population_count, selection)
  }

  edge_ends_total <- sum(degree_value * population_count)
  list(
    degree_value = degree_value,
    population_count = population_count,
    mean_degree = edge_ends_total / population_size,
    harmonic_mean_degree = harmonic_mean_degree,
    log_likelihood = ss_selection_loglik(population_count, selection),
    iterations = iterations,
    converged = converged,
    concavity_margin = concavity_margin,
    pinned = !is_free
  )
}
