# HCG parametric bootstrap (low-level port of RDS::HCG.bootstrap).
#
# The bootstrap keeps the observed recruitment tree fixed (subject and
# recruiter ids are unchanged) and resamples the (outcome, degree) pairs
# along it: seed groups from y_hat with size-biased degrees from the
# observed pool, then each recruit in order by a Markov step on theta --
# depletion-adjusted at finite sampling fractions -- with degrees drawn
# from per-group population degree tables that deplete as the tree is
# walked.
#
# OUTPUT-IDENTITY CONTRACT: under the RDS-compatibility settings
#   engine = "r", seed_groups = "yhat", seed_depletion = FALSE
# and given the same fit and RNG seed, this implementation produces
# bit-identical bootstrap samples to RDS::HCG.bootstrap (verified in
# test_dual.R). The DEFAULTS deviate deliberately -- observed seed groups
# and seed depletion, adopted after the seed studies
# (studies/bootstrap/README.md) showed RDS's seed model misstates variance
# under concentrated seeding with homophily and shifts the bootstrap
# distribution at high sampling fractions. The identity contract pins
# three things, each marked QUIRK below and removable later at the cost of
# bit-identity only (never correctness):
#   * the per-group degree tables replicate wtd.table(normwt = TRUE)
#     arithmetic float-for-float, because the counts become sampling
#     probabilities;
#   * every RNG draw happens through the same sample.int call in the same
#     order, including draws inside replicates that subsequently fail;
#   * failure points match the original exactly: an all-zero transition row
#     aborts the replicate before consuming RNG, while an all-zero degree
#     table first takes a fallback draw and only then aborts (the original
#     crashes on its depletion bookkeeping after the fallback draw; the
#     enclosing retry loop then redraws the whole replicate).
#
# Assumptions of this low-level version: rows sorted in recruitment order,
# no missing data anywhere, categorical outcome. Continuous outcomes and
# missing-data handling belong to a higher-level wrapper.

#' HCG parametric bootstrap
#'
#' Resamples (outcome, degree) along the fixed observed recruitment tree
#' under the fitted homophily configuration graph model, and applies `fun`
#' to each replicate.
#'
#' @param subject_id,recruiter_id Identifiers in recruitment order; a
#'   seed's recruiter_id is any value not among subject_id.
#' @param degree Reported network sizes (positive, no missing).
#' @param outcome Group membership (coerced to factor; no missing).
#' @param population_size Known population size N.
#' @param n_samples Number of bootstrap replicates.
#' @param fit The HCG fit the samples are drawn from: a list with `theta`
#'   (row-stochastic transition matrix, rows = recruiter's group), `y_hat`
#'   (group prevalences), and `weights` (per-subject inclusion weights,
#'   used to build the per-group population degree tables).
#' @param fun Function applied to each replicate, which is a data.frame
#'   with columns id, recruiter_id, degree, outcome. Default: identity.
#' @param small_fraction If TRUE, transitions use theta directly (no
#'   depletion adjustment) and the degree tables do not deplete.
#' @param max_retries Attempts per replicate before erroring; failed
#'   attempts consume random numbers, exactly as in RDS::HCG.bootstrap.
#' @param engine "cpp" (default): the compiled generator
#'   (src/hcg_boot_draw.cpp) -- the same sampling distribution, driven by
#'   R's RNG (seed-reproducible), but not draw-for-draw stream-compatible
#'   with RDS. "r": the reference R generator, bit-identical to
#'   RDS::HCG.bootstrap given the same fit and seed (under the default
#'   seed_groups = "yhat").
#' @param seed_groups "observed" (default): seeds keep their observed
#'   groups in every replicate (degrees are still resampled size-biased
#'   within the group) -- the conditional choice, correct whether seeds
#'   were placed deliberately (e.g., all in one group) or arose
#'   haphazardly; calibrated in both cases in the seed studies. "yhat":
#'   redraw seed groups from the fitted prevalences each replicate, as
#'   RDS::HCG.bootstrap does; misstates variance under concentrated
#'   seeding with homophily.
#' @param seed_depletion If TRUE (default), seeds consume their group's
#'   edge-ends and degree-table mass like any other sampled member
#'   (finite population only). FALSE reproduces RDS's generator, which
#'   never depletes seeds -- harmless when seeds are spread, but with
#'   concentrated seeds at a large sampling fraction it leaves the seeded
#'   group artificially undepleted, shifting the whole bootstrap
#'   distribution toward it (breaks percentile CIs).
#' @param allow_unidentified If FALSE (default), error rather than
#'   bootstrap when some sampled group's prevalence is structurally
#'   unidentified: (i) zero incoming off-diagonal transitions (prevalence
#'   collapses toward the lower feasibility bound), or (ii) zero outgoing
#'   off-diagonal transitions despite recruiting -- every recruitment
#'   stayed within the group -- which drives the prevalence toward the
#'   upper feasibility bound. In both cases bootstrap uncertainty for the
#'   share vector would be fictitious: the plug-in replicates are
#'   self-consistently generated from a fit the data cannot pin down, so
#'   no bootstrap diagnostic can detect the failure. TRUE bypasses both
#'   checks, for research use and RDS-compatibility testing.
#' @return List of length n_samples with fun's value for each replicate.
hcg_bootstrap <- function(subject_id,
                          recruiter_id,
                          degree,
                          outcome,
                          population_size,
                          n_samples,
                          fit,
                          fun = identity,
                          small_fraction = FALSE,
                          max_retries = 10L,
                          engine = c("cpp", "r"),
                          seed_groups = c("observed", "yhat"),
                          seed_depletion = TRUE,
                          allow_unidentified = FALSE) {
  engine <- match.arg(engine)
  seed_groups <- match.arg(seed_groups)
  n <- length(subject_id)
  stopifnot(
    length(recruiter_id) == n,
    length(degree) == n,
    length(outcome) == n,
    !anyNA(degree),
    !anyNA(outcome),
    all(degree > 0),
    is.list(fit),
    all(c("theta", "y_hat", "weights") %in% names(fit)),
    length(fit$weights) == n
  )
  outcome <- as.factor(outcome)
  group_levels <- levels(outcome)
  n_groups <- length(group_levels)
  group_index <- as.integer(outcome)
  theta <- as.matrix(fit$theta)
  y_hat <- as.numeric(fit$y_hat)
  stopifnot(nrow(theta) == n_groups, length(y_hat) == n_groups)

  recruiter_index <- match(recruiter_id, subject_id)
  seed_rows <- which(!(recruiter_id %in% subject_id))
  stopifnot(length(seed_rows) > 0)
  recruit_rows <- seq_len(n)[-seed_rows]

  # Refuse to manufacture uncertainty that the data cannot support. The
  # checks are recomputed here (not trusted from the fit's provenance)
  # because `fit` may come from anywhere.
  if (!allow_unidentified) {
    sampled_count <- tabulate(group_index, n_groups)
    if (n_groups >= 2L && length(recruit_rows)) {
      transition_table <- table(
        factor(group_index[recruiter_index[recruit_rows]], seq_len(n_groups)),
        factor(group_index[recruit_rows], seq_len(n_groups))
      )
      incoming <- colSums(transition_table) - diag(transition_table)
      outgoing <- rowSums(transition_table) - diag(transition_table)
      row_total <- rowSums(transition_table)
      unidentified <- incoming == 0 & sampled_count > 0
      if (any(unidentified)) {
        stop(
          "hcg_bootstrap: group(s) ",
          paste(group_levels[unidentified], collapse = ", "),
          " were sampled but never recruited into from another group, so ",
          "their prevalence is not identified by the recruitment ",
          "structure; bootstrap uncertainty for the share vector would be ",
          "fictitious. See studies/bootstrap/README.md (zero-in-column ",
          "pathology). Set allow_unidentified = TRUE to override.",
          call. = FALSE
        )
      }
      ## The mirror condition: a group that recruits but only ever within
      ## itself. Its diagonal alone regenerates its flow row-sum
      ## (t_gg / rt_g = 1), so f_g -> Inf is an exact ray of the reversible
      ## fixed point and the fitted prevalence is driven toward the upper
      ## feasibility boundary -- not rescuable by estimation, and
      ## replicates generated from such a fit are near-deterministic.
      inward_only <- outgoing == 0 & row_total > 0 & sampled_count > 0
      if (any(inward_only)) {
        stop(
          "hcg_bootstrap: group(s) ",
          paste(group_levels[inward_only], collapse = ", "),
          " recruited only within themselves (no outgoing cross-group ",
          "recruitments), so their prevalence is not identified and is ",
          "driven toward the upper feasibility boundary; bootstrap ",
          "uncertainty would be fictitious. See ",
          "studies/bootstrap/FRACTION_STUDY.md (diagonal-only-row ",
          "pathology). Set allow_unidentified = TRUE to override.",
          call. = FALSE
        )
      }
    }
    #impossible <- y_hat * population_size < sampled_count - 1e-6
    #if (any(impossible)) {
    #  stop(
    #    "hcg_bootstrap: the fit implies fewer members of group(s) ",
    #    paste(group_levels[impossible], collapse = ", "),
    #    " than were sampled (y_hat * N < sampled count): the fit is ",
    #    "impossible and cannot generate meaningful replicates. Set ",
    #    "allow_unidentified = TRUE to override.",
    #    call. = FALSE
    #  )
    #}
  }

  # Per-group population degree tables: the fit's weights, aggregated by
  # degree value and scaled so each group's counts sum to y_hat[g] * N.
  # QUIRK (bit-identity): this replicates wtd.table(normwt = TRUE) exactly
  # -- same normalization, same stable sort, same tapply summation order --
  # because these counts feed sample.int as probabilities, where a 1-ulp
  # difference can flip a draw.
  degree_tables <- lapply(seq_len(n_groups), function(g) {
    in_group <- group_index == g
    group_weights <- fit$weights[in_group]
    group_degrees <- degree[in_group]
    normalized <- group_weights * length(group_weights) / sum(group_weights)
    ordering <- order(group_degrees)
    sorted_degrees <- group_degrees[ordering]
    normalized <- normalized[ordering]
    if (anyDuplicated(sorted_degrees)) {
      sums <- tapply(normalized, sorted_degrees, sum)
      value <- as.numeric(names(sums))
      count <- unname(sums)
    } else {
      value <- sorted_degrees
      count <- normalized
    }
    count <- count * y_hat[g] * population_size / sum(count)
    list(
      value = value,
      count = count,
      edge_ends = round(sum(count * value))
    )
  })
  edge_ends <- vapply(degree_tables, `[[`, numeric(1), "edge_ends")

  # Observed degree pools for the fallback draws (seeds, and recruits whose
  # group's table has no positive mass): size-biased draw from the group's
  # observed degrees, or from all observed degrees if the group is empty.
  observed_pool <- lapply(seq_len(n_groups), function(g) {
    pool <- degree[group_index == g]
    if (length(pool) == 0) degree else pool
  })

  draw_replicate <- function() {
    running_count <- lapply(degree_tables, `[[`, "count")
    sampled_edge_ends <- numeric(n_groups)
    boot_group <- integer(n)
    boot_degree <- numeric(n)

    # TODO(remove-rds-compat): the "yhat" branch exists only for
    # cross-validation against RDS::HCG.bootstrap; drop it (and T21/T22)
    # when that contract is retired.
    boot_group[seed_rows] <- if (seed_groups == "observed") {
      group_index[seed_rows]
    } else {
      sample.int(n_groups, length(seed_rows), replace = TRUE, prob = y_hat)
    }
    for (s in seed_rows) {
      pool <- observed_pool[[boot_group[s]]]
      boot_degree[s] <- pool[sample.int(length(pool), 1, prob = pool)]
      # TODO(remove-rds-compat): make seed depletion unconditional (drop
      # the flag) when the RDS-compatibility contract is retired;
      # seed_depletion = FALSE exists only to reproduce RDS's generator.
      if (seed_depletion && !small_fraction) {
        g <- boot_group[s]
        index <- match(boot_degree[s], degree_tables[[g]]$value)
        if (!is.na(index)) {
          running_count[[g]][index] <- max(0, running_count[[g]][index] - 1)
          sampled_edge_ends[g] <- sampled_edge_ends[g] + boot_degree[s]
        }
      }
    }

    for (i in recruit_rows) {
      from <- boot_group[recruiter_index[i]]
      transition_prob <- if (small_fraction) {
        theta[from, ]
      } else {
        pmax(0, theta[from, ] * (edge_ends - sampled_edge_ends) / edge_ends)
      }
      transition_prob[!is.finite(transition_prob)] <- 0
      if (!any(transition_prob > 0)) {
        # QUIRK (bit-identity): the original calls sample.int here and lets
        # it error ("too few positive probabilities"), which consumes no
        # RNG; the enclosing retry redraws the replicate. Same effect,
        # stated explicitly.
        return(NULL)
      }
      to <- boot_group[i] <- sample.int(n_groups, 1, prob = transition_prob)

      draw_weight <- running_count[[to]] * degree_tables[[to]]$value
      if (any(draw_weight > 0)) {
        index <- sample.int(length(draw_weight), 1, prob = draw_weight)
        boot_degree[i] <- degree_tables[[to]]$value[index]
        if (!small_fraction) {
          running_count[[to]][index] <-
            max(0, running_count[[to]][index] - 1)
          sampled_edge_ends[to] <- sampled_edge_ends[to] + boot_degree[i]
        }
      } else {
        pool <- observed_pool[[to]]
        boot_degree[i] <- pool[sample.int(length(pool), 1, prob = pool)]
        if (!small_fraction) {
          # QUIRK (bit-identity): after this fallback draw the original
          # crashes on its depletion bookkeeping (a data.frame index-by-
          # try-error bug), so the replicate aborts -- but only AFTER the
          # fallback consumed one draw. Reproduce: bank the draw, then
          # abort.
          return(NULL)
        }
      }
    }

    data.frame(
      id = subject_id,
      recruiter_id = recruiter_id,
      degree = boot_degree,
      outcome = factor(group_levels[boot_group], levels = group_levels)
    )
  }

  # Compiled engine: flatten the per-group tables and pools once, and
  # assemble each replicate's data.frame without the data.frame()/factor()
  # scanners (the components are valid by construction).
  draw <- if (engine == "cpp") {
    table_offset <- c(0L, cumsum(lengths(lapply(degree_tables, `[[`,
                                                "value"))))
    table_value <- as.numeric(unlist(lapply(degree_tables, `[[`, "value")))
    table_count <- as.numeric(unlist(lapply(degree_tables, `[[`, "count")))
    pool_offset <- c(0L, cumsum(lengths(observed_pool)))
    pool_value <- as.numeric(unlist(observed_pool))
    pool_cumweight <- as.numeric(unlist(lapply(observed_pool, cumsum)))
    recruiter_ref <- recruiter_index
    recruiter_ref[seed_rows] <- 0L
    seed_fixed_group <- integer(n)
    if (seed_groups == "observed") {
      seed_fixed_group[seed_rows] <- group_index[seed_rows]
    }
    replicate_row_names <- c(NA_integer_, -n)
    function() {
      drawn <- hcg_boot_draw_cpp(theta, y_hat, edge_ends, table_value,
                                 table_count, table_offset, pool_value,
                                 pool_cumweight, pool_offset, recruiter_ref,
                                 seed_fixed_group, small_fraction,
                                 seed_depletion)
      if (is.null(drawn)) {
        return(NULL)
      }
      structure(
        list(
          id = subject_id,
          recruiter_id = recruiter_id,
          degree = drawn$degree,
          outcome = structure(drawn$group, levels = group_levels,
                              class = "factor")
        ),
        class = "data.frame",
        row.names = replicate_row_names
      )
    }
  } else {
    draw_replicate
  }

  results <- vector("list", n_samples)
  retries <- 0L
  for (j in seq_len(n_samples)) {
    outcome_box <- NULL
    last_error <- NULL
    for (attempt in seq_len(max_retries)) {
      drawn <- draw()
      if (is.null(drawn)) {
        retries <- retries + 1L
        next
      }
      # The original applies fun inside the retried block, so a failing fun
      # also triggers a redraw (with the failed attempt's RNG consumed).
      # fun's value rides in a box so a legitimate NULL return is kept.
      outcome_box <- tryCatch(list(value = fun(drawn)), error = function(e) {
        last_error <<- e
        NULL
      })
      if (!is.null(outcome_box)) {
        break
      }
      retries <- retries + 1L
    }
    if (is.null(outcome_box)) {
      if (!is.null(last_error)) {
        stop(last_error)
      }
      stop(
        "hcg_bootstrap: replicate failed after ", max_retries,
        " attempts (a reachable group has no degree mass to draw from)"
      )
    }
    results[j] <- list(outcome_box$value)
  }
  attr(results, "retries") <- retries
  results
}
