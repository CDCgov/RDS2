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
#' @details
#' \strong{How many replicates.} A few hundred is enough for an exploratory
#' standard error. Percentile intervals for publication want on the order
#' of 5000, since the interval endpoints are order statistics in the tails
#' and are far noisier than the centre.
#'
#' \strong{When to run in parallel.} The saving scales with total work --
#' `n_samples` times the cost of `fun` -- because forking costs a fixed
#' overhead paid once. At a few hundred replicates of a cheap `fun` the
#' overhead is a large share of the run and parallel is marginal; at the
#' ~5000 replicates a publication interval wants it pays well even when
#' `fun` is cheap, and best when `fun` refits the estimator. The draw
#' itself is compiled and is rarely the bottleneck.
#'
#' \strong{Reproducibility under parallel = TRUE.} Forked workers cannot
#' share R's RNG stream, so a parallel run does not reproduce the serial
#' run's replicates from the same seed, and its results also depend on
#' `ncores`, which fixes how streams are assigned to workers. To make a
#' parallel run reproducible, call `RNGkind("L'Ecuyer-CMRG")` before
#' `set.seed()` and hold `ncores` fixed; under any other generator the
#' replicates vary from run to run. `rds_bootstrap` does not set the
#' generator itself, because changing `RNGkind()` would discard the seed
#' the caller had just set. None of this biases anything -- the sampling
#' distribution is identical, only the particular replicates drawn differ.
#'
#' @param fit A fitted model: an `rds_fit` from [hcg()], [hcg_exact()] or
#'   `rds_estimate()$fit`. Everything the bootstrap needs comes from here --
#'   the transition matrix, the prevalences, the per-group degree tables, the
#'   recruitment tree, the population size and the estimator branch. A
#'   hand-built fit works if it carries `theta`, `y_hat`, `weights`, and a
#'   `data` frame with `subject_id`, `recruiter_id`, `degree` and `outcome` in
#'   recruitment order.
#' @param n_samples Number of bootstrap replicates.
#' @param fun Applied to each replicate; its values are what is returned.
#'   The replicate is a data frame with `id`, `recruiter_id`, `degree` and
#'   `outcome`. Note that `fun` must recompute *the same estimator* that was
#'   computed on the data -- an unweighted summary of a replicate estimates
#'   the unweighted sample quantity, not the weighted one.
#' @param parallel Fork the replicates across processes.
#' @param ncores Number of processes when `parallel = TRUE`.
#' @param ... Internal and testing options, validated against a known set:
#'   `engine` (`"cpp"`/`"r"`), `seed_groups`, `seed_depletion`,
#'   `max_retries`, `allow_unidentified`. `engine` lives here rather than in
#'   the public signature because the R reference implementation exists to
#'   cross-check the compiled one, not to be chosen by users.
#' @return List of length `n_samples` holding `fun`'s value for each
#'   replicate, with attributes `retries` and -- when the fit records its
#'   pre-recoding outcome -- `reconstruction_fallbacks`.
#' @details
#' The bootstrap holds the observed recruitment tree fixed and re-draws each
#' recruit's group from the fitted transition matrix and their degree from the
#' fitted per-group degree distribution.
#'
#' **Replicates carry original outcome values, not the recoded ones.** A fit
#' made through `rds_estimate()` records what the outcome was before it was
#' binned (continuous) or pooled (rare groups), so each replicate unit has an
#' original value drawn from the observed values sharing its fitted group and
#' degree. Without that record -- a bare [hcg()] fit -- replicates carry the
#' fitted groups and only statistics of `degree` are meaningful.
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(todiseased, data = rdsmadrona, population_size = 1000)$fit
#'
#' # Replicates carry raw values, not the two bins the model was fitted on.
#' rep1 <- rds_bootstrap(fit, n_samples = 1, fun = identity)[[1]]
#' range(rep1$outcome)
#'
#' # `fun` must recompute the estimator: this is the bootstrap distribution of
#' # the UNWEIGHTED replicate mean, which centres on the unweighted sample
#' # mean -- not on the weighted estimate rds_estimate() reports.
#' reps <- rds_bootstrap(fit, n_samples = 20, fun = function(b) mean(b$outcome))
#' c(bootstrap = mean(unlist(reps)), sample = mean(rdsmadrona$todiseased))
#' @export
rds_bootstrap <- function(fit,
                          n_samples,
                          fun = identity,
                          parallel = FALSE,
                          ncores = parallel::detectCores(),
                          ...) {
  # Everything comes from the fit, and deliberately so.
  #
  # This is a parametric bootstrap OF A FITTED MODEL: theta, the prevalences
  # and the per-group degree tables were all estimated on one particular tree,
  # at one population size, on one branch of the estimator. Re-supplying any
  # of that could only ever repeat what the fit already knows or contradict
  # it. The previous signature took the data as well, and its one achievable
  # mistake was passing the user's own outcome instead of the recoded one the
  # fit was built on -- which is unanswerable, because a fit on binned or
  # pooled groups has no correct outcome the caller could name. Dropping the
  # arguments removes the mistake rather than diagnosing it.
  #
  # A hand-built fit works too, provided it looks like one: a list with
  # `theta`, `y_hat`, `weights`, and a `data` frame carrying `subject_id`,
  # `recruiter_id`, `degree` and `outcome` in recruitment order. Add
  # `outcome_original` to that frame and replicates get pre-recoding values
  # back (see R/reconstruct.R).
  fd <- fit$data
  if (is.null(fd)) {
    stop("rds_bootstrap(): `fit` carries no `data`. Fits from hcg(), hcg_exact() and rds_estimate() always do; a hand-built fit needs a `data` frame with subject_id, recruiter_id, degree and outcome, in recruitment order.",
         call. = FALSE)
  }
  need <- c("subject_id", "recruiter_id", "degree", "outcome")
  miss <- setdiff(need, names(fd))
  if (length(miss)) {
    stop(sprintf("rds_bootstrap(): fit$data is missing %s.",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  }
  outcome <- fd$outcome
  subject_id <- fd$subject_id
  recruiter_id <- fd$recruiter_id
  degree <- fd$degree
  seed_weights <- fit$seed_weights

  # The branch and the population size follow the fit for the same reason: a
  # small-fraction fit has no finite-population correction to bootstrap under,
  # and a fit's theta is only coherent at the N it was estimated at.
  small_fraction <- identical(fit$estimation_mode, "small_fraction")
  population_size <- if (!is.null(fit$group_size)) {
    sum(as.numeric(fit$group_size))
  } else if (small_fraction) {
    # N is only a reporting scale on this branch; the draw needs a finite
    # value and any large one gives the same n/N -> 0 limit.
    length(subject_id) * 1e6
  } else {
    stop("rds_bootstrap(): the fit carries no population size and is not a small-fraction fit.",
         call. = FALSE)
  }

  # If the fit records what the outcome was BEFORE recoding, replicates get
  # the original values back (see R/reconstruct.R). Without it a replicate
  # carries bin or bucket labels and only statistics of `degree` are usable.
  recon_tab <- NULL
  if (!is.null(fd$outcome_original)) {
    recon_tab <- .recon_table(fd$outcome, fd$degree, fd$outcome_original)
  }
  recon_fallbacks <- 0L
  .apply_reconstruction <- function(df) {
    if (is.null(recon_tab)) return(df)
    r <- .recon_draw(df$outcome, df$degree, recon_tab)
    recon_fallbacks <<- recon_fallbacks + r$n_fallback
    df$outcome_group <- df$outcome      # the fitted group, kept for reference
    df$outcome <- r$value
    df
  }

  # Internal / testing options. `engine` is here rather than in the public
  # signature because nobody wants "bit-identical but slower" -- but the R
  # reference implementation is the only cross-check on the compiled engine
  # (src/hcg_boot_draw.cpp), which the two are only DISTRIBUTIONALLY
  # equivalent under, so it must stay reachable for the test suite.
  .dots <- list(...)
  .check_dots(.dots, c("engine", "seed_groups", "seed_depletion",
                       "max_retries", "allow_unidentified"), "rds_bootstrap")
  engine <- match.arg(.dot(.dots, "engine", "cpp"), c("cpp", "r"))
  seed_groups <- match.arg(.dot(.dots, "seed_groups", "observed"),
                           c("observed", "yhat"))
  seed_depletion <- .dot(.dots, "seed_depletion", TRUE)
  max_retries <- .dot(.dots, "max_retries", 10L)
  allow_unidentified <- .dot(.dots, "allow_unidentified", FALSE)

  # The bootstrap walks the observed tree, and both engines require each
  # recruiter to appear before their recruits (src/hcg_boot_draw.cpp:11-12).
  # Only the topological invariant matters here -- unlike hcg_exact(), nothing
  # in the resampling depends on the temporal sequence -- so no `time` is
  # required, but the order is still checked rather than assumed.
  if (!.parent_precedes(subject_id, recruiter_id)) {
    p <- .parent_index(subject_id, recruiter_id)
    bad <- which(!is.na(p) & p >= seq_along(subject_id))
    stop(sprintf("rds_bootstrap(): %d subject(s) appear before their recruiter (row%s %s). The bootstrap resamples along the observed tree, so recruiters must precede their recruits. Sort by order(time, wave, id), or use rds_estimate() and bootstrap its fit.",
                 length(bad), if (length(bad) > 1) "s" else "",
                 .row_list(bad)), call. = FALSE)
  }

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

  # Design-weighted seeds: the PARAMETRIC seed redraw (SEED_WEIGHTS.md
  # section 6.2). When the FIT used seed weights, the seeds are asserted to
  # be random draws from the population, so the parametric bootstrap must
  # redraw them from the FITTED population exactly as it redraws recruits:
  # each replicate seed slot's group is drawn iid from y_hat, its degree
  # from the group's fitted population degree table (a PERSON draw,
  # proportional to counts -- the design selects people irrespective of
  # degree, unlike the recruits' size-biased edge-end draw), and its design
  # weight stays FIXED at the slot's observed w (a design constant). This
  # centers every replicate component at the fit, which quantile intervals
  # need. (A w-weighted resample of the OBSERVED seed tuples was
  # implemented first and rejected by measurement: it reproduces the SD --
  # calibration 0.99-1.02 -- but injects the seed information twice, once
  # through the fitted theta that generates the tree and once through the
  # resample, randomly shifting the bootstrap distribution's center off
  # y_hat by ~0.5 SD and leaving percentile intervals at 0.86-0.92
  # coverage; see studies/random_seed/bootstrap.) The slot weights ride on
  # the replicate as a `seed_weights` column (NA off seeds) so `fun` can
  # refit the seeded estimator. seed_weights = NULL preserves the
  # conditional-on-seeds bootstrap (and every bit-identity contract)
  # exactly -- the correct mode when the fit treated seeds as fixed.
  seed_parametric <- !is.null(seed_weights)
  if (seed_parametric) {
    if (length(seed_weights) != n) {
      stop("seed_weights must have one entry per subject (NA for ",
           "non-seeds)", call. = FALSE)
    }
    has_weight <- !is.na(seed_weights)
    if (any(has_weight & !(seq_len(n) %in% seed_rows)) ||
        !all(seed_rows %in% which(has_weight))) {
      stop("seed_weights must be supplied for exactly the seed rows",
           call. = FALSE)
    }
    seed_slot_w <- as.numeric(seed_weights[seed_rows])
    if (!all(is.finite(seed_slot_w)) || any(seed_slot_w <= 0)) {
      stop("seed weights must be positive and finite", call. = FALSE)
    }
    if (seed_groups != "observed") {
      stop("the parametric seed redraw replaces the seed-group model; ",
           "use seed_groups = \"observed\" (the default)", call. = FALSE)
    }
    n_seed_slots <- length(seed_rows)
    seed_slot_weights_full <- rep(NA_real_, n)
    seed_slot_weights_full[seed_rows] <- seed_slot_w
  }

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
          "rds_bootstrap: group(s) ",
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
          "rds_bootstrap: group(s) ",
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
    #    "rds_bootstrap: the fit implies fewer members of group(s) ",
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

  # Parametric seed redraw for one replicate: groups iid from y_hat,
  # degrees a PERSON draw from the group's fitted degree table (counts,
  # not counts * value), size-biased observed-pool fallback for a drawn
  # group with no table mass.
  if (seed_parametric) {
    draw_seed_parametric <- function() {
      drawn_group <- sample.int(n_groups, n_seed_slots, replace = TRUE,
                                prob = y_hat)
      drawn_degree <- vapply(drawn_group, function(g) {
        counts <- degree_tables[[g]]$count
        if (any(counts > 0)) {
          degree_tables[[g]]$value[sample.int(length(counts), 1,
                                              prob = counts)]
        } else {
          pool <- observed_pool[[g]]
          pool[sample.int(length(pool), 1, prob = pool)]
        }
      }, numeric(1))
      list(group = drawn_group, degree = drawn_degree)
    }
  }

  draw_replicate <- function() {
    running_count <- lapply(degree_tables, `[[`, "count")
    sampled_edge_ends <- numeric(n_groups)
    boot_group <- integer(n)
    boot_degree <- numeric(n)

    # TODO(remove-rds-compat): the "yhat" branch exists only for
    # cross-validation against RDS::HCG.bootstrap; drop it (and T21/T22)
    # when that contract is retired.
    if (seed_parametric) {
      drawn_seeds <- draw_seed_parametric()
      boot_group[seed_rows] <- drawn_seeds$group
      boot_degree[seed_rows] <- drawn_seeds$degree
      if (seed_depletion && !small_fraction) {
        for (s in seed_rows) {
          g <- boot_group[s]
          index <- match(boot_degree[s], degree_tables[[g]]$value)
          if (!is.na(index)) {
            running_count[[g]][index] <-
              max(0, running_count[[g]][index] - 1)
            sampled_edge_ends[g] <- sampled_edge_ends[g] + boot_degree[s]
          }
        }
      }
    } else {
      boot_group[seed_rows] <- if (seed_groups == "observed") {
        group_index[seed_rows]
      } else {
        sample.int(n_groups, length(seed_rows), replace = TRUE,
                   prob = y_hat)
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
            running_count[[g]][index] <-
              max(0, running_count[[g]][index] - 1)
            sampled_edge_ends[g] <- sampled_edge_ends[g] + boot_degree[s]
          }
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

    replicate_frame <- data.frame(
      id = subject_id,
      recruiter_id = recruiter_id,
      degree = boot_degree,
      outcome = factor(group_levels[boot_group], levels = group_levels)
    )
    replicate_frame <- .apply_reconstruction(replicate_frame)
    if (seed_parametric) {
      replicate_frame$seed_weights <- seed_slot_weights_full
    }
    replicate_frame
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
    seed_fixed_degree <- numeric(n)
    replicate_row_names <- c(NA_integer_, -n)
    function() {
      if (seed_parametric) {
        # The seed draw uses R's sample.int, the tree draw R's unif_rand
        # stream inside C++; both consume the same RNG sequentially, so
        # set.seed reproduces replicates as before.
        drawn_seeds <- draw_seed_parametric()
        seed_fixed_group[seed_rows] <- drawn_seeds$group
        seed_fixed_degree[seed_rows] <- drawn_seeds$degree
      }
      drawn <- hcg_boot_draw_cpp(theta, y_hat, edge_ends, table_value,
                                 table_count, table_offset, pool_value,
                                 pool_cumweight, pool_offset, recruiter_ref,
                                 seed_fixed_group, seed_fixed_degree,
                                 small_fraction, seed_depletion)
      if (is.null(drawn)) {
        return(NULL)
      }
      columns <- list(
        id = subject_id,
        recruiter_id = recruiter_id,
        degree = drawn$degree,
        outcome = structure(drawn$group, levels = group_levels,
                            class = "factor")
      )
      if (seed_parametric) {
        columns$seed_weights <- seed_slot_weights_full
      }
      .apply_reconstruction(structure(
        columns,
        class = "data.frame",
        row.names = replicate_row_names
      ))
    }
  } else {
    draw_replicate
  }

  # One replicate, including the redraw loop. Returns its own retry count so
  # the total can be accumulated identically whether or not the replicates
  # ran in separate processes.
  run_replicate <- function(j) {
    outcome_box <- NULL
    last_error <- NULL
    local_retries <- 0L
    for (attempt in seq_len(max_retries)) {
      drawn <- draw()
      if (is.null(drawn)) {
        local_retries <- local_retries + 1L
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
      local_retries <- local_retries + 1L
    }
    if (is.null(outcome_box)) {
      if (!is.null(last_error)) {
        stop(last_error)
      }
      stop(
        "rds_bootstrap: replicate failed after ", max_retries,
        " attempts (a reachable group has no degree mass to draw from)"
      )
    }
    list(value = outcome_box$value, retries = local_retries)
  }

  use_parallel <- isTRUE(parallel) && n_samples > 1L
  if (use_parallel && .Platform$OS.type == "windows") {
    warning("rds_bootstrap: parallel = TRUE forks, which Windows does not ",
            "support; running serially.", call. = FALSE)
    use_parallel <- FALSE
  }
  if (use_parallel) {
    ncores <- suppressWarnings(as.integer(ncores)[1])
    if (is.na(ncores)) {
      ncores <- 1L
    }
    ncores <- max(1L, min(ncores, n_samples))
    use_parallel <- ncores > 1L
  }

  if (use_parallel) {
    # Forked workers each get their own RNG stream, so replicates cannot
    # match a serial run's, and only L'Ecuyer-CMRG makes the parallel run
    # itself reproducible. Neither warned about nor switched here: changing
    # RNGkind() would silently discard the seed the caller just set, and the
    # requirement is documented on the `parallel` argument instead.
    #
    # mclapply warns "all scheduled cores encountered errors in user code"
    # before returning the try-errors; that is re-raised as the underlying
    # condition immediately below, so muting the duplicate keeps warnings
    # from `fun` itself visible.
    raw <- withCallingHandlers(
      parallel::mclapply(seq_len(n_samples), run_replicate,
                         mc.cores = ncores),
      warning = function(w) {
        if (grepl("scheduled core", conditionMessage(w), fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
    failed <- vapply(raw, inherits, logical(1), "try-error")
    if (any(failed)) {
      condition <- attr(raw[[which(failed)[1]]], "condition")
      if (is.null(condition)) {
        stop("rds_bootstrap: a parallel replicate failed: ",
             as.character(raw[[which(failed)[1]]]), call. = FALSE)
      }
      stop(condition)
    }
  } else {
    raw <- lapply(seq_len(n_samples), run_replicate)
  }

  results <- lapply(raw, `[[`, "value")
  attr(results, "retries") <- sum(vapply(raw, `[[`, integer(1), "retries"))
  if (!is.null(recon_tab)) {
    # How often a replicate unit landed in a (group, degree) cell that was
    # never observed and had to fall back to the group-marginal pool. A high
    # rate means the bins or groups are too fine for the degree support.
    attr(results, "reconstruction_fallbacks") <- recon_fallbacks
  }
  results
}
