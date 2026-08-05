# HCG replicate generator (low-level port of RDS::HCG.bootstrap).
#
# This is the GENERATOR half of the two-layer bootstrap. It draws replicate
# samples from a fitted HCG and applies `fun` to each; it has no opinion about
# what `fun` computes, forms no interval, and reports no standard error. The
# ESTIMATOR half is rds_bootstrap() (R/rds-bootstrap.R), which knows what the
# point estimate was and how to recompute it.
#
# The split is not cosmetic. Phase 2 established by measurement that the
# generator and the estimator are different objects chosen separately: an HCG
# generator can drive an SS estimator, and the one thing that produced a
# correctly centred interval was `fun` recomputing THE SAME estimator the point
# estimate used. A single fused function would have to guess that pairing.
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

# The identification refusals, extracted so BOTH generators run the identical
# check on the identical quantities. lb_bootstrap() must refuse exactly what
# rds_bootstrap() refuses (LB_MIGRATION_PLAN.md section 3), and the only way
# to guarantee that is ONE implementation -- a second copy of these two
# conditions would drift the moment either is touched (AI_LESSONS section 4).
#
# `caller` names the function in the message so the user is told where the
# refusal came from; the CONDITIONS and the classifications are identical.
.check_identified <- function(group_index, n_groups, group_levels,
                              recruiter_index, recruit_rows,
                              caller = "hcg_replicates") {
  sampled_count <- tabulate(group_index, n_groups)
  if (n_groups < 2L || !length(recruit_rows)) return(invisible(NULL))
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
      caller, ": group(s) ",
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
      caller, ": group(s) ",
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
  invisible(NULL)
}

# The same refusals, derived from a fit rather than from the engine's already
# computed indices. This is what lb_bootstrap() runs on the OBSERVED fit: the
# coloured world it then builds is exempt (kernel (M3) is constructed, not
# estimated, and its cross-colour mass is positive by construction), but the
# fit the user handed in is not.
.check_fit_identified <- function(fit, caller) {
  d <- fit$data
  outcome <- as.factor(d$outcome)
  group_levels <- levels(outcome)
  group_index <- as.integer(outcome)
  n_groups <- length(group_levels)
  recruiter_index <- match(d$recruiter_id, d$id)
  seed_rows <- which(!(d$recruiter_id %in% d$id))
  recruit_rows <- if (length(seed_rows)) seq_len(nrow(d))[-seed_rows] else
    seq_len(nrow(d))
  .check_identified(group_index, n_groups, group_levels, recruiter_index,
                    recruit_rows, caller = caller)
}

#' Draw replicate samples from a fitted HCG
#'
#' Resamples (outcome, degree) along the fixed observed recruitment tree
#' under the fitted homophily configuration graph model, and applies `fun`
#' to each replicate.
#'
#' This is the low-level generator. For a standard error and a confidence
#' interval on an estimate, use [rds_bootstrap()], which drives this and knows
#' how to recompute the estimator on each replicate.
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
#' \strong{Reproducibility.} `set.seed()` is all you need, and the answer
#' does not depend on `parallel` or on `ncores`. Each replicate is drawn
#' from its own seed, and those seeds are themselves drawn in the parent
#' process from whatever generator is active before any replicate runs, so a
#' forked worker reproduces exactly what a serial run would have produced in
#' that slot. Nothing about the session's RNG is changed: the generator kind
#' is untouched, and `.Random.seed` is left where drawing the seeds put it,
#' identically in both modes.
#'
#' @param fit A fitted model: an `rds_fit` from [hcg()], [hcg_exact()] or
#'   `rds_estimate()$fit`. Everything the bootstrap needs comes from here --
#'   the transition matrix, the prevalences, the per-group degree tables, the
#'   recruitment tree, the population size and the estimator branch. A
#'   hand-built fit works if it carries `theta`, `y_hat`, `weights`, and a
#'   `data` frame with `id`, `recruiter_id`, `degree` and `outcome` in
#'   recruitment order.
#' @param n_samples Number of bootstrap replicates.
#' @param fun Applied to each replicate; its values are what is returned.
#'   The replicate is a data frame with `id`, `recruiter_id`, `degree` and
#'   `outcome`. Note that `fun` must recompute *the same estimator* that was
#'   computed on the data -- an unweighted summary of a replicate estimates
#'   the unweighted sample quantity, not the weighted one.
#' @param parallel Fork the replicates across processes.
#' @param ncores Number of processes when `parallel = TRUE`.
#' @param seed_redraw How replicate seed slots are filled when the fit
#'   carries seed weights (ignored otherwise). `"tilted"` (default): a
#'   calibrated resample of the observed seed `(group, degree, weight)`
#'   tuples, drawn with exponentially tilted probabilities that pin the
#'   resampled weighted tally at the fit -- centered like the parametric
#'   redraw, while preserving the observed weight-group dependence
#'   (see `SEED_BOOTSTRAP.md`). `"srs"`: the parametric redraw -- each
#'   slot's group drawn iid from `y_hat`, its degree a person draw from
#'   the group's fitted table, its design weight frozen at the slot's
#'   observed value. `"tilted"` falls back to `"srs"`, with a message and
#'   the reason recorded on the result, when the smallest fitted group
#'   holds fewer than 5 seeds or the tilt is infeasible (`y_hat` at or
#'   outside the hull of the seed tuples, or the solve fails). Replicates
#'   carry the drawn weights in their `seed_weights` column; under
#'   `"srs"` that column equals the observed slot weights.
#' @param ... Internal and testing options, validated against a known set:
#'   `engine` (`"cpp"`/`"r"`), `seed_groups`, `seed_depletion`,
#'   `max_retries`, `allow_unidentified`, `rng`. `engine = "r"` selects the R
#'   reference implementation of the compiled draw. `rng = "stream"` draws
#'   every replicate from one continuous stream instead of from a
#'   per-replicate seed, so results stop matching between `parallel = TRUE`
#'   and `FALSE`.
#' @return List of length `n_samples` holding `fun`'s value for each
#'   replicate, with attributes `retries`, -- when the fit records its
#'   pre-recoding outcome -- `reconstruction_fallbacks`, and -- when the
#'   fit carries seed weights -- `seed_redraw` (the scheme that actually
#'   ran) plus `seed_redraw_reason` when `"tilted"` fell back to `"srs"`.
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
#' fit <- rds_estimate(todiseased, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#'
#' # Replicates carry raw values, not the two bins the model was fitted on.
#' rep1 <- hcg_replicates(fit, n_samples = 1, fun = identity)[[1]]
#' range(rep1$outcome)
#'
#' # `fun` must recompute the estimator: this is the bootstrap distribution of
#' # the UNWEIGHTED replicate mean, which centres on the unweighted sample
#' # mean -- not on the weighted estimate rds_estimate() reports.
#' reps <- hcg_replicates(fit, n_samples = 20, fun = function(b) mean(b$outcome))
#' c(bootstrap = mean(unlist(reps)), sample = mean(rdsmadrona$todiseased))
#' @export
hcg_replicates <- function(fit,
                          n_samples,
                          fun = identity,
                          parallel = FALSE,
                          ncores = parallel::detectCores(),
                          seed_redraw = c("tilted", "srs"),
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
  # `theta`, `y_hat`, `weights`, and a `data` frame carrying `id`,
  # `recruiter_id`, `degree` and `outcome` in recruitment order. Add
  # `outcome_original` to that frame and replicates get pre-recoding values
  # back (see R/reconstruct.R).
  fd <- fit$data
  if (is.null(fd)) {
    stop("hcg_replicates(): `fit` carries no `data`. Fits from hcg(), hcg_exact() and rds_estimate() always do; a hand-built fit needs a `data` frame with id, recruiter_id, degree and outcome, in recruitment order.",
         call. = FALSE)
  }
  need <- c("id", "recruiter_id", "degree", "outcome")
  miss <- setdiff(need, names(fd))
  if (length(miss)) {
    stop(sprintf("hcg_replicates(): fit$data is missing %s.",
                 paste0("`", miss, "`", collapse = ", ")), call. = FALSE)
  }
  outcome <- fd$outcome
  subject_id <- fd$id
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
    stop("hcg_replicates(): the fit carries no population size and is not a small-fraction fit.",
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
                       "max_retries", "allow_unidentified", "rng"),
              "hcg_replicates")
  engine <- match.arg(.dot(.dots, "engine", "cpp"), c("cpp", "r"))
  seed_groups <- match.arg(.dot(.dots, "seed_groups", "observed"),
                           c("observed", "yhat"))
  seed_depletion <- .dot(.dots, "seed_depletion", TRUE)
  max_retries <- .dot(.dots, "max_retries", 10L)
  allow_unidentified <- .dot(.dots, "allow_unidentified", FALSE)
  # "per_replicate" (default) makes the result independent of `parallel` and
  # `ncores`; "stream" reverts to one continuous RNG stream, which the
  # RDS::HCG.bootstrap bit-identity cross-check needs and nothing else does.
  rng <- match.arg(.dot(.dots, "rng", "per_replicate"),
                   c("per_replicate", "stream"))

  # The bootstrap walks the observed tree, and both engines require each
  # recruiter to appear before their recruits (src/hcg_boot_draw.cpp:11-12).
  # Only the topological invariant matters here -- unlike hcg_exact(), nothing
  # in the resampling depends on the temporal sequence -- so no `time` is
  # required, but the order is still checked rather than assumed.
  if (!.parent_precedes(subject_id, recruiter_id)) {
    p <- .parent_index(subject_id, recruiter_id)
    bad <- which(!is.na(p) & p >= seq_along(subject_id))
    stop(sprintf("hcg_replicates(): %d subject(s) appear before their recruiter (row%s %s). The bootstrap resamples along the observed tree, so recruiters must precede their recruits. Sort by order(time, wave, id), or use rds_estimate() and bootstrap its fit.",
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

  # Design-weighted seeds: the seeds are asserted to be random draws from
  # the population, so the bootstrap must redraw them, and `seed_redraw`
  # picks how (full account: SEED_BOOTSTRAP.md).
  #
  # "srs" -- the PARAMETRIC redraw (SEED_WEIGHTS.md section 6.2): each
  # slot's group iid from y_hat, its degree from the group's fitted
  # population degree table (a PERSON draw, proportional to counts), its
  # design weight frozen at the slot's observed w. Centers every replicate
  # component at the fit, which quantile intervals need -- but freezing
  # the weights severs the weight-group dependence, which swaps the
  # seed-channel variance mixing under weight-group correlation
  # (SEED_BOOTSTRAP.md section 3).
  #
  # "tilted" (default; ruling 2026-08-04) -- a calibrated resample of the
  # OBSERVED seed tuples under exponentially tilted probabilities that pin
  # the resampled weighted tally at the fit: centered like "srs" AND
  # preserving the weight-group dependence. It is NOT the plain resample
  # that was implemented first and rejected by measurement -- that one
  # reproduced the SD (calibration 0.99-1.02) but injected the seed
  # information twice, once through the fitted theta that generates the
  # tree and once through the resample's center, randomly shifting the
  # bootstrap center off y_hat by ~0.5 SD (percentile coverage 0.86-0.92;
  # studies/random_seed/bootstrap, and the recreation in
  # studies/random_seed/bootstrap/exploratory). The tilt removes exactly
  # that center chase; measured indistinguishable from "srs" on every
  # centering metric. Falls back to "srs" (recorded, announced) when any
  # fitted group holds fewer than 5 seeds or the tilt is infeasible.
  #
  # Either way the replicate's seed weights ride on it as a
  # `seed_weights` column (NA off seeds) so `fun` can refit the seeded
  # estimator: the drawn tuples' weights under "tilted", the frozen slot
  # weights under "srs". seed_weights = NULL preserves the
  # conditional-on-seeds bootstrap (and every bit-identity contract)
  # exactly -- the correct mode when the fit treated seeds as fixed.
  seed_parametric <- !is.null(seed_weights)
  seed_redraw <- match.arg(seed_redraw)
  seed_redraw_reason <- NULL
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
    # The tilted resample needs its probabilities up front; they depend only
    # on the observed tuples and y_hat, never on the replicate. Every
    # failure mode falls back to the srs redraw -- RECORDED on the result
    # and announced once, never silent (the channel_source principle).
    p_tilt <- NULL
    if (identical(seed_redraw, "tilted")) {
      tilt <- .seed_tilt(group_index[seed_rows], seed_slot_w,
                         as.numeric(fit$y_hat), n_groups)
      if (is.null(tilt$fail)) {
        p_tilt <- tilt$p
      } else {
        seed_redraw <- "srs"
        seed_redraw_reason <- tilt$fail
        message("hcg_replicates: seed redraw falling back to \"srs\": ",
                tilt$fail)
      }
    }
  }

  # Refuse to manufacture uncertainty that the data cannot support. The
  # checks are recomputed here (not trusted from the fit's provenance)
  # because `fit` may come from anywhere.
  if (!allow_unidentified) {
    .check_identified(group_index, n_groups, group_levels, recruiter_index,
                      recruit_rows, caller = "hcg_replicates")
    #impossible <- y_hat * population_size < sampled_count - 1e-6
    #if (any(impossible)) {
    #  stop(
    #    "hcg_replicates: the fit implies fewer members of group(s) ",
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

  # Seed redraw for one replicate, per the active scheme.
  #
  # "srs" (the parametric redraw): groups iid from y_hat, degrees a PERSON
  # draw from the group's fitted degree table (counts, not counts * value),
  # size-biased observed-pool fallback for a drawn group with no table
  # mass, slot weights frozen at the observed w.
  #
  # "tilted": slots drawn with replacement from the OBSERVED seed tuples
  # (group, degree, weight) -- the tuple rides intact, so the weight-group
  # dependence the seed-channel variance lives on is preserved -- with the
  # tilted probabilities computed above, which pin the resampled weighted
  # tally at the fit. Centered like the srs redraw (this is NOT the
  # rejected uniform/w-weighted resample, whose center chased the realized
  # seeds); derivations, measurements and the fallback ruling are in
  # SEED_BOOTSTRAP.md.
  #
  # Both schemes consume RNG only inside their own branch, so
  # seed_redraw = "srs" reproduces the historical draws bit for bit.
  # All four declarations resolve here, through the one channel (seed-channel.R).
  # `seed_scheme` is "fixed" for an undeclared or conditional fit, in which
  # case the drawer consumes no RNG and every pre-channel bit-identity
  # contract holds unchanged.
  seed_scheme <- .seed_scheme(fit$seed_design_declared, seed_parametric,
                              seed_redraw)
  seed_redrawn <- !identical(seed_scheme, "fixed")
  if (seed_redrawn && seed_groups != "observed") {
    # `seed_groups = "yhat"` models the seed groups instead of taking them
    # from the sample; a redraw scheme replaces that model outright. Silently
    # letting the redraw win would make the argument a no-op, so refuse --
    # the same refusal the parametric path already makes.
    stop("seed_design = \"", seed_scheme, "\" redraws the seed rows, which ",
         "replaces the seed-group model; use seed_groups = \"observed\" ",
         "(the default)", call. = FALSE)
  }
  seed_slot_group <- group_index[seed_rows]
  seed_slot_degree <- degree[seed_rows]
  draw_seed_slots <- .seed_channel(
    seed_scheme,
    seed_slot_group = seed_slot_group,
    seed_slot_degree = seed_slot_degree,
    seed_slot_w = if (seed_parametric) seed_slot_w else NULL,
    p_tilt = if (seed_parametric) p_tilt else NULL,
    n_groups = n_groups, y_hat = y_hat,
    degree_tables = degree_tables, observed_pool = observed_pool)

  draw_replicate <- function() {
    running_count <- lapply(degree_tables, `[[`, "count")
    sampled_edge_ends <- numeric(n_groups)
    boot_group <- integer(n)
    boot_degree <- numeric(n)

    # TODO(remove-rds-compat): the "yhat" branch exists only for
    # cross-validation against RDS::HCG.bootstrap; drop it (and T21/T22)
    # when that contract is retired.
    drawn_seed_w <- NULL
    if (seed_redrawn) {
      drawn_seeds <- draw_seed_slots()
      boot_group[seed_rows] <- drawn_seeds$group
      boot_degree[seed_rows] <- drawn_seeds$degree
      drawn_seed_w <- drawn_seeds$w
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
      # The replicate carries the weights of the seeds it actually holds:
      # the drawn tuples' weights under "tilted", the frozen slot weights
      # (identically) under "srs". The refit reads this column.
      sw_full <- rep(NA_real_, n)
      sw_full[seed_rows] <- drawn_seed_w
      replicate_frame$seed_weights <- sw_full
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
      drawn_seed_w <- NULL
      if (seed_redrawn) {
        # The seed draw uses R's sample.int, the tree draw R's unif_rand
        # stream inside C++; both consume the same RNG sequentially, so
        # set.seed reproduces replicates as before. Under "convenience" the
        # drawn degree is a resampled OBSERVED seed degree, so handing it to
        # the engine as a fixed degree is exactly right -- the engine only
        # draws a degree itself where none was supplied.
        drawn_seeds <- draw_seed_slots()
        seed_fixed_group[seed_rows] <- drawn_seeds$group
        seed_fixed_degree[seed_rows] <- drawn_seeds$degree
        drawn_seed_w <- drawn_seeds$w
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
        sw_full <- rep(NA_real_, n)
        sw_full[seed_rows] <- drawn_seed_w
        columns$seed_weights <- sw_full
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
    # Replicate j is drawn from ITS OWN seed, fixed before any replicate ran
    # (see below). That is what makes the result independent of `parallel` and
    # of `ncores`: a forked worker handed slot j reproduces exactly what a
    # serial run would have produced in slot j, because the only RNG state
    # either one starts from is replicate_seeds[j].
    if (!is.null(replicate_seeds)) set.seed(replicate_seeds[j])
    outcome_box <- NULL
    last_error <- NULL
    local_retries <- 0L
    # Reconstruction fallbacks are counted per replicate and summed by the
    # caller rather than accumulated in the enclosing frame. A forked worker's
    # `<<-` writes to its own copy and never reaches the parent, so accumulating
    # would silently report zero for every parallel run.
    recon_before <- recon_fallbacks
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
        "hcg_replicates: replicate failed after ", max_retries,
        " attempts (a reachable group has no degree mass to draw from)"
      )
    }
    list(value = outcome_box$value, retries = local_retries,
         recon = recon_fallbacks - recon_before)
  }

  # Per-replicate seeds, drawn ONCE in the parent from whatever generator is
  # active. Three properties follow, and all three are the point:
  #
  #   * serial and parallel runs agree bit-for-bit, and neither depends on
  #     `ncores` -- the seed is a property of the replicate's INDEX, not of
  #     which worker happened to pick it up;
  #   * the caller's own set.seed() is what determines everything, so nothing
  #     here calls RNGkind() and no generator is imposed on the session;
  #   * the RNG is left in exactly the same state either way. Forked workers
  #     never write back to the parent, so the serial path restores the state
  #     drawing the seeds left it in rather than the state the last replicate
  #     happened to end on.
  #
  # sample.int() initialises .Random.seed if the session has not drawn yet,
  # so capturing the state AFTER it is safe with no prior RNG use.
  replicate_seeds <- NULL
  rng_state <- NULL
  if (rng == "per_replicate") {
    replicate_seeds <- sample.int(.Machine$integer.max, n_samples,
                                  replace = TRUE)
    rng_state <- get(".Random.seed", envir = globalenv())
  }

  use_parallel <- isTRUE(parallel) && n_samples > 1L
  if (use_parallel && .Platform$OS.type == "windows") {
    warning("hcg_replicates: parallel = TRUE forks, which Windows does not ",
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
    # Forked workers inherit the parent's RNG state and never write back, so
    # without the per-replicate seeds above every worker would draw the same
    # stream. With them, the inherited state is irrelevant: run_replicate()
    # seeds itself first thing.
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
        stop("hcg_replicates: a parallel replicate failed: ",
             as.character(raw[[which(failed)[1]]]), call. = FALSE)
      }
      stop(condition)
    }
  } else {
    raw <- lapply(seq_len(n_samples), run_replicate)
    # The serial path advanced the global stream; the parallel one could not.
    # Put it back where drawing the seeds left it so the two are
    # indistinguishable to whatever the caller does next.
    if (!is.null(rng_state)) assign(".Random.seed", rng_state, envir = globalenv())
  }

  results <- lapply(raw, `[[`, "value")
  attr(results, "retries") <- sum(vapply(raw, `[[`, integer(1), "retries"))
  if (seed_parametric) {
    # Which seed-redraw scheme actually ran (the requested one, or the srs
    # fallback), so no caller has to infer it from replicate contents.
    attr(results, "seed_redraw") <- seed_redraw
    if (!is.null(seed_redraw_reason)) {
      attr(results, "seed_redraw_reason") <- seed_redraw_reason
    }
  }
  if (!is.null(recon_tab)) {
    # How often a replicate unit landed in a (group, degree) cell that was
    # never observed and had to fall back to the group-marginal pool. A high
    # rate means the bins or groups are too fine for the degree support.
    attr(results, "reconstruction_fallbacks") <-
      sum(vapply(raw, `[[`, integer(1), "recon"))
  }
  results
}

# Exponential tilt of the observed seed tuples (SEED_BOOTSTRAP.md section 4):
# probabilities p_s over the seed slots such that the resampled weighted
# tally share is pinned at the fit, E_p[w 1[G = g]] = y_hat_g E_p[w] for
# every fitted group. Solved through the strictly convex dual: theta
# minimizes log(sum_s exp(theta' u_s)) with u_s = w_s (e_{G_s} -
# y_hat)_{1..K-1}, whose gradient at the minimum IS the calibration
# (Hall & Presnell 1999; the empirical-likelihood exponential-tilting
# dual). Damped Newton with backtracking; every failure mode returns a
# reason instead of a result, and the caller falls back to the srs
# redraw -- recorded on the result, never silent.
#
# THE 5-SEED FLOOR IS A RULING (author, 2026-08-04), not a measurement:
# below it the tilt is often still computable but rests on too few atoms
# per group to be trusted, and the srs redraw's certified centering is the
# safer arm. A group with NO seeds (fitted mass, empty slot support) fails
# this floor too, which is the support limit of any observed-tuple
# resample. Revisit against the S = 500 gate study (SEED_BOOTSTRAP.md
# section 7).
#
# The tilt is invariant to the weights' scale (u is linear in w, and
# rescaling w rescales theta inversely, leaving p unchanged), so weights
# are normalized to mean 1 and the gradient tolerance is absolute on that
# scale. 1e-8 pins the tally to far below any statistical resolution;
# Newton's quadratic convergence reaches it in a handful of iterations
# from theta = 0 whenever y_hat is interior to the tuple hull.
.seed_tilt <- function(group, w, y_hat, n_groups, min_group_seeds = 5L,
                       tol = 1e-8, max_iterations = 100L) {
  counts <- tabulate(group, nbins = n_groups)
  if (min(counts) < min_group_seeds) {
    return(list(fail = sprintf(
      "the smallest fitted group holds %d seed(s); the tilted resample needs at least %d in every group",
      min(counts), min_group_seeds)))
  }
  w <- w / mean(w)
  E <- diag(n_groups)[group, -n_groups, drop = FALSE]
  u <- w * sweep(E, 2, y_hat[-n_groups])
  logZ <- function(th) {
    s <- drop(u %*% th)
    mx <- max(s)
    mx + log(sum(exp(s - mx)))
  }
  theta <- numeric(n_groups - 1L)
  f <- logZ(theta)
  for (it in seq_len(max_iterations)) {
    s <- drop(u %*% theta)
    s <- s - max(s)
    p <- exp(s)
    p <- p / sum(p)
    g <- drop(crossprod(u, p))
    if (sqrt(sum(g * g)) <= tol) {
      return(list(p = p, theta = theta, iterations = it))
    }
    H <- crossprod(u, p * u) - tcrossprod(g)
    step <- tryCatch(solve(H, g), error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) {
      return(list(fail = paste0(
        "the tilt's Newton system is singular; y_hat sits at or outside ",
        "the hull of the observed seed tuples")))
    }
    lambda <- 1
    repeat {
      cand <- theta - lambda * step
      fc <- logZ(cand)
      if (fc <= f + 1e-11) break
      lambda <- lambda / 2
      if (lambda < 1e-8) {
        return(list(fail = paste0(
          "the tilt's line search stalled; y_hat sits at or outside the ",
          "hull of the observed seed tuples")))
      }
    }
    theta <- cand
    f <- fc
  }
  list(fail = sprintf("the tilt did not converge in %d Newton iterations",
                      max_iterations))
}
