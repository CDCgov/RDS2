# Convergence and bottleneck plots (Gile, Johnston & Salganik 2015).
#
# Both are one idea seen two ways: recompute the estimate on growing prefixes
# of the sample and look at where it settles. Convergence pools the whole
# sample and asks whether it has stopped moving; bottleneck runs each seed
# separately and asks whether the seeds agree. Disagreement between seeds that
# persists is the diagnostic -- it says the chains are exploring different
# parts of the population and the sample has not mixed.
#
# Ported from RDS/R/estimate-plots.R:13-237, with four changes:
#
#   * TIME IS REQUIRED, not fallen back from. RDS uses recruitment time when
#     present and wave otherwise (:11-21). Those are different x axes -- wave
#     is topological depth, time is elapsed -- so the same call silently
#     produces two different plots depending on a column's presence.
#   * ONE OUTCOME PER CALL, returning one ggplot. RDS takes a character vector
#     of outcome variables and ends on do.call(grid.arrange, plots) (:148),
#     which draws immediately and returns something you cannot theme or save.
#     lapply() over outcomes is the caller's business.
#   * PREFIXES ARE EVENLY SPACED IN SAMPLE SIZE, not in time quantiles. The
#     x axis is "# of observations" either way, so evenly spaced prefixes are
#     what the axis actually says.
#   * No reshape2 (base reshaping) and no gridExtra.

# Estimate on growing prefixes of the time-ordered sample.
#
# Any prefix is a valid forest: the ordering puts every recruiter before its
# recruits, so a subject in the prefix has its recruiter in the prefix too.
# That is what makes this well defined at all.
.prefix_sweep <- function(outcome, id, recruiter_id, degree, time,
                          population_size, est_fun, n_eval_points = 25,
                          min_n = 25) {
  n <- length(id)
  ord <- .rds_order(time, .tree_wave(id, recruiter_id), id)
  ks <- unique(round(seq(min(min_n, n), n, length.out = n_eval_points)))
  ks <- ks[ks >= 3 & ks <= n]
  out <- list()
  n_failed <- 0L
  for (k in ks) {
    i <- ord[seq_len(k)]
    est <- try(est_fun(outcome[i], id[i], recruiter_id[i], degree[i],
                       time[i], population_size), silent = TRUE)
    if (inherits(est, "try-error") || !length(est) || anyNA(est)) {
      n_failed <- n_failed + 1L
      next
    }
    out[[length(out) + 1L]] <- data.frame(
      n = k,
      level = if (is.null(names(est))) "estimate" else names(est),
      value = as.numeric(est),
      stringsAsFactors = FALSE)
  }
  res <- if (length(out)) do.call(rbind, out) else
    data.frame(n = numeric(0), level = character(0), value = numeric(0))
  attr(res, "n_failed") <- n_failed
  res
}

# A two-level outcome produces two series that are mirror images, so faceting
# them draws the same information twice. Keep the second level -- the "1" of a
# 0/1 indicator -- and say which one in the axis label.
.drop_complement <- function(sweep) {
  levs <- unique(sweep$level)
  if (length(levs) != 2L) return(sweep)
  keep <- sweep[sweep$level == levs[2L], , drop = FALSE]
  attr(keep, "single_label") <- sprintf("Estimate (%s)", levs[2L])
  keep
}

# The estimator applied at each prefix. "hcg" refits the full model, which is
# what the plot is really about; "vh" is the inverse-degree limit, a few
# hundred times faster, for a first look at a large study.
.sweep_estimator <- function(est_fun) {
  if (is.function(est_fun)) return(est_fun)
  switch(match.arg(est_fun, c("hcg", "vh")),
    hcg = function(outcome, id, recruiter_id, degree, time, population_size) {
      suppressWarnings(suppressMessages(.rds_estimate_fit(
        outcome = outcome, id = id, recruiter_id = recruiter_id,
        degree = degree, time = time, population_size = population_size,
        weights = TRUE)))$estimate
    },
    vh = function(outcome, id, recruiter_id, degree, time, population_size) {
      po <- .prepare_outcome(outcome, groups = FALSE)
      w <- vh_weights(degree)
      w[po$mask] <- 0
      keep <- !po$mask
      if (po$is_continuous) {
        wtd_mean(outcome[keep], w[keep])
      } else {
        wtd_mean(droplevels(factor(outcome[keep])), w[keep])
      }
    })
}

# Shared argument resolution for both plots.
.sweep_args <- function(outcome, id, recruiter_id, degree, time, data, .m, .e) {
  list(
    outcome = .getvar(outcome, data, .e, "outcome"),
    id = .getvar(if (.m[["id"]]) NULL else id, data, .e, "id"),
    recruiter_id = .getvar(if (.m[["recruiter_id"]]) NULL else recruiter_id,
                           data, .e, "recruiter_id"),
    degree = .getvar(if (.m[["degree"]]) NULL else degree, data, .e, "degree"),
    # .optvar, not .getvar: absence must reach .check_time() so it can explain
    # why wave is not substituted, rather than being cut off by the generic
    # "was not supplied" message.
    time = .optvar(if (.m[["time"]]) NULL else time, data, .e, "time",
                   supplied = !.m[["time"]]))
}

.check_time <- function(time, fn) {
  if (is.null(time)) {
    stop(sprintf("%s() requires `time`. The x axis is elapsed recruitment, and falling back to wave would silently plot a different quantity -- topological depth -- against the same axis label. If the rows are already in recruitment order, say so with time = seq_along(id).",
                 fn), call. = FALSE)
  }
  invisible(TRUE)
}

#' Convergence plot
#'
#' Recomputes the estimate on growing prefixes of the sample and plots it
#' against the number of observations. An estimate still drifting at the right
#' edge has not converged, and the study is telling you the sample is too
#' small or the chains too short.
#'
#' @param outcome The trait of interest.
#' @param id,recruiter_id,degree,time Per-subject columns; resolved from
#'   same-named columns of `data` when not supplied. `time` is required --
#'   see Details.
#' @param data Optional data frame the variables are resolved against.
#' @param population_size Population size N, passed to the estimator.
#' @param est_fun `"hcg"` (default) refits the full model at each point;
#'   `"vh"` uses the inverse-degree limit, which is far faster on a large
#'   study. A function is also accepted, taking
#'   `(outcome, id, recruiter_id, degree, time, population_size)` and
#'   returning a named vector of estimates.
#' @param n_eval_points Number of prefixes to evaluate.
#' @return A `ggplot`.
#' @details
#' **`time` is required and not defaulted to wave.** RDS falls back to
#' recruitment wave when no time column is present, so the same call plots
#' elapsed recruitment or topological depth depending on the data, under one
#' axis label. Those are different quantities.
#'
#' The dashed line marks the full-sample estimate, so the question the plot
#' answers is how early the series reaches it and whether it stays.
#' @references Gile, Johnston & Salganik (2015), *Diagnostics for
#'   respondent-driven sampling*, JRSS-A 178(1).
#' @seealso [rds_bottleneck_plot()], which asks the same question per seed.
#' @examples
#' data(rdscascade5000)
#' rds_convergence_plot(factor(hiv), data = rdscascade5000,
#'                      population_size = 5000, est_fun = "vh")
#' @export
rds_convergence_plot <- function(outcome, id, recruiter_id, degree, time,
                                 data = NULL, population_size = NULL,
                                 est_fun = "hcg", n_eval_points = 25) {
  .e <- parent.frame()
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree), time = missing(time))
  a <- .sweep_args(substitute(outcome), substitute(id),
                   substitute(recruiter_id), substitute(degree),
                   substitute(time), data, .m, .e)
  .check_time(a$time, "rds_convergence_plot")
  .validate_tree(a$id, a$recruiter_id)

  sweep <- .prefix_sweep(a$outcome, a$id, a$recruiter_id, a$degree, a$time,
                         population_size, .sweep_estimator(est_fun),
                         n_eval_points)
  if (!nrow(sweep)) {
    stop("no prefix of the sample could be estimated; there is nothing to plot.",
         call. = FALSE)
  }
  sweep <- .drop_complement(sweep)
  final <- sweep[sweep$n == max(sweep$n), , drop = FALSE]

  p <- ggplot2::ggplot(sweep, ggplot2::aes(x = .data$n, y = .data$value)) +
    ggplot2::geom_hline(data = final,
                        ggplot2::aes(yintercept = .data$value),
                        linetype = 2, alpha = 0.5) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "# of observations",
                  y = attr(sweep, "single_label") %||% "Estimate",
                  title = "Convergence") +
    ggplot2::theme_bw()
  if (length(unique(sweep$level)) > 1) {
    p <- p + ggplot2::facet_wrap(~ .data$level, scales = "free_y")
  }
  p
}

#' Bottleneck plot
#'
#' Runs the convergence sweep separately within each seed's recruitment
#' chain. Seeds whose series settle on different values are the diagnostic:
#' the chains are exploring different parts of the population and the sample
#' has not mixed, whatever the pooled estimate looks like.
#'
#' @inheritParams rds_convergence_plot
#' @param min_chain Seeds with fewer than this many subjects are dropped;
#'   a three-person chain carries no information about convergence and its
#'   series is noise.
#' @return A `ggplot`.
#' @references Gile, Johnston & Salganik (2015), *Diagnostics for
#'   respondent-driven sampling*, JRSS-A 178(1).
#' @seealso [rds_convergence_plot()] for the pooled version.
#' @examples
#' data(rdscascade5000)
#' rds_bottleneck_plot(factor(hiv), data = rdscascade5000,
#'                     population_size = 5000, est_fun = "vh")
#' @export
rds_bottleneck_plot <- function(outcome, id, recruiter_id, degree, time,
                                data = NULL, population_size = NULL,
                                est_fun = "hcg", n_eval_points = 15,
                                min_chain = 25) {
  .e <- parent.frame()
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree), time = missing(time))
  a <- .sweep_args(substitute(outcome), substitute(id),
                   substitute(recruiter_id), substitute(degree),
                   substitute(time), data, .m, .e)
  .check_time(a$time, "rds_bottleneck_plot")
  .validate_tree(a$id, a$recruiter_id)

  fn <- .sweep_estimator(est_fun)
  seed_of <- .tree_seed_id(a$id, a$recruiter_id)
  seeds <- unique(seed_of)
  chunks <- list()
  dropped <- 0L
  for (s in seeds) {
    i <- which(seed_of == s)
    if (length(i) < min_chain) { dropped <- dropped + 1L; next }
    # Each chain has one seed, so N is apportioned to it in proportion to its
    # share of the sample; otherwise every chain would be estimated as though
    # it alone sampled the whole population.
    n_s <- if (is.null(population_size)) NULL else
      population_size * length(i) / length(a$id)
    sw <- .prefix_sweep(a$outcome[i], a$id[i], a$recruiter_id[i],
                        a$degree[i], a$time[i], n_s, fn, n_eval_points,
                        min_n = min(min_chain, length(i)))
    if (nrow(sw)) {
      sw$seed <- as.character(s)
      chunks[[length(chunks) + 1L]] <- sw
    }
  }
  if (!length(chunks)) {
    stop(sprintf("no chain has at least %d subjects, so there is nothing to compare. Lower `min_chain`, or use rds_convergence_plot() on the pooled sample.",
                 min_chain), call. = FALSE)
  }
  res <- .drop_complement(do.call(rbind, chunks))
  if (dropped) {
    message(sprintf("%d seed(s) dropped: fewer than %d subjects in the chain.",
                    dropped, min_chain))
  }

  p <- ggplot2::ggplot(res, ggplot2::aes(x = .data$n, y = .data$value,
                                         colour = .data$seed)) +
    ggplot2::geom_line() +
    ggplot2::labs(x = "# of observations",
                  y = attr(res, "single_label") %||% "Estimate",
                  colour = "Seed",
                  title = "Bottleneck: estimates within each seed's chain") +
    ggplot2::theme_bw()
  if (length(unique(res$level)) > 1) {
    p <- p + ggplot2::facet_wrap(~ .data$level, scales = "free_y")
  }
  p
}

# --- plot.rds_fit -----------------------------------------------------------

#' Diagnostic panels for a fitted model
#'
#' Four views of the recruitment process: how the sample accumulated by wave,
#' whether network size drifts with depth, how productive recruiters were, and
#' how evenly the seeds contributed.
#'
#' @param x A fit from [hcg()] or `rds_estimate()$fit`.
#' @param ... Unused.
#' @return A `ggplot` with four panels.
#' @details
#' What to look for. **Network size by wave** drifting downward is the usual
#' signature of a sample working its way out of a high-degree core, and it is
#' what the successive-sampling correction exists to handle. **Chain size by
#' seed** dominated by one or two seeds means the effective sample size is far
#' below the nominal one, whatever the design effect says.
#' @examples
#' data(rdscascade5000)
#' fit <- rds_estimate(factor(hiv), data = rdscascade5000,
#'                     population_size = 5000)$fit
#' plot(fit)
#' @export
plot.rds_fit <- function(x, ...) {
  d <- x$data
  if (is.null(d)) stop("this fit carries no `data` to plot.", call. = FALSE)
  wave <- .tree_wave(d$id, d$recruiter_id)
  n_rec <- .tree_n_recruits(d$id, d$recruiter_id)
  seed <- .tree_seed_id(d$id, d$recruiter_id)

  by_wave <- function(v, fn) vapply(split(v, wave), fn, numeric(1))
  waves <- as.numeric(names(split(wave, wave)))
  chain <- sort(table(seed), decreasing = TRUE)

  panel <- function(lab, xx, yy) data.frame(panel = lab, x = xx, y = yy)
  dat <- rbind(
    panel("Subjects recruited, by wave", waves, as.numeric(table(wave))),
    panel("Mean network size, by wave", waves, by_wave(d$degree, mean)),
    panel("Mean recruits per subject, by wave", waves, by_wave(n_rec, mean)),
    panel("Chain size, by seed (largest first)", seq_along(chain),
          as.numeric(chain)))
  dat$panel <- factor(dat$panel, levels = unique(dat$panel))

  ggplot2::ggplot(dat, ggplot2::aes(x = .data$x, y = .data$y)) +
    ggplot2::geom_col(fill = "grey35") +
    ggplot2::facet_wrap(~ .data$panel, scales = "free") +
    ggplot2::labs(x = NULL, y = NULL,
                  title = sprintf("Recruitment diagnostics: n = %d, %d seeds, %d waves",
                                  nrow(d), length(chain), max(wave))) +
    ggplot2::theme_bw()
}
