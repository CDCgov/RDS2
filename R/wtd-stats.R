# Weighted statistics.
#
# Ported from RDS/R/wtd.stats.R, which is itself a vendored, Hmisc-free
# rewrite. Exported here rather than kept internal (RDS keeps them internal):
# summary.rds_fit reports a weighted SD, and making users install Hmisc or
# survey to reproduce a number this package printed would be poor form.
#
# All of these drop pairs where either the value or the weight is missing.

.wtd_prep <- function(x, weights) {
  if (is.null(weights)) weights <- rep(1, length(x))
  if (length(weights) != length(x)) {
    stop(sprintf("x and weights have different lengths (%d vs %d)",
                 length(x), length(weights)), call. = FALSE)
  }
  ok <- !is.na(x) & !is.na(weights) & weights > 0
  list(x = x[ok], w = weights[ok])
}

#' Weighted mean
#'
#' The Hajek (ratio) estimator `sum(w x) / sum(w)`.
#'
#' @param x Numeric values, or a factor (in which case weighted proportions
#'   are returned).
#' @param weights Weights; `NULL` means equal weights.
#' @return A scalar, or for a factor a named vector of proportions.
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' wtd_mean(rdsmadrona$todiseased, weights(fit))
#' @export
wtd_mean <- function(x, weights = NULL) {
  if (is.factor(x) || is.character(x)) {
    f <- factor(x)
    if (is.null(weights)) weights <- rep(1, length(f))
    ok <- !is.na(f) & !is.na(weights)
    tot <- tapply(weights[ok], f[ok], sum)
    tot[is.na(tot)] <- 0
    # as.numeric() strips tapply's 1-d array dim. Without it the result is an
    # array rather than a plain named vector, which prints identically but
    # propagates a `dim` through every downstream arithmetic -- the bootstrap's
    # `estimate - 1.96 * se` would come back as a 1-d array and stop matching
    # the interval matrix it is compared against.
    return(stats::setNames(as.numeric(tot) / sum(tot), names(tot)))
  }
  p <- .wtd_prep(x, weights)
  if (!length(p$x)) return(NA_real_)
  sum(p$x * p$w) / sum(p$w)
}

#' Weighted variance and standard deviation
#'
#' Uses the reliability (frequency-free) correction
#' `sum(w (x - mu)^2) / (sum(w) - sum(w^2)/sum(w))`, which reduces to the
#' usual `n - 1` denominator when the weights are equal.
#'
#' @inheritParams wtd_mean
#' @return A scalar.
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' wtd_sd(rdsmadrona$todiseased, weights(fit))
#' @export
wtd_var <- function(x, weights = NULL) {
  p <- .wtd_prep(x, weights)
  if (length(p$x) < 2) return(NA_real_)
  sw <- sum(p$w)
  mu <- sum(p$x * p$w) / sw
  denom <- sw - sum(p$w^2) / sw
  if (denom <= 0) return(NA_real_)
  sum(p$w * (p$x - mu)^2) / denom
}

#' @rdname wtd_var
#' @export
wtd_sd <- function(x, weights = NULL) sqrt(wtd_var(x, weights))

#' Weighted quantiles
#'
#' Linear interpolation on the normalised weighted empirical CDF, evaluated at
#' the midpoint of each observation's weight interval. Scale-invariant in the
#' weights, and reduces to `type = 7` behaviour under equal weights closely
#' enough for reporting.
#'
#' @inheritParams wtd_mean
#' @param probs Probabilities in `[0, 1]`.
#' @return Named numeric vector.
#' @examples
#' data(rdsmadrona)
#' fit <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)$fit
#' wtd_quantile(rdsmadrona$todiseased, weights(fit))
#' @export
wtd_quantile <- function(x, weights = NULL, probs = c(0, 0.25, 0.5, 0.75, 1)) {
  p <- .wtd_prep(x, weights)
  if (!length(p$x)) return(stats::setNames(rep(NA_real_, length(probs)),
                                           paste0(probs * 100, "%")))
  if (length(p$x) == 1L) {
    return(stats::setNames(rep(p$x, length(probs)), paste0(probs * 100, "%")))
  }
  o <- order(p$x)
  xs <- p$x[o]; ws <- p$w[o]
  cw <- cumsum(ws)
  # midpoint of each weight interval, normalised
  pos <- (cw - 0.5 * ws) / sum(ws)
  out <- stats::approx(pos, xs, xout = probs, rule = 2, ties = "ordered")$y
  stats::setNames(out, paste0(probs * 100, "%"))
}

#' @rdname wtd_quantile
#' @export
wtd_median <- function(x, weights = NULL) {
  unname(wtd_quantile(x, weights, probs = 0.5))
}
