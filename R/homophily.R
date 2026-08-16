# Homophily and differential activity: the two ways an RDS sample departs from
# a simple random one, and the two things a reader wants named separately.
#
# HOMOPHILY is who recruits whom. It slows the chain's mixing, inflates the
# variance, and leaves the expected estimate alone.
# DIFFERENTIAL ACTIVITY is who has more ties. It biases the unweighted
# estimate, and is what the weights exist to undo.
#
# Both take respondent columns and fit internally, with the same
# method = "observed" / model-based split, so a reader compares like with like.
# Homophily has no method = "ss" because an SS fit carries no mixing matrix.
# Both also accept a `fit` to read instead, since asking for a diagnostic on an
# estimate you already hold should not cost a second fit.
#
# On the headline statistic: RDS reports observed/expected on the diagonal
# (homophily.R:237-238), which is unbounded above and whose scale depends on
# the marginals, so "1.4" means different things for different variables and
# for different numbers of groups. The assortativity coefficient is reported
# first instead -- bounded above by 1, exactly 0 at random mixing, comparable
# across variables. RDS's ratio is still returned, for continuity.
#
# Population homophily (RDS/R/homophily.R:242-328) stays unported. Without
# to.group0/to.group1 columns it imputes cross-group degree from the tree and
# gives weight 0 to everyone who recruited nobody (:266) -- most of a typical
# sample.

#' Recruitment homophily
#'
#' How much more often recruitment stays within a group than chance would
#' give. Three statistics from one mixing table.
#'
#' @param outcome The grouping variable.
#' @param id,recruiter_id The recruitment tree. Resolved from same-named
#'   columns of `data` when not supplied.
#' @param degree,time Network size and recruitment time. Required for
#'   `method = "hcg"`, ignored otherwise. `time` is needed whenever the
#'   finite-population estimator will run, which refuses to substitute wave
#'   for it.
#' @param data Optional data frame the variables are resolved against.
#' @param method Which mixing table to read. `"observed"` (default) is the
#'   recruiter-by-recruit crosstab of the sample; `"hcg"` is the fitted
#'   population flow. See Details -- they answer different questions.
#' @param population_size Population size N, passed to the fit under
#'   `method = "hcg"`.
#' @param fit Optional fit to read instead of refitting -- either an
#'   `rds_estimate` or the `hcg` fit inside one, so both
#'   `rds_homophily(fit = est)` and `rds_homophily(fit = est$fit)` work. When
#'   given, the column arguments are not needed and are ignored.
#' @param ... Passed to the fitting function.
#' @return An `rds_homophily` object with `assortativity`, `coleman` (per
#'   group), `ratio`, `lambda2`, `deff_lower`, the mixing table used, and
#'   `method`. `as.data.frame()` returns one row per group carrying every
#'   printed statistic.
#' @details
#' **`assortativity`** is Newman's *r*, on a mixing table `P` with row shares
#' `a` and column shares `b`:
#' \deqn{r = \frac{\sum_k P_{kk} - \sum_k a_k b_k}{1 - \sum_k a_k b_k}}
#' It is 0 at random mixing, 1 when recruitment never crosses groups, and
#' negative when it crosses more often than chance. Because it is normalised
#' by the marginals it is comparable across variables with different numbers
#' of groups.
#'
#' **`coleman`** is the per-group index
#' \eqn{H_k = (P_{k|k} - b_k)/(1 - b_k)}, where \eqn{P_{k|k}} is the chance a
#' recruiter in group *k* recruits into *k*. Same scale as *r*, but it says
#' which groups are doing the clustering rather than summarising over them.
#'
#' **`ratio`** is the observed-over-expected diagonal, \eqn{\sum_k P_{kk}}
#' divided by \eqn{\sum_k a_k b_k}. It is the statistic `RDS::homophily`
#' reports, and unlike the two above it is unbounded and depends on the
#' marginals, so it is not comparable across variables.
#'
#' **`lambda2` and `deff_lower`** put a floor on the price the design charges.
#' `lambda2` is the subdominant eigenvalue of the row-normalised mixing table --
#' the chain's slowest-mixing direction, and for two groups exactly the
#' assortativity. It is selected by modulus but reported **signed**, because
#' disassortative recruitment deflates rather than inflates the variance of a
#' chain mean. The Markov-chain variance inflation for a stationary chain mean
#' follows:
#' \deqn{\mathrm{deff} \ge \frac{1 + \lambda_2}{1 - \lambda_2}}
#' It is a **lower** estimate rather than an approximation that could land
#' either side, because it counts only the autocorrelation along a chain and
#' ignores unequal weighting, seed placement and tree structure -- each of which
#' adds variance.
#'
#' It needs no replicates, so unlike a bootstrap design effect it is available
#' while planning a sample. [hcg_bootstrap()] gives the authoritative number
#' once there is a sample to resample.
#'
#' **Which method.** `"observed"` describes *this sample's chain*: it is
#' confounded with differential activity and with RDS's size-biased group
#' shares, because a high-degree group is reached more often whatever the
#' mixing. `"hcg"` uses the fitted flow matrix, which is symmetric by
#' construction, so row and column shares coincide and *r* is exactly Newman's
#' assortativity for the estimated **population** network. `"observed"` needs
#' no `degree`, no `time` and no `population_size`; `"hcg"` needs them because
#' it fits.
#' @seealso [rds_differential_activity()] for the other half.
#' @examples
#' data(rdscascade10000)
#' # The sample as observed -- no fit required ...
#' rds_homophily(hiv, data = rdscascade10000)
#' # ... and corrected to the population.
#' rds_homophily(hiv, data = rdscascade10000, method = "hcg",
#'               population_size = 10000)
#' # Reading an estimate you already have, rather than refitting.
#' est <- rds_estimate(hiv, data = rdscascade10000, population_size = 10000)
#' rds_homophily(method = "hcg", fit = est)
#' @export
rds_homophily <- function(outcome, id, recruiter_id, degree, time,
                          data = NULL,
                          method = c("observed", "hcg"),
                          population_size = NULL, fit = NULL, ...) {
  method <- match.arg(method)
  .m <- c(outcome = missing(outcome), id = missing(id),
          recruiter_id = missing(recruiter_id), degree = missing(degree),
          time = missing(time))

  # A supplied fit already carries both tables, so nothing needs resolving and
  # nothing needs refitting. This is the path the vignettes take: the reader
  # has an estimate in hand and asking for its homophily should not silently
  # cost a second HCG fit.
  if (!is.null(fit)) {
    fit <- .as_hcg_fit(fit)
    tab <- switch(method,
      observed = {
        t <- fit$transition_counts
        if (is.null(t)) {
          stop("this fit carries no `transition_counts`; homophily on the observed method needs them. Pass the columns instead of `fit`.",
               call. = FALSE)
        }
        as.matrix(unclass(t))
      },
      hcg = .fit_flow(fit))
    return(.homophily_stats(.drop_excluded_table(tab), method))
  }

  outcome <- .getvar(if (.m[["outcome"]]) NULL else enquo(outcome), data,
                     "outcome")
  id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          enquo(recruiter_id), data, "recruiter_id")

  tab <- if (method == "observed") {
    .recruit_crosstab(outcome, id, recruiter_id)
  } else {
    degree <- .getvar(if (.m[["degree"]]) NULL else enquo(degree), data,
                      "degree")
    tm <- .optvar(if (.m[["time"]]) NULL else enquo(time), data, "time",
                  supplied = !.m[["time"]])
    f <- .rds_estimate_fit(outcome = outcome, id = id,
                           recruiter_id = recruiter_id, degree = degree,
                           time = tm, population_size = population_size,
                           weights = TRUE, hcg_args = list(...))$fit
    .fit_flow(f)
  }
  .homophily_stats(.drop_excluded_table(tab), method)
}

# Drop the reserved missing-outcome level from a mixing table, ROW AND COLUMN,
# leaving the pairs with a real group at both ends.
#
# Subjects with a missing outcome are a real group while FITTING -- that is how
# the recruitment tree stays intact -- but they are never reported, and a
# mixing table is output. Left in, `~~~excluded~~~` appears as a group in the
# Coleman table and drags the assortativity toward whatever the missing
# subjects happened to recruit. Deleting the row and column is exactly the
# "drop and renormalize" rule used everywhere else, because .homophily_stats()
# divides by sum(tab): removing the cells renormalizes the remainder.
.drop_excluded_table <- function(tab) {
  rn <- rownames(tab)
  cn <- colnames(tab)
  if (is.null(rn) || is.null(cn)) return(tab)
  keep_r <- !(rn %in% .rds_reserved)
  keep_c <- !(cn %in% .rds_reserved)
  if (all(keep_r) && all(keep_c)) return(tab)
  if (!any(keep_r) || !any(keep_c)) {
    stop("every group is the reserved missing-outcome level; there is no mixing table to describe.",
         call. = FALSE)
  }
  tab[keep_r, keep_c, drop = FALSE]
}

# Accept either an rds_estimate or the hcg fit inside one, so a reader who has
# `est` in hand need not remember which of the two carries the mixing tables.
.as_hcg_fit <- function(x) {
  if (inherits(x, "rds_estimate")) {
    if (is.null(x$fit)) {
      stop("this `rds_estimate` carries no fit to read homophily from.",
           call. = FALSE)
    }
    return(x$fit)
  }
  if (!is.list(x)) {
    stop("`fit` must be a fitted model or an `rds_estimate`.", call. = FALSE)
  }
  x
}

# The observed recruiter-by-recruit table, straight off the tree. Verified
# identical to a fitted `transition_counts` on the same data, which is why the
# observed method needs no fit: it was never a model quantity.
.recruit_crosstab <- function(outcome, id, recruiter_id) {
  .validate_tree(id, recruiter_id)
  g <- factor(outcome)
  lev <- levels(droplevels(g))
  parent <- match(as.character(recruiter_id), as.character(id))
  # Seeds have no recruiter, and a pair is only informative when both ends
  # have a group; those are dropped rather than pooled into a level.
  ok <- !is.na(parent) & !is.na(g) & !is.na(g[parent])
  if (!any(ok)) {
    stop("no recruitment pair has a group at both ends; there is no mixing table to describe.",
         call. = FALSE)
  }
  tab <- table(recruiter_outcome = factor(as.character(g[parent[ok]]), lev),
               outcome = factor(as.character(g[ok]), lev))
  as.matrix(unclass(tab))
}

# The fitted population flow matrix, symmetric with row sums equal to the
# per-group edge totals.
#
# The finite-population estimator returns it directly. The small-fraction one
# does not, but it is exactly recoverable: theta = F / E rowwise, so
# F = E * theta with E proportional to y_hat * mean_degree. Reconstructing it
# rather than refusing matters because the small-fraction branch is the one a
# large population selects automatically -- refusing would make the default
# basis unavailable on exactly the fits users have most of. Verified symmetric
# to machine zero on a reversible fit, which is the check that it really is
# the same object.
.fit_flow <- function(fit) {
  f <- fit$flow
  if (is.null(f)) {
    if (is.null(fit$theta) || is.null(fit$y_hat) || is.null(fit$mean_degree)) {
      stop("this fit carries neither `flow` nor the (`theta`, `y_hat`, `mean_degree`) needed to rebuild it.",
           call. = FALSE)
    }
    edge_totals <- as.numeric(fit$y_hat) * as.numeric(fit$mean_degree)
    f <- edge_totals * as.matrix(fit$theta)
  }
  f <- as.matrix(f)
  # The flow matrix ships without dimnames; label it from the fitted groups so
  # every statistic below comes back named.
  if (is.null(dimnames(f)[[1]]) && !is.null(names(fit$y_hat))) {
    dimnames(f) <- list(names(fit$y_hat), names(fit$y_hat))
  }
  f
}

# The three statistics off a mixing table. Split out so it can be tested
# directly against hand-computed tables rather than only through a fit.
.homophily_stats <- function(tab, method = "observed") {
  total <- sum(tab)
  if (!isTRUE(total > 0)) {
    stop("the mixing table is empty; there are no recruitments to describe.",
         call. = FALSE)
  }
  P <- tab / total
  a <- rowSums(P)
  b <- colSums(P)
  expected <- sum(a * b)

  assortativity <- if (expected < 1) {
    (sum(diag(P)) - expected) / (1 - expected)
  } else {
    NA_real_       # one group: everything is on the diagonal, r undefined
  }

  # Coleman: conditional on being a recruiter in k, how much more often does
  # the recruit land in k than the column share would give? NA where a group
  # recruited nobody (a_k = 0) or where it is the only group (b_k = 1).
  cond <- ifelse(a > 0, diag(P) / a, NA_real_)
  coleman <- ifelse(b < 1, (cond - b) / (1 - b), NA_real_)

  # RDS's observed/expected diagonal (homophily.R:237-238).
  s <- sum(a * b)
  ratio <- if (s > 0) sum(diag(P)) / s else NA_real_

  lambda2 <- .chain_lambda(tab)
  out <- list(assortativity = assortativity,
              coleman = coleman,
              ratio = ratio,
              lambda2 = lambda2,
              deff_lower = .deff_from_lambda(lambda2),
              table = tab,
              method = method,
              n_groups = nrow(tab))
  class(out) <- c("rds_homophily", "list")
  out
}

# The slowest-mixing direction of the recruitment chain: the subdominant
# eigenvalue of the row-normalised mixing table, SIGNED.
#
# Selection is by modulus -- among the non-leading eigenvalues, the one furthest
# from zero is the direction the chain forgets slowest, which for m > 2 groups
# is the conservative choice over averaging across directions. But the VALUE
# kept is signed, not its modulus. (1+L)/(1-L) is derived for the signed lag-1
# autocorrelation, and disassortative recruitment (L < 0) genuinely deflates the
# variance of a chain mean: taking |L| would turn a design effect of 0.11 into
# 9 and destroy the lower-estimate guarantee in the one direction it can fail.
#
# A row-stochastic matrix has leading eigenvalue exactly 1, so dropping the
# largest-modulus eigenvalue drops that one. Two eigenvalues at modulus 1 means
# a reducible chain (disjoint recruiting classes) and correctly yields Inf.
# Complex pairs can arise for m >= 3; the real part is what enters the variance,
# and conjugates share it.
#
# Groups that recruited nobody have an all-zero row and no transition
# distribution at all; they are dropped rather than given an arbitrary one.
.chain_lambda <- function(tab) {
  keep <- rowSums(tab) > 0 & colSums(tab) > 0
  if (sum(keep) < 2L) return(NA_real_)
  sub <- tab[keep, keep, drop = FALSE]
  rs <- rowSums(sub)
  if (any(rs <= 0)) return(NA_real_)
  # `m / v` in R recycles down columns, so this divides row i by rs[i].
  ev <- eigen(sub / rs, only.values = TRUE)$values
  ev <- ev[order(Mod(ev), decreasing = TRUE)][-1L]
  Re(ev[[1L]])
}

# Markov-chain variance inflation for a stationary chain mean, (1+L)/(1-L).
#
# A LOWER estimate of the design effect, not an approximation that could land
# either side: it counts only the within-chain autocorrelation, and ignores
# unequal weighting, seed placement and tree structure -- each of which adds
# variance. Disassortative mixing (lambda < 0) genuinely deflates a chain mean,
# so values below 1 are returned rather than clamped.
#
# Measured against hcg_bootstrap(n_samples = 120) on hiv across the four
# rdscascade datasets, this floor held with room to spare:
#   deff_lower  0.96  1.62  1.51  2.40
#   bootstrap   1.43  1.82  2.08  3.34
# Multiplying by the Kish term 1 + CV^2(w) was tried and rejected: it overshot
# the bootstrap on three of the four (2.55 vs 1.82, 2.56 vs 2.08, 4.35 vs 3.34),
# because the same degree clustering drives both inflations, so the product
# double-counts the overlap and stops being a bound.
.deff_from_lambda <- function(lambda) {
  if (!isTRUE(is.finite(lambda))) return(NA_real_)
  if (lambda >= 1 - 1e-12) return(Inf)     # reducible: never mixes
  (1 + lambda) / (1 - lambda)
}

#' @export
as.data.frame.rds_homophily <- function(x, ...) {
  data.frame(coleman = as.numeric(x$coleman),
             assortativity = x$assortativity,
             lambda2 = x$lambda2,
             deff_lower = x$deff_lower,
             ratio = x$ratio,
             row.names = names(x$coleman))
}

#' @export
print.rds_homophily <- function(x, ...) {
  cat(sprintf("Recruitment homophily (%s)\n",
              switch(x$method, observed = "observed recruitments",
                     hcg = "fitted population flow", x$method)))
  cat(sprintf("  assortativity = %+.4f   (0 = random mixing, 1 = never crosses groups)\n",
              x$assortativity))
  cat(sprintf("  RDS ratio     = %.4f   (observed/expected on the diagonal)\n",
              x$ratio))
  if (!is.na(x$deff_lower)) {
    cat(sprintf("  deff >= %.2f   (chain mixing only, lambda2 = %+.4f)\n",
                x$deff_lower, x$lambda2))
  }
  cat("\nColeman index by group:\n")
  print(round(x$coleman, 4))
  if (identical(x$method, "observed")) {
    cat("\nNote: the observed table is confounded with differential activity\n",
        "and with size-biased group shares. Use method = \"hcg\" for the\n",
        "population quantity.\n", sep = "")
  }
  invisible(x)
}

# --- differential activity ---------------------------------------------------

#' Differential activity between groups
#'
#' Mean network size by group, and the ratios between groups. This is what
#' biases an unweighted RDS estimate: a group with more ties is reached more
#' often, whatever the recruitment mixing does.
#'
#' @param degree Network size. Resolved against `data` when given.
#' @param outcome The grouping variable.
#' @param id,recruiter_id,time The recruitment tree and recruitment time.
#'   Required for `method = "hcg"`, ignored otherwise; resolved from
#'   same-named columns of `data` when not supplied. `time` is needed
#'   whenever the finite-population estimator will run, which refuses to
#'   substitute wave for it.
#' @param data Optional data frame the variables are resolved against.
#' @param method How to estimate the group means. `"observed"` is the raw
#'   sample mean, which is itself size-biased. `"hcg"` and `"ss"` read the
#'   model-based population mean degree from the corresponding fit, correcting
#'   for that bias.
#' @param population_size Population size N; required for `"ss"`, optional for
#'   `"hcg"`.
#' @param ... Passed to the fitting function.
#' @return An `rds_differential_activity` object: `mean_degree` per group,
#'   `ratio_to_overall`, and the full `pairwise` ratio matrix.
#'   `as.data.frame()` extracts the printed table.
#' @details
#' **Every group, not just two.** `mean_degree` and `ratio_to_overall` carry one
#' entry per level of `outcome`, and `pairwise` is the full matrix of ratios
#' between them, so a five-level cascade is described by five means and a 5x5
#' matrix rather than a single number.
#'
#' **`"observed"` is a description, not an estimate.** The sample's mean
#' degree in a group is size-biased upward, and by more in groups with more
#' spread. Use it to see the sample; use `"hcg"` or `"ss"` to say something
#' about the population.
#' @seealso [rds_homophily()] for the other half.
#' @examples
#' data(rdscascade10000)
#' # The sample as observed ...
#' rds_differential_activity(degree, cascade, data = rdscascade10000)
#' # ... and corrected to the population.
#' rds_differential_activity(degree, cascade, data = rdscascade10000,
#'                           method = "hcg", population_size = 10000)
#' @export
rds_differential_activity <- function(degree, outcome, id, recruiter_id, time,
                                      data = NULL,
                                      method = c("observed", "hcg", "ss"),
                                      population_size = NULL, ...) {
  method <- match.arg(method)
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          time = missing(time))
  degree <- .getvar(enquo(degree), data, "degree")
  outcome <- .getvar(enquo(outcome), data, "outcome")
  if (length(degree) != length(outcome)) {
    stop(sprintf("degree has %d element(s) but outcome has %d",
                 length(degree), length(outcome)), call. = FALSE)
  }

  group <- factor(outcome)
  mean_degree <- switch(method,
    observed = {
      ok <- !is.na(group) & !is.na(degree)
      m <- tapply(degree[ok], droplevels(group[ok]), mean)
      # tapply returns a 1-d array; strip the dim so downstream arithmetic
      # yields plain named vectors rather than arrays.
      stats::setNames(as.numeric(m), names(m))
    },
    hcg = {
      id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data, "id")
      recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                              enquo(recruiter_id), data, "recruiter_id")
      # `time` follows the same convention as everywhere else and is passed
      # through: the finite-population estimator requires it and will refuse
      # rather than fall back to wave, so swallowing it here would make this
      # function unusable on exactly the data that needs it.
      tm <- .optvar(if (.m[["time"]]) NULL else enquo(time), data,
                    "time", supplied = !.m[["time"]])
      fit <- .rds_estimate_fit(outcome = outcome, id = id,
                               recruiter_id = recruiter_id, degree = degree,
                               time = tm, population_size = population_size,
                               weights = TRUE, hcg_args = list(...))$fit
      md <- fit$mean_degree
      names(md) <- names(fit$y_hat)
      .drop_excluded(md, renormalize = FALSE)
    },
    ss = {
      if (is.null(population_size)) {
        stop("method = \"ss\" needs a `population_size`: the successive-sampling degree fit is a function of N.",
             call. = FALSE)
      }
      if (.m[["id"]] || .m[["recruiter_id"]]) {
        stop("method = \"ss\" needs `id` and `recruiter_id`: seeds are ",
             "conditioned on in the degree fit, so the estimator has to ",
             "know which rows are seeds.", call. = FALSE)
      }
      ss_id <- .getvar(enquo(id), data, "id")
      ss_rid <- .getvar(enquo(recruiter_id), data, "recruiter_id")
      f <- ss_fixed_point(degrees = degree, population_size = population_size,
                          seeds = !(ss_rid %in% ss_id),
                          ...)
      # SS weights do not depend on the outcome, so the group means are
      # weighted averages under one shared degree fit. A conditioned seed
      # carries weight 1 (it represents itself), so a seeds-only group still
      # has positive mass.
      w <- f$weights
      ok <- !is.na(group) & !is.na(degree)
      g <- droplevels(group[ok])
      stats::setNames(vapply(levels(g), function(k) {
        i <- which(ok)[g == k]
        sum(w[i] * degree[i]) / sum(w[i])
      }, numeric(1)), levels(g))
    })

  mean_degree <- mean_degree[!is.na(mean_degree)]
  overall <- switch(method,
    observed = mean(degree[!is.na(degree)]),
    mean(mean_degree))            # model bases: unweighted over groups
  pairwise <- outer(mean_degree, mean_degree, "/")

  out <- list(
    mean_degree = mean_degree,
    ratio_to_overall = mean_degree / overall,
    pairwise = pairwise,
    overall = overall,
    method = method,
    n_groups = length(mean_degree))
  class(out) <- c("rds_differential_activity", "list")
  out
}

#' @export
as.data.frame.rds_differential_activity <- function(x, ...) {
  data.frame(mean_degree = as.numeric(x$mean_degree),
             ratio = as.numeric(x$ratio_to_overall),
             row.names = names(x$mean_degree))
}

#' @export
print.rds_differential_activity <- function(x, ...) {
  cat(sprintf("Differential activity (%s)\n", switch(x$method,
      observed = "observed sample means -- size-biased, see ?rds_differential_activity",
      hcg = "HCG population mean degree",
      ss = "successive-sampling population mean degree")))
  tab <- cbind(mean_degree = x$mean_degree, ratio = x$ratio_to_overall)
  cat("\n"); print(round(tab, 3))
  if (x$n_groups > 1 && x$n_groups <= 8) {
    cat("\nPairwise ratios (row / column):\n")
    print(round(x$pairwise, 3))
  }
  invisible(x)
}
