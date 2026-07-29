# Homophily and differential activity: the two ways an RDS sample departs from
# a simple random one, and the two things a reader wants named separately.
#
# HOMOPHILY is who recruits whom. It slows the chain's mixing, inflates the
# variance, and leaves the expected estimate alone.
# DIFFERENTIAL ACTIVITY is who has more ties. It biases the unweighted
# estimate, and is what the weights exist to undo.
#
# Both come off a fitted model rather than being re-estimated here.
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
#' @param fit A fit from [hcg()] or `rds_estimate()$fit`.
#' @param basis Which mixing table to read. `"model"` (default) uses the
#'   fitted population flow, `"recruitment"` the observed recruitment counts.
#'   See Details -- they answer different questions.
#' @return An `rds_homophily` object with `assortativity`, `coleman` (per
#'   group), `ratio`, the mixing table used, and `basis`.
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
#' **`ratio`** is the observed-over-expected diagonal that `RDS::homophily`
#' reports. Unbounded above and marginal-dependent, so it is included for
#' continuity rather than recommended.
#'
#' **Which basis.** `"recruitment"` describes *this sample's chain*: it is
#' confounded with differential activity and with RDS's size-biased group
#' shares, because a high-degree group is reached more often whatever the
#' mixing. `"model"` uses the fitted flow matrix, which is symmetric by
#' construction, so row and column shares coincide and *r* is exactly Newman's
#' assortativity for the estimated **population** network. That is the
#' statistically meaningful one and the reason it is the default.
#' @seealso [rds_differential_activity()] for the other half.
#' @examples
#' data(rdscascade100k)
#' fit <- rds_estimate(factor(hiv), data = rdscascade100k,
#'                     population_size = 1e5)$fit
#' rds_homophily(fit)
#' rds_homophily(fit, basis = "recruitment")
#' @export
rds_homophily <- function(fit, basis = c("model", "recruitment")) {
  basis <- match.arg(basis)
  if (!is.list(fit)) stop("`fit` must be a fitted model.", call. = FALSE)
  tab <- switch(basis,
    model = .fit_flow(fit),
    recruitment = {
      t <- fit$transition_counts
      if (is.null(t)) {
        stop("this fit carries no `transition_counts`; homophily on the recruitment basis needs them.",
             call. = FALSE)
      }
      as.matrix(unclass(t))
    })

  .homophily_stats(tab, basis)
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
.homophily_stats <- function(tab, basis = "model") {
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

  out <- list(assortativity = assortativity,
              coleman = coleman,
              ratio = ratio,
              table = tab,
              basis = basis,
              n_groups = nrow(tab))
  class(out) <- c("rds_homophily", "list")
  out
}

#' @export
print.rds_homophily <- function(x, ...) {
  cat(sprintf("Recruitment homophily (%s basis)\n", x$basis))
  cat(sprintf("  assortativity = %+.4f   (0 = random mixing, 1 = never crosses groups)\n",
              x$assortativity))
  cat(sprintf("  RDS ratio     = %.4f   (observed/expected on the diagonal)\n",
              x$ratio))
  cat("\nColeman index by group:\n")
  print(round(x$coleman, 4))
  if (identical(x$basis, "recruitment")) {
    cat("\nNote: the recruitment basis is confounded with differential activity\n",
        "and with size-biased group shares. Use basis = \"model\" for the\n",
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
#' @details
#' **Every group, not just two.** `RDS::differential.activity.estimates`
#' reduces the outcome to its two most common levels and reports a single
#' ratio (`differential-activity.R:94-99`); a five-level cascade comes back as
#' one number describing two of the levels. This reports the whole matrix.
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
  .e <- parent.frame()
  method <- match.arg(method)
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          time = missing(time))
  degree <- .getvar(substitute(degree), data, .e, "degree")
  outcome <- .getvar(substitute(outcome), data, .e, "outcome")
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
      id <- .getvar(if (.m[["id"]]) NULL else substitute(id), data, .e, "id")
      recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                              substitute(recruiter_id), data, .e, "recruiter_id")
      # `time` follows the same convention as everywhere else and is passed
      # through: the finite-population estimator requires it and will refuse
      # rather than fall back to wave, so swallowing it here would make this
      # function unusable on exactly the data that needs it.
      tm <- .optvar(if (.m[["time"]]) NULL else substitute(time), data, .e,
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
      f <- ss_fixed_point(degrees = degree, population_size = population_size,
                          ...)
      # SS weights do not depend on the outcome, so the group means are
      # weighted averages under one shared degree fit.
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
