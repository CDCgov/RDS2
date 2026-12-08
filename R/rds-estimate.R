#' Estimate a population quantity from an RDS study
#'
#' The user-facing entry point. Validates the recruitment tree, handles
#' missing outcomes, degrees and recruitment times, fits the chosen estimator
#' -- the homophily configuration graph model by default, or the
#' successive-sampling / Volz-Heckathorn family via `method = "ss"` -- and
#' returns results aligned to the rows you passed in.
#'
#' @param outcome The trait of interest. A **factor or character** gives
#'   prevalences; a **numeric** gives a weighted mean. The choice depends only
#'   on the declared type, never on the data -- wrap a numeric in `factor()`
#'   to get proportions instead.
#' @param id,recruiter_id,degree Per-subject columns. Required, but resolved
#'   from a same-named column of `data` when not supplied.
#' @param time Recruitment time: numeric, `Date`, or `POSIXct` (character
#'   and factor are refused rather than coerced, since their sort order is
#'   not temporal). Resolved from a `time` column of `data` when
#'   not supplied. **Required whenever the finite-population estimator will
#'   run** -- that one reads the sample as a sequence, and wave is never
#'   substituted for a missing time (see Details). Not needed when
#'   `population_size` is `NULL` or `small_fraction = TRUE`, since that
#'   estimator is order-free. Missing values are imputed from the tree.
#' @param data Optional data frame the variables are resolved against. See
#'   the section on column arguments for how resolution works.
#' @param method Which estimator. `"hcg"` (default) is the homophily
#'   configuration graph model; `"ss"` is the successive-sampling
#'   (Gile) estimator, whose small-fraction limit is Volz-Heckathorn.
#'   See Details for how the two families and their limits fit together.
#' @param population_size Population size N. `NULL` selects the estimator's
#'   small-fraction limit: the small-fraction HCG for `method = "hcg"`,
#'   Volz-Heckathorn for `method = "ss"`.
#' @param small_fraction Force the small-fraction limit while still recording
#'   a known `population_size` (used by the bootstrap generator and the
#'   design-effect reference). `NULL` (default) selects automatically --
#'   for `"hcg"` on `n / N < 0.01`, for `"ss"` on whether `population_size`
#'   was given.
#' @param subset Logical vector; subjects outside it are held out of the
#'   estimate but kept in the recruitment tree, exactly as missing outcomes are.
#' @param weights If `TRUE` (default) the result carries per-subject sample
#'   weights, returned by `weights()` in the original row order. Excluded
#'   subjects carry weight zero and the rest total the fitted size of the
#'   denominator population -- see Details. `FALSE` drops them from the
#'   result; it does not make the fit cheaper, since the estimate is computed
#'   from those weights either way.
#' @param impute_degree Impute missing degrees with the within-group median.
#'   Applies identically under both methods -- they share one preparation
#'   pipeline.
#' @param seed_weights Design weights for randomly selected seeds: one entry
#'   per subject, a positive weight at every seed and `NA` elsewhere.
#'   Supplying them asserts the seeds are a probability sample from the
#'   target population, so their randomness is carried into the estimate and
#'   propagated by [hcg_bootstrap()]. Resolved against `data` like the other
#'   columns. Available under both methods: the successive-sampling family
#'   absorbs the seed design through the same joint solver, at a
#'   non-degenerate seed channel.
#' @param seed_design How the seeds were drawn: `"convenience"` (default --
#'   they were a convenience sample, with no design to describe),
#'   `"fixed"` (they were not a random draw, so condition on them),
#'   `"srs"` (equal probability) or `"ppd"` (proportional to degree, as when
#'   seeds come from the leaves of an earlier study). Declaring `"srs"` or
#'   `"ppd"` without `seed_weights` generates the weights that design implies,
#'   so the design can be stated instead of hand-built. When weights ARE
#'   supplied it declares the shape of the recruits' imputed seed channel
#'   instead. Defaults to `"convenience"` with no weights and `"srs"` with
#'   them; `"convenience"` or `"fixed"` together with `seed_weights` is a
#'   contradiction and errors. Available under both methods.
#'
#'   `"convenience"` and `"fixed"` produce the same estimate -- neither
#'   generates weights, so neither enters the estimator. They differ in what
#'   [hcg_bootstrap()] does: `"convenience"` resamples the observed seeds with
#'   replacement, propagating the uncertainty about which seeds entered the
#'   study, while `"fixed"` conditions on them.
#'
#'   `"fixed"` is deprecated and will be removed; use `"convenience"` unless
#'   you specifically want inference conditional on the observed seeds.
#' @param ... Estimator-specific options, validated against the selected
#'   method's known set and **never silently ignored** -- an option belonging
#'   to the other method errors, naming which method it applies to.
#'
#'   Fitting options are checked against the regime as well as the method,
#'   since the small-fraction and Volz-Heckathorn forms have no quadrature or
#'   fixed point to configure. Asking for one there errors when the regime was
#'   your choice (`small_fraction = TRUE`, or no `population_size`), and warns
#'   when the package selected it for you on `n / N`, saying how to override.
#'
#'   For `method = "hcg"`: `breaks` (quantile bins for a continuous outcome,
#'   default 2), `transition_combine_rare_groups` (default `TRUE`; pool groups
#'   smaller than `transition_rare_group_count_limit`, default 10, for fitting
#'   the transition matrix only; the pooled groups are still reported
#'   separately), `transition_pooling_min_groups` (default 5; pooling is not
#'   attempted
#'   below this many groups, so a negative/positive/indeterminate coding is
#'   never collapsed merely because two levels are rare), and [hcg()]'s
#'   fitting options (`tol`, `max_iterations`, `verbose`, `nodes`).
#'
#'   For `method = "ss"`: `fit` (a prior [ss_fixed_point()] result, so one
#'   degree fit can serve several outcomes; the fit's degrees are checked
#'   against `degree` when both are given) and [ss_fixed_point()]'s fitting
#'   options (`inclusion`, `nodes`, `tol`, `damping`, `max_iterations`).
#' @return An `rds_estimate` object: the estimate, per-subject `weights` and
#'   `excluded` flags in the **original row order**, and the underlying fit.
#'   `n_missing` counts subjects with a missing outcome and `n_excluded` adds
#'   those held out by `subset`; the printed preamble reports them separately
#'   so a subset does not hide item non-response. Under `subset`, also
#'   `subset_label` (the condition as written) and `subset_share` (the fitted
#'   share of the population it keeps), both shown in the preamble.
#'   `as.data.frame()` extracts the printed estimate table.
#' @details
#' **Missing outcomes are not dropped.** A subject with a missing outcome (or
#' one held out by `subset`) keeps their degree and their position in the
#' recruitment tree, and is recoded into a reserved group so the chains the
#' estimator reads stay intact. They receive weight zero and are removed from
#' the reported estimate, which is renormalised over the remaining groups.
#' Dropping such rows outright would orphan their recruits and truncate the
#' chains.
#'
#' **What the weights sum to.** The retained weights total the fitted size of
#' the population the estimand conditions on. With complete data and no
#' `subset` that is `population_size`. A subject held out by `subset` is not
#' in the denominator, so their fitted mass is dropped -- pooling
#' suppression-among-the-treated weights each site by its treated population,
#' not its whole population. A subject with a **missing outcome** is in the
#' denominator, their outcome simply was not observed, so their mass is
#' redistributed over the retained groups rather than dropped: the same
#' "missing distributes like observed" assumption the renormalised
#' proportions already make. Weights and proportions therefore agree.
#'
#' The two reasons are separate reserved groups in the fit, so a subject
#' who is both masked and missing is counted under one of them rather than
#' having the split estimated: masked wins, since subset membership is a
#' statement about the denominator and missingness is not. Rescaling is a
#' common factor, so it never moves the reported estimate -- a Hajek ratio is
#' scale-free.
#'
#' **Continuous outcomes are binned to fit the model, but the estimate is
#' exact in the raw values.** Because the weights are calibrated so that each
#' bin's weight mass is `N * y_hat`, the Hajek mean over the raw values is
#' *identically* the post-stratified estimator `sum_k y_hat_k * mu_k`. There is
#' no bin-midpoint imputation anywhere in the point estimate. The bin count
#' does affect the answer, but through the weights rather than through any
#' coarsening of the outcome.
#'
#' **The estimand depends on the type you pass, not on the data.** A numeric
#' outcome always yields a weighted mean, however few distinct values it
#' happens to contain; a factor always yields proportions. This matters under
#' `subset`: a 1-7 Likert item reduced to `{5, 7}` still reports a mean, not
#' "the proportion scoring 7". For a 0/1 numeric the weighted mean is the
#' prevalence of 1, so use `factor(x)` if you would rather see it labelled
#' that way.
#'
#' **Both families have a finite-population form and a small-fraction
#' limit, selected the same way.** `method` picks the family;
#' `population_size` / `small_fraction` pick the regime within it:
#'
#' | | finite population | small-fraction limit |
#' |---|---|---|
#' | `method = "hcg"` | finite-population HCG | small-fraction HCG |
#' | `method = "ss"`  | Gile's successive sampling | Volz-Heckathorn |
#'
#' Volz-Heckathorn is not a separate estimator: the successive-sampling fixed
#' point's weights collapse to `1/degree` exactly as `n/N -> 0`, so leaving
#' `population_size` unset (or forcing `small_fraction = TRUE`) *is* VH.
#'
#' **`method = "ss"` never sorts.** The successive-sampling estimator reads
#' per-degree tallies, not a sequence, so it needs no `time` and reports no
#' recruitment order. The tree is still validated -- and used by
#' [hcg_bootstrap()], which generates replicates from an HCG fitted to this
#' outcome, the SS estimator having no recruitment model of its own.
#'
#' **Row order.** The estimator requires recruitment order internally; this
#' function sorts by `(time, wave, id)` and restores your original order on the
#' way out. The `wave` tiebreak matters: on data with tied timestamps, sorting
#' on time alone can leave recruits above their recruiters.
#'
#' **Wave is never substituted for a missing `time`.** Wave is topological
#' depth and time is elapsed recruitment; using the first where the second was
#' meant changes the answer under an unchanged call. So a missing `time` is an
#' error when the finite-population estimator will run, and simply not needed
#' when the order-free one will. If your rows are already in recruitment
#' order, say so explicitly with `time = seq_along(id)`. To order by wave, pass
#' `time = rds_wave(id, recruiter_id)`.
#'
#' @section Column arguments:
#'
#' Column arguments use **tidy evaluation**, the same scheme as `dplyr` and
#' `ggplot2`. There is one rule: each is evaluated inside `data` first, then in
#' the calling environment. That makes a bare column name, an extracted vector
#' and a computed expression all the same call:
#'
#' ```
#' rds_estimate(hiv, data = d, population_size = 10000)          # bare name
#' rds_estimate(d$hiv, d$id, d$recruiter_id, d$degree, d$time)   # no data=
#' rds_estimate(factor(var1), data = d, population_size = 3000)  # computed
#' ```
#'
#' Because `data` is searched first, a column **shadows** a variable of the
#' same name in your environment. That is deliberate -- the point of
#' `data = d` is that `hiv` means the column -- but it can surprise you when
#' the collision is accidental:
#'
#' ```
#' x <- d$hiv; d$x <- 1
#' rds_estimate(x, data = d)     # uses the COLUMN x, not your vector
#' ```
#'
#' Four spellings say which one you meant:
#'
#' \describe{
#'   \item{`.data$hiv`}{the column, always. Errors if there is no such
#'     column, so it catches typos that a bare name would resolve silently
#'     against some unrelated object in your workspace.}
#'   \item{`.env$x`}{your variable, always, whatever `data` contains.}
#'   \item{`.data[[v]]`}{the column *named by* your `v`. This is the
#'     programmatic form; prefer it to `d[[v]]`, which breaks if `data`
#'     happens to have a column called `v`.}
#'   \item{`!!x`}{inject the value of `x` before evaluation.}
#' }
#'
#' For non-interactive or programmatic use, `.data[[v]]` and `.env$x` are the
#' forms that cannot be captured by a column name. Passing plain vectors with
#' no `data` at all is equally safe, since then there is no mask to capture
#' anything.
#'
#' @examples
#' data(rdsmadrona)
#' est <- rds_estimate(disease, data = rdsmadrona,
#'                     time = seq_len(nrow(rdsmadrona)),
#'                     population_size = 1000)
#' est
#'
#' # A continuous outcome: binned to fit, but estimated on the raw values.
#' rds_estimate(todiseased, data = rdsmadrona,
#'              time = seq_len(nrow(rdsmadrona)),
#'              population_size = 1000)
#'
#' # The successive-sampling estimator, and its Volz-Heckathorn limit.
#' rds_estimate(factor(disease), data = rdsmadrona, method = "ss",
#'              population_size = 1000)
#' rds_estimate(factor(disease), data = rdsmadrona, method = "ss")
#'
#' # One degree fit reused across outcomes (SS weights ignore the outcome).
#' seeds <- !(rdsmadrona$recruiter_id %in% rdsmadrona$id)
#' f <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000,
#'                     seeds = seeds)
#' rds_estimate(factor(disease), data = rdsmadrona, method = "ss", fit = f)
#' rds_estimate(todiseased, data = rdsmadrona, method = "ss", fit = f)
#'
#' # With recruitment times, and results aligned to the input rows.
#' data(rdstime)
#' e2 <- rds_estimate(var1, id = SER, recruiter_id = recruiter.id,
#'                    degree = NETWORK, time = DATEINTERVIEW,
#'                    data = rdstime, population_size = 3000)
#' length(e2$weights) == nrow(rdstime)
#' @export
rds_estimate <- function(outcome, id, recruiter_id, degree, time = NULL,
                         data = NULL, method = c("hcg", "ss"),
                         population_size = NULL, small_fraction = NULL,
                         subset = NULL, weights = TRUE, impute_degree = TRUE,
                         seed_design = if (is.null(seed_weights)) "convenience" else "srs",
                         seed_weights = NULL,
                         ...) {
  method <- match.arg(method)
  dots <- list(...)
  .check_estimator_dots(dots, method)
  # seed_weights is resolved against `data` like the other columns (it was
  # a `...` argument once, and was NOT). seed_design is forced only after
  # that, since its default reads seed_weights -- see seed-design.R.
  seed_weights <- if (missing(seed_weights)) NULL else
    .mask_eval(enquo(seed_weights), data)
  seed_design <- .check_seed_design(seed_design, seed_weights)
  .m <- c(id = missing(id), recruiter_id = missing(recruiter_id),
          degree = missing(degree), time = missing(time))
  outcome <- .getvar(enquo(outcome), data, "outcome")
  id <- .getvar(if (.m[["id"]]) NULL else enquo(id), data, "id")
  recruiter_id <- .getvar(if (.m[["recruiter_id"]]) NULL else
                          enquo(recruiter_id), data, "recruiter_id")
  # `degree` may ride on an ss `fit` instead of being supplied; only then is
  # its absence not an error.
  degree <- if (!.m[["degree"]]) {
    .getvar(enquo(degree), data, "degree")
  } else if (method == "ss" && !is.null(dots$fit)) {
    .optvar(NULL, data, "degree", supplied = FALSE)
  } else {
    .getvar(NULL, data, "degree")
  }
  # `time` follows the same convention as id / recruiter_id / degree: not
  # supplied means "look for a same-named column of `data`". Without this it
  # was the one column that did not, so a data frame carrying `time` was
  # silently ordered by WAVE instead -- a different quantity, a different
  # answer, and no indication. (Measured on rdscascade1000: 0.3933 by wave
  # against 0.4000 by time.) Passing `time = NULL` explicitly still opts out.
  time <- .optvar(if (.m[["time"]]) NULL else enquo(time), data,
                  "time", supplied = !.m[["time"]])
  # Kept as written, for the printed preamble: an estimate conditional on
  # something should say what, and a proportion is not interpretable without
  # its denominator.
  q_subset <- enquo(subset)
  subset_label <- .arg_label(q_subset)
  subset <- .mask_eval(q_subset, data)

  # Deferred until here, unlike the name check above, because whether an
  # option applies depends on the sampling fraction and so on `n`.
  dots <- .check_dots_apply(dots, method, length(outcome), population_size,
                            small_fraction, has_fit = !is.null(dots$fit))

  out <- if (method == "ss") {
    .estimate_ss(
      outcome = outcome, id = id, recruiter_id = recruiter_id,
      degree = degree, time = time, population_size = population_size,
      small_fraction = small_fraction, subset = subset, weights = weights,
      impute_degree = impute_degree, fit = dots$fit,
      ss_opts = dots[setdiff(names(dots), "fit")],
      seed_weights = seed_weights, seed_design = seed_design)
  } else {
    .rds_estimate_fit(
      outcome = outcome, id = id, recruiter_id = recruiter_id, degree = degree,
      time = time, population_size = population_size,
      small_fraction = small_fraction, subset = subset,
      breaks = .dot(dots, "breaks", 2), weights = weights,
      impute_degree = impute_degree,
      transition_combine_rare_groups =
        .dot(dots, "transition_combine_rare_groups", TRUE),
      transition_rare_group_count_limit =
        .dot(dots, "transition_rare_group_count_limit", 10),
      transition_pooling_min_groups =
        .dot(dots, "transition_pooling_min_groups", 5),
      # The seed arguments join hcg_args rather than being passed
      # separately, so the recruitment-order reorder below and the
      # bootstrap's replay of hcg_args both keep working unchanged.
      hcg_args = c(dots[setdiff(names(dots),
                                c("breaks", "transition_combine_rare_groups",
                                  "transition_rare_group_count_limit",
                                  "transition_pooling_min_groups"))],
                   list(seed_design = seed_design),
                   if (!is.null(seed_weights)) list(seed_weights = seed_weights)))
  }
  # Only the front door knows how the subset was written; the internal fit
  # functions take an evaluated logical vector.
  out$subset_label <- subset_label
  # The resolved seed declaration, recorded on the ESTIMATE. The HCG fit
  # carries it too (`fit$seed_design_declared`), but the SS estimator builds
  # its generating fit from scratch in .ss_generator(), so the declaration has
  # to survive somewhere the generator can read it. Only the front door knows
  # what was declared once "convenience" and "fixed" both mean "no weights"
  # and differ only in what the bootstrap does.
  out$seed_design_declared <- seed_design
  out
}

# Validate `...` against the selected method's known set. The point of doing
# this by hand rather than letting R's argument matching sort it out: an
# option that belongs to the OTHER method gets an error saying so, which is
# the difference between "unrecognized argument `breaks`" and an answer.
.estimator_dots <- list(
  # seed_weights / seed_design were once dots; they are named arguments of
  # rds_estimate() now, so a named call binds them to the formals and they
  # never reach here. The method check for them lives in rds_estimate().
  hcg = c("breaks", "transition_combine_rare_groups",
          "transition_rare_group_count_limit",
          "transition_pooling_min_groups",
          "tol", "max_iterations", "verbose", "nodes"),
  ss = c("fit", "inclusion", "nodes", "tol", "damping", "max_iterations")
)

.check_estimator_dots <- function(dots, method) {
  nms <- names(dots)
  if (length(dots) && (is.null(nms) || any(!nzchar(nms)))) {
    stop("rds_estimate(): unnamed arguments passed through `...`",
         call. = FALSE)
  }
  known <- .estimator_dots[[method]]
  other <- setdiff(names(.estimator_dots), method)
  bad <- setdiff(nms, known)
  if (!length(bad)) return(invisible(TRUE))
  elsewhere <- bad[bad %in% .estimator_dots[[other]]]
  if (length(elsewhere)) {
    stop(sprintf("rds_estimate(): %s applies only to method = \"%s\".",
                 paste0("`", elsewhere, "`", collapse = ", "), other),
         call. = FALSE)
  }
  stop(sprintf("rds_estimate(): unrecognized argument(s) %s for method = \"%s\". Known options: %s.",
               paste0("`", bad, "`", collapse = ", "), method,
               paste0("`", known, "`", collapse = ", ")), call. = FALSE)
}

# Options that exist only on ONE branch of their estimator. Both estimators
# have a reduced form -- hcg's small-fraction closed form, ss's
# Volz-Heckathorn 1/degree -- that takes none of them.
.branch_only_dots <- list(
  hcg = c("nodes", "tol", "max_iterations", "verbose"),
  ss  = c("inclusion", "nodes", "tol", "damping", "max_iterations")
)

# `...` promises each option is either honoured or refused. An option that is
# neither -- accepted by name, then dropped because the call took the branch
# that has no such knob -- breaks that promise silently, and the user gets a
# result identical to not having passed it. Name validation alone cannot see
# this: which branch runs depends on `population_size`, `small_fraction`, `n`
# and (for ss) whether a `fit` was supplied, none of which are names.
.check_dots_apply <- function(dots, method, n, population_size,
                              small_fraction, has_fit) {
  hit <- intersect(names(dots), .branch_only_dots[[method]])
  if (!length(hit)) return(dots)
  argl <- paste0("`", hit, "`", collapse = ", ")
  verb <- if (length(hit) > 1) "do" else "does"

  # A supplied `fit` is .estimate_ss()'s to refuse: it already rejects every
  # ss_fixed_point option in that case, and its message says where to set them
  # instead. Checking here too would only replace a better error with a worse
  # one, and would fire first.
  if (method == "ss" && has_fit) return(dots)

  # ss has no automatic rule: it drops to Volz-Heckathorn only when the caller
  # leaves out `population_size` or asks for it. hcg also selects the reduced
  # form on its own when the sampling fraction is tiny.
  reduced <- if (method == "ss") {
    if (is.null(small_fraction)) is.null(population_size) else
      isTRUE(small_fraction)
  } else {
    .use_small_fraction(n, population_size, small_fraction)
  }
  if (!reduced) return(dots)

  what <- if (method == "ss") {
    "Volz-Heckathorn weights are 1/degree, so there is no fixed point to configure"
  } else {
    "the small-fraction closed form has no quadrature or inner iteration to configure"
  }

  # A contradiction the caller wrote is an error; a branch the package chose
  # for them is not their mistake, so it warns and says how to override.
  if (isTRUE(small_fraction) || is.null(population_size)) {
    why <- if (isTRUE(small_fraction)) "you passed small_fraction = TRUE" else
      "no `population_size` was given, which leaves this the only estimator available"
    stop(sprintf("rds_estimate(): %s %s not apply here -- %s, and %s.",
                 argl, verb, why, what), call. = FALSE)
  }
  warning(sprintf("rds_estimate(): %s %s nothing here. The sampling fraction is %.2g, so the small-fraction estimator was selected automatically, and %s. Pass small_fraction = FALSE to use the finite-population estimator.",
                  argl, if (length(hit) > 1) "change" else "changes",
                  n / population_size, what), call. = FALSE)
  # Dropped, not just reported: a warning has to let the call go through, and
  # these names would otherwise reach an estimator that has no such formal and
  # raise a bare "unused argument" on the way out.
  dots[setdiff(names(dots), hit)]
}

# The estimator proper, on plain vectors.
#
# rds_estimate() above is a resolution shell and nothing else. The split
# exists because there are TWO callers: the user, through the shell; and
# hcg_bootstrap(), which must recompute this estimator on each replicate. A
# bootstrap that reimplemented the estimator would be measuring the spread of
# a different quantity from the one reported, and the divergence would be
# invisible -- both numbers look plausible. Routing both through one function
# makes "the bootstrap recomputes the point estimate" true by construction.
#
# It also keeps the bootstrap clear of NSE entirely: replicates arrive as plain
# vectors, so no argument is resolved against a `data` a second time.
#
# `hcg_args` is the shell's `...`, carried so a replicate is fitted under the
# same estimator options as the data was.
.rds_estimate_fit <- function(outcome, id, recruiter_id, degree, time = NULL,
                              population_size = NULL, small_fraction = NULL,
                              subset = NULL,
                              breaks = 2, weights = TRUE, impute_degree = TRUE,
                              transition_combine_rare_groups = TRUE,
                              transition_rare_group_count_limit = 10,
                              transition_pooling_min_groups = 5,
                              hcg_args = list()) {
  if (!is.null(population_size)) {
    if (!is.numeric(population_size) || length(population_size) != 1 ||
        is.na(population_size) || population_size <= 0) {
      stop("`population_size` must be a single positive number.", call. = FALSE)
    }
  }
  # `time` is required exactly when the estimator will read the sample as a
  # sequence. Same rule hcg() dispatches on, from the same helper, so the two
  # cannot drift into demanding a time that is never used or failing to demand
  # one that is.
  require_time <- !.use_small_fraction(length(id), population_size,
                                       small_fraction)
  prep <- .rds_prepare(
    outcome, id, recruiter_id, degree, time = time, subset = subset,
    breaks = breaks, impute_degree = impute_degree,
    require_time = require_time,
    transition_combine_rare_groups = transition_combine_rare_groups,
    transition_rare_group_count_limit = transition_rare_group_count_limit,
    transition_pooling_min_groups = transition_pooling_min_groups)

  # prep has already sorted into recruitment order, so the kernel's order
  # contract is satisfied by construction; pass the prepared time so its
  # assertion is a real check rather than a formality.
  #
  # `weights = TRUE` regardless of the caller's `weights`, and this is not an
  # oversight: the estimate itself is a weighted mean of the per-subject
  # weights (see `w <- fit$weights` below), so there is no branch that can
  # skip computing them. `weights = FALSE` is a statement about what the
  # RESULT carries, not a request to do less work -- measured at 128 and 64
  # nodes it is not faster, and the fit keeps its own copy either way.
  # `seed_weights` is a per-subject vector that rides in through `...`, so it is
  # the one input `prep` has not already reordered. Reorder it here or it is
  # paired with the wrong subjects: every other column is now in recruitment
  # order and this one is still in the caller's.
  #
  # The NA-pattern check in normalize_seed_weights() catches a permutation that
  # moves weights off the seed rows, so the loud cases error. A permutation
  # WITHIN the seed block passes that check and is silently wrong, which is the
  # ordinary case of a frame handed over sorted by id rather than by time: it
  # moved a two-group prevalence by 0.04 with no error and no warning.
  if (!is.null(hcg_args$seed_weights)) {
    sw <- hcg_args$seed_weights
    if (length(sw) != prep$n) {
      stop(sprintf(
        "`seed_weights` must have one entry per subject (%d), not %d.",
        prep$n, length(sw)), call. = FALSE)
    }
    hcg_args$seed_weights <- sw[prep$order]
  }

  fit <- do.call(hcg, c(list(
    outcome = prep$outcome, id = prep$id, recruiter_id = prep$recruiter_id,
    degree = prep$degree, time = prep$time,
    population_size = population_size, small_fraction = small_fraction,
    weights = TRUE), hcg_args))

  # Record what the outcome was before recoding, so a bootstrap of this fit
  # can put original values back into its replicates (see R/reconstruct.R).
  # Without it a replicate carries bin or bucket labels and only statistics of
  # `degree` are computable.
  #
  # EXCLUSION TRAVELS WITH THE VALUE. An excluded subject's recorded original
  # is NA (continuous) or the reserved level (categorical, already there), so
  # a replicate unit that lands in an excluded cell draws a missing value and
  # is excluded by the ordinary missing-outcome rule when the estimator is
  # recomputed. Nothing downstream has to be told which units were excluded.
  #
  # It is also what lets rds_replicate_weights() match a replicate unit to an
  # original respondent on (value, degree) with excluded units matching each
  # other, rather than needing a parallel exclusion vector threaded alongside.
  orig <- .estimand_with_exclusion(prep$raw_outcome, prep$excluded,
                                   prep$is_continuous, prep$masked)
  fit$data$outcome_original <- orig

  w <- fit$weights
  # The retained total is the fitted size of the DENOMINATOR population: the
  # full-population mass minus the subjects `subset` deliberately masked out.
  # A missing outcome is different -- that subject belongs to the denominator,
  # their outcome just was not observed -- so their fitted mass is
  # redistributed proportionally over the retained groups, the same "missing
  # distributes like observed" reading the renormalised proportions assert.
  # Within the excluded group the per-subject weights are its PPSWOR inclusion
  # weights, so the masked/missing split of the group's mass is estimated
  # from them, not counted.
  subset_share <- NULL
  if (any(prep$excluded)) {
    total <- sum(w)
    masked_mass <- sum(w[prep$masked])
    # The fitted share of the population inside the subset. Taken here rather
    # than from sum(weights)/N so it means the same thing on every branch,
    # including the small-fraction ones that have no numeric N.
    if (any(prep$masked) && total > 0) subset_share <- 1 - masked_mass / total
    w[prep$excluded] <- 0
    retained <- sum(w)
    if (retained > 0) w <- w * ((total - masked_mass) / retained)
  }

  keep <- !prep$excluded
  # BOTH branches derive the estimate from the per-subject weights rather than
  # from the fitted y_hat. That is what makes the two internal recodings --
  # binning a continuous outcome, and pooling rare groups -- invisible in the
  # output: the weights are calibrated so each FITTED group's mass is
  # N * y_hat, so a Hajek average over the ORIGINAL values reproduces
  # sum_k y_hat_k * mu_k exactly. Without either recoding this is identical to
  # reading y_hat off the fit.
  if (prep$is_continuous) {
    estimate <- wtd_mean(prep$raw_outcome[keep], w[keep])
    spread <- c(sd = wtd_sd(prep$raw_outcome[keep], w[keep]))
    quantiles <- wtd_quantile(prep$raw_outcome[keep], w[keep])
  } else {
    estimate <- wtd_mean(droplevels(factor(prep$reported_group[keep])), w[keep])
    spread <- NULL
    quantiles <- NULL
  }

  out <- list(
    estimate = estimate,
    outcome_type = if (prep$is_continuous) "continuous" else "categorical",
    sd = spread, quantiles = quantiles,
    weights = w[prep$restore],                     # original row order
    excluded = prep$excluded[prep$restore],
    # The reason half of `excluded`: TRUE where `subset` held the subject out
    # rather than a missing outcome. Both estimators record it, so anything
    # that has to reproduce the split reads one field on either.
    masked = prep$masked[prep$restore],
    # Subject ids in the ORIGINAL row order. This is the key that maps a
    # replicate row (which is in recruitment order) back to the row the user
    # passed in -- see rds_replicate_weights(), whose whole contract is that
    # its columns stay aligned with the input data frame.
    ids = as.character(id),
    # The estimand and the (imputed) degree, also in the ORIGINAL row order.
    # `estimand` is exactly what a replicate's `outcome` column carries --
    # same scale, same exclusion marking -- which is what lets
    # rds_replicate_weights() match a replicate unit to an original respondent
    # on (value, degree) without consulting the fit.
    estimand = orig[prep$restore],
    degrees = prep$degree[prep$restore],
    subset_share = subset_share,
    # n_excluded is every subject out of the estimate, which is what the
    # design effect divides by. n_missing is the missing-outcome part alone,
    # reported separately so a `subset` does not hide item non-response.
    n_missing = sum(prep$excluded & !prep$masked),
    n = prep$n, n_excluded = sum(prep$excluded),
    population_size = population_size,
    time_source = prep$time_source,
    pooled_groups = prep$pooled_groups,
    breaks = if (prep$is_continuous) breaks else NULL,
    fit = fit, order = prep$order,
    # Everything needed to recompute THIS estimator on a bootstrap replicate.
    # Carried on the object rather than left for the user to reassemble as a
    # closure, so hcg_bootstrap(est) needs no configuration and cannot be
    # given a `fun` that silently computes something else.
    recipe = list(
      estimator = "hcg",
      population_size = population_size,
      small_fraction = small_fraction,
      breaks = breaks,
      impute_degree = impute_degree,
      transition_combine_rare_groups = transition_combine_rare_groups,
      transition_rare_group_count_limit = transition_rare_group_count_limit,
      transition_pooling_min_groups = transition_pooling_min_groups,
      hcg_args = hcg_args)
  )
  if (!isTRUE(weights)) out$weights <- NULL
  class(out) <- c("rds_estimate", "list")
  out
}

# The printed estimate table as a data frame: one row per reported level
# ("mean" for a continuous outcome), interval columns present only when a
# bootstrap has been attached. Every print method in this package is context
# plus a table; as.data.frame() is the contract for taking the table without
# scraping output.
.estimate_table <- function(estimate, se = NULL, ci = NULL, deff = NULL,
                            n_eff = NULL) {
  if (!is.null(se) && all(is.na(se))) se <- NULL
  tab <- data.frame(estimate = as.numeric(estimate),
                    row.names = names(estimate) %||% "mean")
  if (!is.null(se)) {
    tab$se <- as.numeric(se)
    tab$lower <- ci[, 1]
    tab$upper <- ci[, 2]
  }
  if (!is.null(deff)) tab$deff <- as.numeric(deff)
  if (!is.null(n_eff)) tab$n_eff <- as.numeric(n_eff)
  tab
}

#' @export
as.data.frame.rds_estimate <- function(x, ...) {
  .estimate_table(x$estimate, x[["se"]], x$ci, x$deff)
}

# The subset line for the printed preamble. An estimate conditional on
# something has a different denominator from one that is not, so both the
# condition and the share of the population it keeps are reported: a
# proportion of a subpopulation is not comparable to one of the whole.
.cat_subset <- function(x) {
  if (is.null(x$subset_label)) return(invisible(NULL))
  cat(sprintf("  subset = %s", x$subset_label))
  if (!is.null(x$subset_share)) {
    cat(sprintf("   (%.1f%% of the population)", 100 * x$subset_share))
  }
  cat("\n")
  invisible(NULL)
}

#' @export
print.rds_estimate <- function(x, ...) {
  cat(sprintf("RDS estimate (%s)\n",
              switch(x$recipe$estimator %||% "hcg",
                     hcg = "homophily configuration graph",
                     ss = if (identical(x$recipe$weights, "vh"))
                       "Volz-Heckathorn" else "successive sampling",
                     x$recipe$estimator)))
  cat(sprintf("  n = %d", x$n))
  n_miss <- x$n_missing %||% x$n_excluded
  if (n_miss) cat(sprintf("  (%d with a missing outcome)", n_miss))
  cat(sprintf("\n  outcome = %s", x$outcome_type))
  if (!is.null(x$breaks)) cat(sprintf(" (%d bins for fitting)", x$breaks))
  if (length(x$pooled_groups)) {
    cat(sprintf("\n  %d rare group(s) combined for fitting only",
                length(x$pooled_groups)))
  }
  if (!is.null(x$time_source)) {
    cat(sprintf("\n  recruitment order from %s", x$time_source))
  }
  cat("\n")
  # Said explicitly rather than left blank: a missing N is a modelling
  # assumption -- the small-fraction limit, where n/N is treated as ~0 -- not
  # an absent field, and the reader should see which of the two they got.
  cat(sprintf("  population size = %s\n",
              if (is.null(x$population_size)) "Assumed large"
              else format(x$population_size)))
  # After the population size, since the share is a share OF it.
  .cat_subset(x)
  # Only shown when it failed: a clean fit needs no announcement, but an
  # unconverged one must not be discoverable only by digging into $fit.
  if (isFALSE(x$fit$converged)) {
    cat(sprintf("  ** DID NOT CONVERGE ** (%s iterations, final change %.1e)\n",
                format(x$fit$iterations %||% NA),
                x$fit$final_y_hat_change %||% NA_real_))
  }
  # With a bootstrap attached the estimate is shown as a table with its
  # standard error and interval; without one, on its own. `$replicates` is
  # never printed -- it is B x k of raw draws, and printing it would bury
  # everything else.
  if (is.null(x[["se"]])) {
    if (x$outcome_type == "continuous") {
      cat(sprintf("\nWeighted mean: %.4f   (sd %.4f)\n", x$estimate,
                  x$sd[["sd"]]))
      cat("\nWeighted quantiles:\n"); print(round(x$quantiles, 4))
    } else {
      cat("\nPrevalence:\n"); print(round(x$estimate, 4))
    }
  } else {
    cat(sprintf("  %d bootstrap replicates\n", x$n_samples))
    tab <- cbind(estimate = x$estimate, se = x$se,
                 lower = x$ci[, 1], upper = x$ci[, 2])
    if (!is.null(x$deff)) tab <- cbind(tab, deff = x$deff)
    rownames(tab) <- if (x$outcome_type == "continuous") "mean" else
      names(x$estimate)
    cat(if (x$outcome_type == "continuous") "\nWeighted mean:\n" else
        "\nPrevalence:\n")
    print(round(tab, 4))
    cat("\n", .ci_footer(x$ci_type %||% "normal",
                         x$outcome_type != "continuous"), "\n", sep = "")
  }
  invisible(x)
}

#' @export
coef.rds_estimate <- function(object, ...) object$estimate

#' @export
weights.rds_estimate <- function(object, ...) {
  # An actionable error, not a silent NULL: the estimate-level weights encode
  # the excluded-zeroing and the restore to the caller's row order, both done
  # during fitting, so they cannot be recomputed after the fact the way
  # weights.rds_fit() can.
  if (is.null(object$weights)) {
    stop("this estimate was fitted with weights = FALSE, so it carries no per-subject weights. Re-run rds_estimate() with weights = TRUE.",
         call. = FALSE)
  }
  object$weights
}
