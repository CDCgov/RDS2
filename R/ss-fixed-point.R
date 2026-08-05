# Deterministic self-consistent (Hajek) estimator of the population degree
# distribution under successive sampling -- Gile's estimating equation with
# the Monte Carlo inner loop replaced by the deterministic Normal/Edgeworth
# inclusion probabilities and the fixed number of undamped passes replaced by
# an adaptively damped iteration run to convergence.
#
# Rationale (SS_MLE_SOLVER.md section 9): E[n_d] = K_d * pi_d(K) for EVERY
# degree class, so n_d / pi_d is per-class design-unbiased -- including, in
# expectation over samples, for the mass this sample happened to miss. Unlike
# the likelihood route there is no global objective coupling the classes
# through the total edge-ends E, hence no pressure toward small E: this is
# what makes the estimator robust exactly where the NPMLE fails (heavy tails
# at small sampling fraction), while the damping removes the period-2 limit
# cycle of the shipped Monte Carlo alternation (studies/contra_gile).

#' Self-consistent successive-sampling degree-distribution estimator
#'
#' Solves Gile's SS estimating equation
#' \deqn{K_d = N \frac{n_d/\pi_d(K)}{\sum_e n_e/\pi_e(K)}}
#' where \eqn{\pi_d(K)} is the per-class inclusion probability under
#' \code{length(degrees)} PPSWOR draws from population \code{K}, computed
#' deterministically (no Monte Carlo). This is the estimand of
#' \code{RDS::gile.ss.weights}, solved here as a damped fixed point.
#'
#' The estimator is design-based -- a per-class Hajek ratio -- so it needs no
#' likelihood and makes no assumption about the shape of the degree
#' distribution.
#'
#' @param degrees Sampled degrees (order irrelevant; the estimating equation
#'   uses only the per-degree tallies).
#' @param population_size Known (or currently assumed) population size N.
#' @param data Optional data frame that the variable arguments are resolved
#'   against. Absent, or lacking the named column, they resolve in the caller,
#'   which is the raw-vector call style.
#' @param nodes Number of quadrature nodes for the `"normal"` kernel;
#'   `NULL` uses its default.
#' @param inclusion How to compute the inclusion probabilities:
#'   \code{"normal"} (fast Normal/Edgeworth approximation, default;
#'   sub-millisecond and accurate to ~1e-6 relative) or
#'   \code{"exact"} (exact binomial convolution;
#'   counts are rounded to integers each pass, and each pass is orders of
#'   magnitude slower).
#' @param tol Convergence tolerance, in PERSONS: converged when the undamped
#'   fixed-point update moves no class count by more than \code{tol}.
#'   The default is far below statistical error.
#' @param max_iterations Iteration cap.
#' @param damping Initial damping factor in (0, 1]; adapted automatically
#'   (reduced when the residual grows, grown when it contracts).
#' @param start Optional warm start: per-class population counts aligned to
#'   `sort(unique(degrees))` (e.g. `population_count` from a previous fit of
#'   the same sample at a nearby population size — the block-B outer loop of
#'   `hcg_exact` is the intended caller). Rescaled to sum to
#'   `population_size`. Default: the VH (inverse-degree) shape.
#' @param seeds Optional logical vector, one entry per element of `degrees`,
#'   marking which rows are seeds. Seeds are not successive-sampling draws:
#'   with `seeds` given, the estimating equation runs on the recruit tallies
#'   at `sum(!seeds)` draws from the seed-depleted pool, and the seeds enter
#'   the fitted table exactly (their observed occupancy is added back, so
#'   `population_count` can never fall below the observed combined
#'   seed + recruit degree distribution). `NULL` (the default) reproduces the
#'   historical behaviour, which treats every row as a draw.
#' @param seed_weights Optional design weights for the seeds: a vector of
#'   length `length(degrees)`, positive on seed rows and `NA` elsewhere.
#'   Supplying them switches the solver to the joint dual-frame estimating
#'   equation: every unit's inclusion is
#'   \eqn{\pi = \pi_T + (1-\pi_T)\pi_R'}, the seed channel from the design
#'   weights (Hajek-scaled) and the recruitment channel from the depleted
#'   pool, iterated to self-consistency. Omitted, seeds are conditioned on
#'   (\eqn{\pi_T \in \{0,1\}}), which is the same formula at its boundary.
#' @param seed_design Declared seed design, `"srs"` or `"ppd"` (probability
#'   proportional to degree), used to shape the recruits' imputed seed
#'   channel. `NULL` (the default) assumes `"srs"`: the flat aggregate
#'   imputation is exactly the srs form. Declare `"ppd"` for degree-biased
#'   seed designs, where the flat shape misallocates the channel once seeds
#'   are a material share of the sample.
#' @param seed_rate Optional scalar overriding the imputed seed-channel rate,
#'   for callers (block B) whose group is a slice of a larger design: the
#'   flat probability under `"srs"`/undeclared, or the per-degree rate
#'   \eqn{n_s/(N\bar d)} under `"ppd"`. Default: computed from this call's
#'   own sample.
#' @param seed_scale Optional scalar pinning the seeds' Hajek numerator,
#'   the companion to `seed_rate` for the same block-B callers: it fixes the
#'   total the seed channel is scaled to instead of deriving it from this
#'   call's own sample. Default: derived.
#'
#' @details Admissibility is enforced by clipping: every iterate satisfies
#'   \eqn{K_d \ge n_d} (a class's population count can never be below its
#'   sample count). Each fixed-point target is projected onto the constrained
#'   simplex by an active-set clip-and-renormalize: bound classes sit at
#'   their sample-count floor, free classes are rescaled so the total stays
#'   \code{population_size}. The constrained problem is always feasible,
#'   since the floors sum to \eqn{n \le N}. Where no floor binds the fixed
#'   point is unchanged.
#' @return A list:
#'   \item{degree_value, population_count}{the fitted degree classes and
#'     (real-valued) population counts, summing to \code{population_size},
#'     with every class at or above its sample count (\eqn{K_d \ge n_d}).
#'     With \code{seeds}, \code{population_count} \eqn{= K' + S}: the pool fit
#'     plus the seeds' observed occupancy, added exactly, so the table can
#'     never fall below the observed combined seed + recruit distribution.}
#'   \item{seed_count}{with \code{seeds} only: the observed seed tally per
#'     class (\code{S} above). \code{population_count - seed_count} is the
#'     fitted pool.}
#'   \item{mean_degree}{total fitted edge-ends / N. With \code{seeds} this
#'     is the edge-end identity \eqn{(\sum_d d K'_d + \sum_{seeds} d_i)/N}:
#'     the seeds contribute their known degrees to the numerator and
#'     themselves to the denominator.}
#'   \item{inclusion}{per-class inclusion probabilities. WITHOUT
#'     \code{seeds}: \eqn{\pi_d(K)} at the fitted K, the successive-sampling
#'     model's description of the design. WITH \code{seeds}: the RECRUIT
#'     channel \eqn{\pi'_R} per class, evaluated on the depleted pool at
#'     \code{sum(!seeds)} draws. In neither case is this a unit's combined
#'     inclusion — for that use the per-subject \code{pi}. Do not build
#'     weights from this field.}
#'   \item{pi, pi_T, pi_recruit}{with \code{seeds} only, per input unit:
#'     the combined inclusion \eqn{\pi = \pi_T + (1-\pi_T)\pi'_R} and its
#'     two channels. Unseeded (conditioning), \code{pi_T} is 1 on seeds and
#'     0 elsewhere, so \code{pi} is exactly 1 on seeds; a seed's
#'     \code{pi_recruit} is its add-one-back recruitment channel (the pool
#'     with its own unit restored). [rds_weights()] reads these off HCG
#'     fits rather than re-deriving anything.}
#'   \item{weights}{per input unit. Without \code{seeds}: the representation
#'     weight \eqn{K_{d_i}/n_{d_i}}, coherent with \code{population_count}
#'     by construction. With \code{seeds}, unseeded: the pool representation
#'     weight \eqn{K'_{d_i}/n^B_{d_i}} on recruits and exactly 1 on seeds
#'     (a conditioned seed is a certainty unit and represents itself), total
#'     \code{population_size}. With \code{seed_weights}: \eqn{1/\pi},
#'     Hajek-scaled to \code{population_size}. Exception: a degenerate fit
#'     with no recruits has no pool to carry the remaining mass, so the
#'     unseeded weights are 1 per seed and total \eqn{m}, not N (flagged by
#'     \code{recipe$degenerate}).}
#'   \item{iterations, converged, residual, damping}{iteration diagnostics.}
#'   \item{calibration}{sum(K * pi) / n (with \code{seeds}: pool counts,
#'     recruit draws); ~1 up to quadrature error by the
#'     expected-sample-size identity (holds for any K, clipped or not) —
#'     a check on the inclusion-probability computation, not on the fit.}
#'   \item{n_at_floor}{number of classes clipped to their sample-count
#'     floor (with \code{seeds}: pool classes at their recruit-count
#'     floor); nonzero only near census.}
#'   \item{seeds, seed_weights, degrees, population_size, recipe}{the inputs
#'     and settings this fit was produced under (\code{seed_weights} as
#'     resolved: generated from a declared design when not supplied, `NULL`
#'     when conditioning). \code{recipe} records
#'     \code{seeds_aware}, \code{seeds_conditioned}, \code{seeded},
#'     \code{n_seeds} and \code{seed_design}.
#'     `rds_estimate(method = "ss")` reads them, so that bootstrapping
#'     refits the same estimator on each replicate rather than a
#'     default-configured one, and refuses a supplied fit that is not
#'     seeds-aware.}
#' @examples
#' data(rdsmadrona)
#' fit <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000)
#' fit$mean_degree                       # successive-sampling mean degree
#' length(rdsmadrona$degree) / sum(1 / rdsmadrona$degree)   # the VH limit
#' sum(fit$population_count)             # recovers the population size
#' @export
ss_fixed_point <- function(degrees,
                           data = NULL,
                           population_size,
                           inclusion = c("normal", "exact"),
                           seeds = NULL,
                           seed_design = if (is.null(seed_weights)) "convenience" else "srs",
                           seed_weights = NULL,
                           seed_rate = NULL,
                           seed_scale = NULL,
                           tol = 1e-4,
                           max_iterations = 2000L,
                           damping = 0.5,
                           start = NULL,
                           nodes = NULL) {
  degrees <- .getvar(enquo(degrees), data, "degree", "degrees")
  # Named `inclusion`, not `method`: rds_estimate(method = c("hcg", "ss"))
  # owns the word "method" for estimator choice, and this option must remain
  # reachable through its `...`.
  inclusion <- match.arg(inclusion)
  # Kept pre-materialization for the recipe: NULL means "the default", and
  # the bootstrap refit layer must distinguish a chosen 128 from a defaulted
  # one -- refits drop to 64 nodes only when the user never chose.
  nodes_arg <- nodes
  if(is.null(nodes))
    nodes <- 128
  stopifnot(
    length(degrees) > 0,
    all(is.finite(degrees)),
    all(degrees > 0),
    is.finite(population_size),
    damping > 0, damping <= 1
  )
  n <- length(degrees)
  if (population_size < n) {
    stop("population_size is smaller than the number sampled")
  }
  N <- as.numeric(population_size)

  if (is.null(seeds) && !is.null(seed_weights)) {
    stop("seed_weights was supplied without `seeds`: the solver cannot know ",
         "which rows the weights belong to.", call. = FALSE)
  }

  # `degrees` is a plain vector here (resolved above), so seed_design can be
  # forced now. The convenience form generates the weights a declared design
  # implies; supplied weights pass through untouched. See seed-design.R.
  seed_design <- .check_seed_design(seed_design, seed_weights)
  if (!is.null(seeds)) {
    seed_weights <- .seed_weights_from_design(seed_weights, degrees, seeds,
                                              seed_design, N)
  } else if (.seed_design_is_weighted(seed_design)) {
    stop("seed_design = \"", seed_design, "\" declares how the seeds were ",
         "drawn, but `seeds` was not supplied, so the solver does not know ",
         "which rows are seeds.", call. = FALSE)
  }
  # Downstream the declaration is only the imputation SHAPE, and "fixed"
  # means there is no seed channel to shape.
  seed_design_shape <- if (.seed_design_is_weighted(seed_design)) seed_design else NULL

  # The call's own settings, carried on the fit. The method = "ss" branch of
  # rds_estimate() reads them so
  # that bootstrapping refits the SAME estimator on each replicate rather than
  # a default-configured one; `degrees` is kept because the HCG generator that
  # drives that bootstrap needs the degree vector and the SS fit is the only
  # thing that saw it. `seeds_aware` records whether the fit conditioned on a
  # seed set at all: .estimate_ss refuses a supplied fit that did not, since
  # weighting seeded data with an unconditioned fit is the pre-conditioning
  # estimator under a current name.
  recipe <- list(kind = "ss", population_size = N, inclusion = inclusion,
                 tol = tol, max_iterations = max_iterations,
                 damping = damping, nodes = nodes_arg,
                 seeds_aware = !is.null(seeds),
                 seeds_conditioned = !is.null(seeds) && is.null(seed_weights),
                 seeded = !is.null(seed_weights),
                 n_seeds = if (is.null(seeds)) NA_integer_ else
                   as.integer(sum(seeds)),
                 seed_design = seed_design_shape)

  if (!is.null(seeds)) {
    return(.ss_fixed_point_seeded(
      degrees = degrees, N = N, inclusion = inclusion, seeds = seeds,
      seed_weights = seed_weights, seed_design = seed_design_shape,
      seed_rate = seed_rate, seed_scale = seed_scale, tol = tol,
      max_iterations = max_iterations, damping = damping, start = start,
      nodes = nodes, recipe = recipe))
  }
  cls <- sort(unique(degrees))
  nd <- as.numeric(table(factor(degrees, levels = cls)))

  if (length(cls) == 1L) {
    # One class: the constraint determines everything.
    pis <- n / N
    return(list(
      degree_value = cls, population_count = N,
      mean_degree = cls,
      inclusion = stats::setNames(pis, as.character(cls)),
      weights = rep(N / n, n),
      iterations = 0L, converged = TRUE, residual = 0,
      damping = damping, calibration = 1,
      n_at_floor = as.integer(abs(N - n) < 1e-9),
      degrees = degrees, population_size = N, recipe = recipe
    ))
  }

  # Project a target onto the admissible region {K : K_d >= n_d, sum K = N}
  # (always nonempty: the floors sum to n <= N). Active-set water-filling:
  # clip violating classes to their floor, rescale the free classes to
  # absorb the remaining mass, repeat until no new class violates.
  clip_to_floors <- function(Ktar) {
    bound <- rep(FALSE, length(Ktar))
    repeat {
      free <- !bound
      mass <- N - sum(nd[bound])
      K <- Ktar
      K[bound] <- nd[bound]
      if (!any(free)) return(K)
      K[free] <- Ktar[free] * (mass / sum(Ktar[free]))
      newly <- free & (K < nd)
      if (!any(newly)) return(K)
      bound <- bound | newly
    }
  }

  incl <- function(K) {
    p <- switch(inclusion,
      normal = ss_inclusion_normal(cls, as.numeric(K), n, nodes=nodes),
      exact  = ss_inclusion_exact(cls, as.integer(pmax(round(K), 1L)), n)
    )
    pmin(pmax(as.numeric(p), 1e-12), 1)
  }

  if (!is.null(start)) {
    stopifnot(length(start) == length(cls), all(is.finite(start)),
              all(start > 0))
    # Rescale: the caller's start may sum to a different (previous) N.
    K <- N * as.numeric(start) / sum(start)
  } else {
    # VH (Hajek) warm start: exact in the n/N -> 0 limit.
    K <- N * (nd / cls) / sum(nd / cls)
  }
  # Start inside the admissible region; damped combinations of admissible
  # points stay admissible (the region is convex), so every iterate is too.
  K <- clip_to_floors(K)

  gamma <- damping
  resid <- Inf
  iterations <- 0L
  for (it in seq_len(max_iterations)) {
    iterations <- it
    pis <- incl(K)
    Ktar <- clip_to_floors(N * (nd / pis) / sum(nd / pis))
    newres <- max(abs(Ktar - K))          # persons
    if (newres < tol) { resid <- newres; break }
    # Adaptive damping: back off when the map is not contracting (this is
    # what removes the MC implementation's period-2 limit cycle), speed up
    # while it is. Converges in 10-60 iterations on every test cell now that
    # ss_inclusion_normal is smooth in the counts; no higher-order
    # acceleration needed (Anderson was tested against the earlier
    # integerized map and destabilized -- do not re-add without the
    # residual-decrease guard).
    gamma <- if (newres > resid) max(gamma * 0.7, 0.02) else min(gamma * 1.05, 1)
    resid <- newres
    K <- (1 - gamma) * K + gamma * Ktar
  }

  pis <- incl(K)
  list(
    degree_value = cls,
    population_count = K,
    mean_degree = sum(cls * K) / N,
    inclusion = stats::setNames(pis, as.character(cls)),
    # Representation weights K/n: coherent with population_count always;
    # equal to 1/inclusion at an interior fixed point (see @return).
    weights = as.numeric((K / nd)[match(degrees, cls)]),
    iterations = iterations,
    converged = resid < tol,
    residual = resid,
    damping = gamma,
    calibration = sum(K * pis) / n,
    n_at_floor = sum(K <= nd + 1e-6),
    degrees = degrees,
    population_size = N,
    recipe = recipe
  )
}

# The seeded / conditioned engine behind ss_fixed_point(seeds = ...).
#
# DELIBERATE DUAL IMPLEMENTATION, retained on measured performance grounds
# (decision 2026-08-02; supersedes the original delete-after-rebaselining
# plan). The unseeded equation has two bodies: seeds = NULL runs the legacy
# solver above, seeds = all-FALSE runs this engine at m = 0. They agree to
# machine epsilon -- pinned at 1e-12 across four shapes by the ladder rung-3
# test in test-seed-conditioning.R, which is BOTH the drift tripwire for
# this arrangement and the acceptance gate if it ever ends.
#
# Why not one body: the engine costs 1.7-1.9x per call at m = 0, measured as
# ~0.068 ms/iteration (per-subject HT expansion and the tapply class sum,
# which collapse to the legacy's O(#classes) arithmetic when weights are
# constant within class) plus ~0.2 ms fixed (the post-loop add-one-back
# kernel call and per-subject channel assembly, which nothing reads on
# unseeded intermediate fits). Block B pays that per group per outer
# iteration: a naive swap costs +15-20% on every finite-population HCG fit
# and bootstrap. Consolidation is DEFERRED, and viable only with two fast
# paths that remove exactly those costs: a class-collapse HT step for the
# equal-weight case, and lazy channel assembly. If this solver is next
# touched for other reasons, implement both and unify behind the rung-3
# gate; until then, a fix to one unseeded path almost certainly belongs in
# both, and the rung-3 test fails loudly if they drift.
#
# One estimating equation serves both regimes (SEED_CONDITIONING_PLAN2.md
# section 1). Each sampled unit has combined inclusion
#
#   pi_i = pi_T_i + (1 - pi_T_i) * pi_Rprime_i                        (C1)
#
# and the table solves the self-consistent system
#
#   w_i = 1 / pi_i(K);  K_d = class sums of w, normalized;  K_d >= n_d  (C2)
#
# with n_d counting ALL sampled subjects, seeds included, so no iterate can
# fall below the observed combined seed + recruit degree distribution.
# pi_Rprime is evaluated on the pool K' = K - S (S = observed seed occupancy),
# so the depletion lives inside the loop.
#
# Regimes differ only in pi_T. Unseeded, conditioning is the boundary case:
# a seed was drawn with certainty (pi_T = 1, a pinned unit contributing
# exactly S_d and weight 1) and a non-seed was not a seed with certainty
# (pi_T = 0), which collapses (C2) to K = S + (recruit Hajek-HT of the
# pool) -- the table form. Seeded, pi_T in (0,1) comes from the design
# weights and every unit is Hajek-rescaled together.
#
# A seed's own pi_Rprime is evaluated with its unit added back (the pool
# with +1 at seed-occupied classes, one shared second kernel call): the pool
# does not contain it, but conditional on not having been drawn as a seed it
# would be. Sharing one call across seed classes over-counts a seed's
# competitors by the OTHER seed-occupied classes' +1s, ~0.07% worst case
# (SEED_CONDITIONING_PLAN.md 4.3a); exactness would need one call per class.
# PARAMETERS. All are supplied by ss_fixed_point(), which has already
# validated and resolved them; this engine re-checks only what it can break
# on. Nothing here is user-facing, so the names are the internal ones.
#
#   degrees     numeric, one per SAMPLED subject, seeds included, all > 0.
#   N           population size this solve targets. Block B passes the
#               GROUP's target size, not the whole population -- which is why
#               anything that must be population-wide arrives separately
#               (seed_rate, seed_scale) rather than being derived from N.
#   inclusion   kernel: "normal" (quadrature) or "exact". Already matched.
#   seeds       logical, one per subject, TRUE at seeds. Non-NULL always:
#               ss_fixed_point() sends seeds = NULL to the legacy body.
#               All-FALSE is legal and is the m = 0 case rung 3 pins.
#   seed_weights NULL for the conditioned regime (pi_T in {0,1}); otherwise
#               full length, positive at every seed, NA at every non-seed.
#               The convenience form has already generated these if the
#               caller declared a design without supplying numbers.
#   seed_design NULL, "srs" or "ppd" -- the SHAPE of the recruits' imputed
#               seed channel only. "fixed" never reaches here; the caller
#               translates it to NULL, since a conditioned fit has no
#               channel to shape.
#   seed_rate   NULL, or a scalar pinning the recruits' imputed rate. NULL
#               derives it from this call's own m/N, which is right for a
#               single population and WRONG for a group slice. Block B
#               passes the global rate (E2).
#   seed_scale  NULL, or a scalar pinning the seeds' Hajek numerator as
#               sum(w over ALL seeds)/N_population, so pi_T_s = seed_scale /
#               w_s. Same reasoning as seed_rate, applied to the observed
#               side. NULL uses this call's slice, correct when the slice is
#               the whole sample. The pin is also what makes a seeded solve
#               LEGAL for a slice holding no seeds at all (see the m = 0
#               guard below).
#   tol, max_iterations, damping, start, nodes
#               iteration control, as the legacy solver. `start` is a
#               population_count vector to warm-start from, or NULL.
#   recipe      the settings list the caller built; carried onto the result
#               unchanged so a bootstrap can refit the same estimator.
#
# RETURN. One list, the same shape from all three exits (the degenerate
# no-recruit case, the single-class case, and the converged loop):
#
#   degree_value      sorted observed degree classes.
#   population_count  K, the fitted table over those classes, summing to N,
#                     never below the observed count in any class.
#   seed_count        S, the seeds' observed occupancy per class.
#   mean_degree       sum(d * K_d) / N.
#   inclusion         PER CLASS, and it is the RECRUIT channel pi_Rprime on
#                     the depleted pool -- NOT a unit's combined inclusion.
#                     Do not build weights from it.
#   pi, pi_T,         PER SUBJECT: the combined inclusion of (C1) and its two
#   pi_recruit        channels. rds_weights() reads these rather than
#                     re-deriving anything, so a fit and its weights cannot
#                     disagree.
#   weights           per subject, summing to N. Conditioned seeds are
#                     certainty units at exactly 1; seeded units are 1/pi
#                     Hajek-scaled.
#   iterations, converged, residual, damping
#                     iteration diagnostics. converged is resid < tol.
#   calibration       sum(K' * pi_Rprime) / n_B; about 1 up to quadrature
#                     error, by the expected-sample-size identity. A check on
#                     the kernel, not on the fit.
#   n_at_floor        classes sitting at their recruit-count floor; nonzero
#                     only near census.
#   seeds, seed_weights, degrees, population_size, recipe
#                     the inputs this fit was produced under. seed_weights
#                     rides on the fit so the bootstrap generator can hand
#                     the seed design to its generating fit (invariant 9).
.ss_fixed_point_seeded <- function(degrees, N, inclusion, seeds, seed_weights,
                                   seed_design, seed_rate, tol,
                                   max_iterations, damping, start, nodes,
                                   recipe, seed_scale = NULL) {
  n <- length(degrees)
  if (!is.logical(seeds) || length(seeds) != n || anyNA(seeds)) {
    stop("`seeds` must be a logical vector with one entry per degree and no NAs",
         call. = FALSE)
  }
  seeded <- !is.null(seed_weights)
  if (seeded) {
    if (length(seed_weights) != n ||
        any(is.na(seed_weights[seeds])) ||
        any(!is.na(seed_weights[!seeds]))) {
      stop("`seed_weights` must have one entry per degree: a positive weight ",
           "on every seed row and NA on every non-seed row", call. = FALSE)
    }
    w_raw <- as.numeric(seed_weights[seeds])
    if (!all(is.finite(w_raw)) || any(w_raw <= 0)) {
      stop("seed weights must be positive and finite", call. = FALSE)
    }
  }
  if (!is.null(seed_design)) {
    seed_design <- match.arg(seed_design, c("srs", "ppd"))
    recipe$seed_design <- seed_design
  }
  m <- sum(seeds)
  n_B <- n - m
  # m = 0 is legitimate (a group whose members are all recruits, or a subset
  # slice with no seeds): the pin set is empty, S = 0, and (C2) degrades to
  # the historical estimating equation while still returning the per-subject
  # channels. The SEEDED regime at m = 0 additionally needs `seed_scale`:
  # the seeds' Hajek numerator is normally computed from the slice's own
  # seeds, and with none there is nothing to scale by -- unless the caller
  # pinned it globally, which is exactly the block-B case of a seeded fit
  # whose group happens to hold no seeds. Such a group MUST stay in the
  # seeded regime: its recruits still carry the imputed seed channel at the
  # pinned global rate, and handing it to the conditioned regime instead
  # would zero that channel and weight the group under a different
  # estimating equation from its siblings.
  if (m == 0L && seeded && is.null(seed_scale)) {
    stop("seed_weights supplied but `seeds` marks no rows as seeds",
         call. = FALSE)
  }
  # The seed design is assumed "srs" unless declared otherwise: the flat
  # imputation below IS the srs form, so NULL and "srs" are the same
  # computation. Deliberately no warning on the default (settled 2026-08-02):
  # srs is the stated default assumption, not a fallback to apologize for.
  # The shape matters under degree-biased designs once seeds are a material
  # share of the SAMPLE (the population fraction cancels from the channel
  # ratio (n_s/n_B)(dbar/d)); that is what declaring "ppd" is for.

  cls <- sort(unique(degrees))
  idx <- match(degrees, cls)
  nd_all <- as.numeric(table(factor(degrees, levels = cls)))
  S <- as.numeric(table(factor(degrees[seeds], levels = cls)))
  nd_rec <- nd_all - S
  is_seed_cls <- S > 0

  # Seed channel. Seeds: Hajek under full frame coverage (assumed;
  # the coverage knob was removed 2026-08-02), N * pi_T_s = sum(w_raw) / w_s.
  # Non-seeds: the imputed rate;
  # flat under "srs"/undeclared, degree-proportional under "ppd" (recomputed
  # each pass at the current iterate's mean degree unless seed_rate pins it).
  # `seed_scale` pins the Hajek numerator over the WHOLE seed sample rather
  # than this call's slice, and is what a PER-GROUP solve needs. pi_T is a
  # property of the seed design, which never looked at the outcome, so
  # normalizing within a group would make a design probability depend on the
  # fitted y_hat. It also protects the degenerate case: a group holding one
  # seed has sum(w_g)/w_s == 1 identically, which discards that seed's design
  # weight altogether -- a seed drawn with probability 0.001 and one drawn
  # with probability 0.5 would come out the same. NULL keeps the
  # single-population behaviour, where the slice IS the whole sample.
  pi_T <- numeric(n)
  if (seeded) {
    pi_T[seeds] <- if (is.null(seed_scale)) {
      pmin(1, sum(w_raw) / (w_raw * N))
    } else {
      pmin(1, seed_scale / w_raw)
    }
  } else {
    pi_T[seeds] <- 1
  }
  flat_rate <- if (!is.null(seed_rate)) seed_rate else m / N
  pi_T_recruits <- function(dbar_iter) {
    if (!seeded) return(numeric(n_B))
    if (identical(seed_design, "ppd")) {
      r <- if (!is.null(seed_rate)) seed_rate else m / (N * dbar_iter)
      pmin(1, r * degrees[!seeds])
    } else {
      rep(pmin(1, flat_rate), n_B)
    }
  }

  # Degenerate: no recruits, no estimating equation beyond its n_B -> 0
  # limit. The seeds are the only degree information, and what is done with
  # them follows the regime:
  #
  # SEEDED: with no recruits, pi = pi_T, so the limit of the joint HT step
  # is the seeds' DESIGN-WEIGHTED (Hajek) table scaled to N. The raw tally
  # would keep the seed design's size bias -- under ppd, hubs are
  # oversampled and 1/pi_T is exactly what undoes it -- so mean_degree is
  # the weighted mean sum(w d)/sum(w), not the arithmetic one.
  #
  # UNSEEDED (conditioning): no design model exists, so the only available
  # assumption is that the unobserved N - m look like the seeds:
  # K = S * (N/m), mean_degree the arithmetic seed mean (the
  # single-seed-group rule: that seed's own degree). This is also the
  # equal-weights special case of the seeded formula. Two contracts collide
  # here and the resolution is deliberate: D1 (sum K = N) holds via the
  # scaling; the WEIGHTS contract gives way, since E1 pins a conditioned
  # seed at weight exactly 1 and there is no pool to carry the remaining
  # N - m mass, so sum(weights) = m. recipe$degenerate flags it and the
  # @return documents it.
  if (n_B == 0L) {
    recipe$degenerate <- TRUE
    if (seeded) {
      pi <- pmin(pmax(pi_T, 1e-12), 1)
      w0 <- 1 / pi
      H <- as.numeric(tapply(w0, factor(idx, levels = seq_along(cls)), sum,
                             default = 0))
      K <- N * H / sum(H)
      w <- w0 * N / sum(w0)
    } else {
      K <- S * (N / m)
      pi <- rep(1, n)
      w <- rep(1, n)
    }
    return(list(
      degree_value = cls, population_count = K, seed_count = S,
      mean_degree = sum(cls * K) / N,
      inclusion = stats::setNames(rep(0, length(cls)), as.character(cls)),
      pi = pi, pi_T = pi_T, pi_recruit = numeric(n),
      weights = w,
      iterations = 0L, converged = TRUE, residual = 0,
      damping = damping, calibration = NA_real_, n_at_floor = 0L,
      seeds = seeds, seed_weights = seed_weights,
      degrees = degrees, population_size = N, recipe = recipe
    ))
  }

  incl <- function(counts, ndraw) {
    p <- switch(inclusion,
      normal = ss_inclusion_normal(cls, as.numeric(counts), ndraw,
                                   nodes = nodes),
      exact  = ss_inclusion_exact(cls, as.integer(round(counts)), ndraw)
    )
    pmin(pmax(as.numeric(p), 0), 1)
  }
  # A seed's recruitment channel: the pool with ITS unit added back at the
  # seed-occupied classes (see the header). Only consulted for seed rows.
  incl_seed <- function(Kp) {
    K2 <- Kp
    K2[is_seed_cls] <- K2[is_seed_cls] + 1
    incl(K2, n_B)
  }

  # Project a pool target onto {Kp : Kp_d >= nd_rec_d, sum Kp = N - m}.
  clip_pool <- function(Ktar) {
    total <- N - m
    bound <- rep(FALSE, length(Ktar))
    repeat {
      free <- !bound
      mass <- total - sum(nd_rec[bound])
      K <- Ktar
      K[bound] <- nd_rec[bound]
      if (!any(free)) return(K)
      free_mass <- sum(Ktar[free])
      K[free] <- if (free_mass > 0) Ktar[free] * (mass / free_mass) else
        mass * (nd_rec[free] + 1) / sum(nd_rec[free] + 1)
      newly <- free & (K < nd_rec)
      if (!any(newly)) return(K)
      bound <- bound | newly
    }
  }

  if (length(cls) == 1L) {
    # One class: everything is determined by the counts. The pool holds
    # N - m units and the recruits are n_B equal-probability draws from it;
    # a seed's add-one-back pool holds N - m + 1.
    Kp <- N - m
    pi_R <- numeric(n)
    pi_R[!seeds] <- n_B / Kp
    pi_R[seeds] <- n_B / (Kp + 1)
    pi_T_r <- pi_T
    pi_T_r[!seeds] <- pi_T_recruits(cls)
    pi <- pmin(pmax(pi_T_r + (1 - pi_T_r) * pi_R, 1e-12), 1)
    if (!seeded) pi[seeds] <- 1
    w <- if (seeded) { w0 <- 1 / pi; w0 * N / sum(w0) } else
      ifelse(seeds, 1, Kp / n_B)
    return(list(
      degree_value = cls, population_count = N, seed_count = S,
      mean_degree = cls,
      inclusion = stats::setNames(n_B / Kp, as.character(cls)),
      pi = pi, pi_T = pi_T_r, pi_recruit = pi_R,
      weights = w,
      iterations = 0L, converged = TRUE, residual = 0,
      damping = damping, calibration = 1,
      n_at_floor = as.integer(abs(Kp - n_B) < 1e-9),
      seeds = seeds, seed_weights = seed_weights,
      degrees = degrees, population_size = N, recipe = recipe
    ))
  }

  # State: the full table K = pool + S. Initialized from `start` (a previous
  # pass's population_count; the support is stable across passes because it
  # is every observed degree) or from the VH shape on the recruit tallies.
  if (!is.null(start)) {
    stopifnot(length(start) == length(cls), all(is.finite(start)),
              all(start > 0))
    Ks <- N * as.numeric(start) / sum(start)
    Kp <- clip_pool(pmax(Ks - S, 0))
  } else {
    Kp <- clip_pool((N - m) * (nd_rec / cls) / sum(nd_rec / cls))
  }
  K <- Kp + S

  gamma <- damping
  resid <- Inf
  iterations <- 0L
  pis_pool <- NULL
  for (it in seq_len(max_iterations)) {
    iterations <- it
    Kp <- pmax(K - S, 0)
    pis_pool <- incl(Kp, n_B)
    pi_R <- pis_pool[idx]
    if (seeded) {
      pis_sc <- incl_seed(Kp)
      pi_R[seeds] <- pis_sc[idx[seeds]]
    }
    pi_T_full <- pi_T
    pi_T_full[!seeds] <- pi_T_recruits(sum(cls * K) / N)
    pi <- pmin(pmax(pi_T_full + (1 - pi_T_full) * pi_R, 1e-12), 1)
    w <- 1 / pi
    if (seeded) {
      # Joint HT: every unit's weight, Hajek-normalized to N, floored at the
      # full observed tallies (pool floors + exact S, so K_d >= n_d).
      H <- as.numeric(tapply(w, factor(idx, levels = seq_along(cls)), sum,
                             default = 0))
      Ktar_pool <- clip_pool(pmax(N * H / sum(H) - S, 0))
      Ktar <- Ktar_pool + S
    } else {
      # Conditioned: seeds are pinned (weight 1, contributing exactly S);
      # the recruit HT is Hajek-scaled to the pool mass.
      wr <- w[!seeds]
      H <- as.numeric(tapply(wr, factor(idx[!seeds], levels = seq_along(cls)),
                             sum, default = 0))
      Ktar <- clip_pool((N - m) * H / sum(H)) + S
    }
    newres <- max(abs(Ktar - K))          # persons
    if (newres < tol) { resid <- newres; break }
    # Same adaptive damping as the unseeded solver; see the comment there.
    gamma <- if (newres > resid) max(gamma * 0.7, 0.02) else min(gamma * 1.05, 1)
    resid <- newres
    K <- (1 - gamma) * K + gamma * Ktar
  }

  # Channels at the final table, for the outputs and for rds_weights, which
  # reads them off the fit rather than re-deriving anything.
  Kp <- pmax(K - S, 0)
  pis_pool <- incl(Kp, n_B)
  pis_sc <- incl_seed(Kp)
  pi_R <- pis_pool[idx]
  pi_R[seeds] <- pis_sc[idx[seeds]]
  pi_T_full <- pi_T
  pi_T_full[!seeds] <- pi_T_recruits(sum(cls * K) / N)
  pi <- pmin(pmax(pi_T_full + (1 - pi_T_full) * pi_R, 1e-12), 1)
  if (!seeded) pi[seeds] <- 1

  weights <- if (seeded) {
    w0 <- 1 / pi
    w0 * N / sum(w0)
  } else {
    # Representation weights, coherent with population_count by construction
    # (class sums reproduce K, so they total N exactly): a recruit stands for
    # its share of the fitted pool, a conditioned seed stands for itself.
    wr <- numeric(n)
    wr[!seeds] <- (Kp / pmax(nd_rec, 1))[idx[!seeds]]
    wr[seeds] <- 1
    wr
  }

  list(
    degree_value = cls,
    population_count = K,
    seed_count = S,
    mean_degree = sum(cls * K) / N,
    # The RECRUIT channel per class, at the fitted pool: pi_Rprime for a
    # non-seed. A seed's recruitment channel is the per-subject `pi_recruit`
    # (add-one-back); the combined inclusion is `pi`. This field is NOT the
    # combined inclusion and must not be used as one.
    inclusion = stats::setNames(pis_pool, as.character(cls)),
    pi = pi, pi_T = pi_T_full, pi_recruit = pi_R,
    weights = weights,
    iterations = iterations,
    converged = resid < tol,
    residual = resid,
    damping = gamma,
    calibration = sum(Kp * pis_pool) / n_B,
    n_at_floor = sum(Kp[nd_rec > 0] <= nd_rec[nd_rec > 0] + 1e-6),
    seeds = seeds,
    seed_weights = seed_weights,
    degrees = degrees,
    population_size = N,
    recipe = recipe
  )
}
