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
#' \code{RDS::gile.ss.weights}, solved as a damped fixed point instead of by
#' a fixed odd number of undamped, simulation-noisy passes.
#'
#' Compared to the retired per-group successive-sampling NPMLE: this
#' estimator is design-based
#' (per-class Hajek), not likelihood-based. It is the recommended choice for
#' heavy-tailed degree distributions at small sampling fraction, where the
#' NPMLE is downward-biased on mean degree because a large share of edge-end
#' mass sits at unsampled degree values (SS_MLE_SOLVER.md section 9.2-9.4).
#' On well-behaved and on gapped degree distributions the two agree; the MC
#' Gile implementation's limit-cycle failures on gapped distributions do not
#' occur here.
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
#'   sub-millisecond and accurate to ~1e-6 relative, see
#'   SS_WEIGHTS_ACCURACY.md) or \code{"exact"} (exact binomial convolution;
#'   counts are rounded to integers each pass, and each pass is orders of
#'   magnitude slower).
#' @param tol Convergence tolerance, in PERSONS: converged when the undamped
#'   fixed-point update moves no class count by more than \code{tol}.
#'   \code{ss_inclusion_normal} accepts real-valued counts (2026-07-22), so
#'   the map is smooth and converges to machine-level fixed points in tens of
#'   iterations; the default is far below statistical error.
#' @param max_iterations Iteration cap.
#' @param damping Initial damping factor in (0, 1]; adapted automatically
#'   (reduced when the residual grows, grown when it contracts).
#' @param start Optional warm start: per-class population counts aligned to
#'   `sort(unique(degrees))` (e.g. `population_count` from a previous fit of
#'   the same sample at a nearby population size — the block-B outer loop of
#'   `hcg_exact` is the intended caller). Rescaled to sum to
#'   `population_size`. Default: the VH (inverse-degree) shape.
#'
#' @details Admissibility is enforced by clipping: every iterate satisfies
#'   \eqn{K_d \ge n_d} (a class's population count can never be below its
#'   sample count — the constraint the NPMLE enforced through its likelihood
#'   domain). Each fixed-point target is projected onto the constrained
#'   simplex by an active-set clip-and-renormalize: bound classes sit at
#'   their sample-count floor, free classes are rescaled so the total stays
#'   \code{population_size}. The constrained problem is always feasible
#'   (the floors sum to \eqn{n \le N}), so unlike the block-A transition
#'   fit there is no refusal case. Where no floor binds the fixed point is
#'   unchanged.
#' @return A list:
#'   \item{degree_value, population_count}{the fitted degree classes and
#'     (real-valued) population counts, summing to \code{population_size},
#'     with every class at or above its sample count (\eqn{K_d \ge n_d}).}
#'   \item{mean_degree}{total fitted edge-ends / N.}
#'   \item{inclusion}{per-class \emph{model} inclusion probabilities
#'     \eqn{\pi_d(K)} from \code{ss_inclusion_normal} at the fitted K —
#'     the successive-sampling model's description of the design (use for
#'     simulation or SEs). On floor classes this stays below the effective
#'     inclusion probability \eqn{n_d/K_d = 1}; the ratio
#'     \eqn{(K_d/n_d)\,\pi_d} is 1 on interior classes and > 1 exactly
#'     where admissibility binds.}
#'   \item{weights}{per input unit, the representation weight
#'     \eqn{K_{d_i}/n_{d_i}} — coherent with \code{population_count} by
#'     construction (Hajek-weighting the sample reproduces
#'     \code{mean_degree} exactly). At an interior fixed point this equals
#'     \code{1/inclusion} (the expected-sample-size identity
#'     \eqn{\sum_d K_d \pi_d(K) = n} forces the Hajek normalizer to 1);
#'     the two differ only on floor classes, where the representation
#'     weight is 1 (a fully-enumerated class weights as a census).}
#'   \item{iterations, converged, residual, damping}{iteration diagnostics.}
#'   \item{calibration}{sum(K * pi) / n; ~1 up to quadrature error by the
#'     expected-sample-size identity (holds for any K, clipped or not) —
#'     a check on the inclusion-probability computation, not on the fit.}
#'   \item{n_at_floor}{number of classes clipped to their sample-count
#'     floor (replaces the pre-clipping \code{n_below_sample} diagnostic;
#'     nonzero only near census).}
#'   \item{degrees, population_size, recipe}{the inputs and settings this fit
#'     was produced under. `rds_estimate(method = "ss")` reads them, so that bootstrapping
#'     refits the same estimator on each replicate rather than a
#'     default-configured one.}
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
                           tol = 1e-4,
                           max_iterations = 2000L,
                           damping = 0.5,
                           start = NULL,
                           nodes = NULL) {
  .e <- parent.frame()          # eager: parent.frame() forced inside .getvar
  degrees <- .getvar(substitute(degrees), data, .e, "degree", "degrees")
  # Named `inclusion`, not `method`: rds_estimate(method = c("hcg", "ss"))
  # owns the word "method" for estimator choice, and this option must remain
  # reachable through its `...`.
  inclusion <- match.arg(inclusion)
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
  cls <- sort(unique(degrees))
  nd <- as.numeric(table(factor(degrees, levels = cls)))

  # The call's own settings, carried on the fit. The method = "ss" branch of
  # rds_estimate() reads them so
  # that bootstrapping refits the SAME estimator on each replicate rather than
  # a default-configured one; `degrees` is kept because the HCG generator that
  # drives that bootstrap needs the degree vector and the SS fit is the only
  # thing that saw it.
  recipe <- list(kind = "ss", population_size = N, inclusion = inclusion,
                 tol = tol, max_iterations = max_iterations,
                 damping = damping, nodes = nodes)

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
