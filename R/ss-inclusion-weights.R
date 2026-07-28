# Successive-sampling (Gile SS) weights from an estimated population degree
# distribution. The population is summarized by its degree classes
# (population_degree[c], population_count[c] = K_d); the SS weight of a sampled
# unit is 1 / (its class inclusion probability under sequential PPSWOR of n
# draws). Inclusion probabilities come from ss_inclusion_exact (deterministic)
# or ss_inclusion_mc (Monte Carlo, the ported Gile approach).

#' Successive-sampling weights
#'
#' @param sample_degree Degrees of the sampled units (one per unit).
#' @param population_degree Distinct degree values of the population classes.
#' @param population_count Population count in each class (e.g. the `K` from
#'   `ss_fixed_point`). May be real-valued: passed
#'   through unrounded for `method = "normal"` (whose Normal/Edgeworth
#'   cumulants are smooth in the counts); rounded to integers only for
#'   `"exact"` (binomial convolution needs integer trials) and `"mc"`
#'   (simulation of actual units).
#' @param n Sample size (default: number of sampled units).
#' @param method "normal" (fast Normal/Edgeworth approximation, the default —
#'   sub-millisecond, bootstrap-ready), "exact" (exact binomial convolution
#'   with adaptive Gauss-Kronrod integration — the gold standard), or "mc"
#'   (Monte Carlo).
#' @param replicates Monte Carlo replicates (method = "mc").
#' @param nodes Quadrature nodes (method = "normal" only; "exact" is
#'   adaptive and chooses its own nodes).
#' @return List with `weights` (one per sampled unit, = 1 / inclusion
#'   probability), the per-class `inclusion` probabilities, and `degree`.
#' @examples
#' data(rdsmadrona)
#' sf <- ss_fixed_point(degree, data = rdsmadrona, population_size = 1000)
#' w <- ss_inclusion_weights(rdsmadrona$degree, sf$degree_value,
#'                           sf$population_count)
#' head(w$weights)
#' cor(rdsmadrona$degree, w$weights) < 0   # higher degree -> lower weight
#' @export
ss_inclusion_weights <- function(sample_degree,
                       population_degree,
                       population_count,
                       n = length(sample_degree),
                       method = c("normal", "exact", "mc"),
                       replicates = 5000L,
                       nodes = NULL) {
  method <- match.arg(method)
  stopifnot(
    length(population_degree) == length(population_count),
    all(population_degree > 0),
    n >= 1
  )
  counts <- as.numeric(population_count)
  counts[counts < 0] <- 0
  if (method != "normal") {
    # The exact convolution and the Monte Carlo draw operate on integer
    # populations; the Normal/Edgeworth path is smooth in real counts.
    counts <- as.integer(round(counts))
  }
  if (sum(counts) < n) {
    stop("population (sum of counts) is smaller than the sample size n")
  }
  
  inclusion <- switch(
    method,
    normal = if (is.null(nodes)) {
      ss_inclusion_normal(population_degree, counts, n)   # certified defaults
    } else {
      ss_inclusion_normal(population_degree, counts, n, nodes)
    },
    exact = ss_inclusion_exact(population_degree, counts, n),
    mc = ss_inclusion_mc(population_degree, counts, n, replicates)
  )
  names(inclusion) <- as.character(population_degree)

  class_index <- match(sample_degree, population_degree)
  if (anyNA(class_index)) {
    stop("sample_degree contains values not present in population_degree")
  }
  weights <- 1 / inclusion[class_index]
  list(
    weights = as.numeric(weights),
    inclusion = inclusion,
    degree = population_degree
  )
}
