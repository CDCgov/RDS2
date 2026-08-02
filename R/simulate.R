# Canonical simulation layer for RDS2.
#
# Three functions, used by every simulation in the manuscript:
#
#   generate_hcg()    builds a REALIZED homophily configuration graph and
#                     returns its edge list, following the generative process of
#                     Fellows (2019) section 4 step for step. Because each edge
#                     end is independently assigned an alter group, crawling the
#                     realized graph reproduces the HCG recruitment likelihood
#                     exactly (deferred decisions); sampling straight from theta
#                     without materializing ties is the approximation, not the
#                     reference.
#
#   rds_population()  turns an edge list, generated or observed, into the
#                     adjacency structure the sampler crawls.
#
#   sample_rds()      crawls a population. Recruits are drawn uniformly from the
#                     recruiter's unsampled neighbours, which on a configuration
#                     graph is exactly a random unused stub, so the induced group
#                     transitions follow theta and within-group selection is
#                     degree biased with edge-end depletion.
#
# Any other homophily mechanism (rewiring, block models, assortative mixing on
# an attribute) would break that correspondence and must not be substituted.

# ---------------------------------------------------------------------------
# Graph generation
# ---------------------------------------------------------------------------

#' Balanced edge-end flow for an m-group HCG
#'
#' @param edge_totals Numeric vector of per-group edge-end totals.
#' @param lambda Homophily knob. 1 is proportional (random) mixing, below 1 is
#'   assortative, above 1 is disassortative.
#' @return A symmetric matrix `F` with `rowSums(F) == edge_totals`.
#' @keywords internal
.hcg_flow <- function(edge_totals, lambda) {
  total <- sum(edge_totals)
  lambda_max <- min(total / (total - edge_totals))
  if (!is.finite(lambda) || lambda < 0) {
    stop("lambda must be a non-negative number", call. = FALSE)
  }
  if (lambda > lambda_max + 1e-8) {
    stop(sprintf(
      paste0("lambda = %g is infeasible: it makes a diagonal flow negative. ",
             "The smallest group binds, giving lambda <= %g."),
      lambda, lambda_max), call. = FALSE)
  }
  flow <- lambda * outer(edge_totals, edge_totals) / total +
    (1 - lambda) * diag(edge_totals, nrow = length(edge_totals))
  0.5 * (flow + t(flow))
}

#' Generate a realized homophily configuration graph
#'
#' Implements the HCG generative process directly: each node's edge ends are
#' independently assigned an alter group with probability `theta[k, ]`, matching
#' edge ends form reciprocated ties, and the finite-sample mismatch between the
#' `k -> l` and `l -> k` counts forms directed ties. Pass the result to
#' [rds_population()] to crawl it with [sample_rds()].
#'
#' @param group Group membership, one entry per node. Coerced to a factor; its
#'   levels are the groups.
#' @param degree Degree for each node, a positive integer vector the same length
#'   as `group`.
#' @param lambda Homophily knob. 1 is proportional mixing, below 1 assortative,
#'   above 1 disassortative. Ignored when `flow` is supplied.
#' @param flow Optional symmetric `m x m` edge-end flow matrix, used in place of
#'   `lambda` for block-structured homophily that a single knob cannot express.
#'   Its row sums must equal the per-group edge-end totals.
#' @return An object of class `hcg_graph`: a list with `edges` (a three-column
#'   matrix of `from`, `to`, and `reciprocated`), `group`, `degree`, `theta` and
#'   `flow`.
#' @examples
#' set.seed(1)
#' g <- rep(c("a", "b"), c(600, 400))
#' graph <- generate_hcg(g, rpois(1000, 5) + 1, lambda = 0.3)
#' pop <- rds_population(graph)
#' @export
generate_hcg <- function(group, degree, lambda = 1, flow = NULL) {
  grp <- as.factor(group)
  labels <- levels(grp)
  m <- length(labels)
  N <- length(grp)
  gi <- as.integer(grp)
  d <- as.numeric(degree)
  if (length(d) != N) {
    stop("`degree` and `group` must have the same length", call. = FALSE)
  }
  if (!all(is.finite(d)) || any(d < 1)) {
    stop("degrees must be finite and at least 1", call. = FALSE)
  }
  d <- as.integer(round(d))

  edge_totals <- vapply(seq_len(m), function(k) sum(d[gi == k]), numeric(1))
  if (any(edge_totals == 0)) {
    stop("every group must contain at least one node", call. = FALSE)
  }
  if (is.null(flow)) {
    flow <- .hcg_flow(edge_totals, lambda)
  } else {
    flow <- as.matrix(flow)
    if (nrow(flow) != m || ncol(flow) != m) {
      stop("`flow` must be m x m, with m the number of groups", call. = FALSE)
    }
    if (max(abs(flow - t(flow))) > 1e-8 * max(flow)) {
      stop("`flow` must be symmetric", call. = FALSE)
    }
    rs <- rowSums(flow)
    if (max(abs(rs - edge_totals)) > 1e-6 * max(edge_totals)) {
      warning("`flow` row sums do not match the edge-end totals; rescaling ",
              "rows to match", call. = FALSE)
      flow <- 0.5 * (flow * (edge_totals / rs) +
                       t(flow * (edge_totals / rs)))
    }
  }
  theta <- flow / rowSums(flow)

  # Each node's edge ends are independently assigned an alter group. A
  # multinomial draw per node is exactly d_i independent theta[k, ] draws.
  stub_counts <- matrix(0L, nrow = N, ncol = m)
  for (k in seq_len(m)) {
    rows <- which(gi == k)
    stub_counts[rows, ] <- t(vapply(d[rows],
                                    function(di) stats::rmultinom(1, di, theta[k, ]),
                                    integer(m)))
  }

  # pool[[k]][[l]] holds node ids repeated once per k -> l edge end.
  pool <- lapply(seq_len(m), function(k) {
    rows <- which(gi == k)
    lapply(seq_len(m), function(l) rep(rows, stub_counts[rows, l]))
  })

  from <- integer(0); to <- integer(0); recip <- logical(0)
  add_edges <- function(a, b, v) {
    from <<- c(from, a); to <<- c(to, b); recip <<- c(recip, rep(v, length(a)))
  }
  shuffle <- function(x) if (length(x) > 1L) sample(x) else x
  biased_pick <- function(k, size) {
    rows <- which(gi == k)
    if (!length(rows) || size < 1L) return(integer(0))
    rows[sample.int(length(rows), size, replace = TRUE, prob = d[rows])]
  }

  # Match k -> l edge ends against l -> k edge ends; the mismatch is left over
  # and becomes a directed tie.
  for (k in seq_len(m)) {
    for (l in seq_len(m)) {
      if (l <= k) next
      a <- shuffle(pool[[k]][[l]]); b <- shuffle(pool[[l]][[k]])
      nab <- min(length(a), length(b))
      if (nab > 0L) add_edges(a[seq_len(nab)], b[seq_len(nab)], TRUE)
      if (length(a) > nab) {
        left <- a[(nab + 1L):length(a)]
        add_edges(left, biased_pick(l, length(left)), FALSE)
      }
      if (length(b) > nab) {
        left <- b[(nab + 1L):length(b)]
        add_edges(left, biased_pick(k, length(left)), FALSE)
      }
    }
  }
  # Within-group edge ends match among themselves.
  for (k in seq_len(m)) {
    a <- shuffle(pool[[k]][[k]])
    npair <- length(a) %/% 2L
    if (npair > 0L) add_edges(a[seq_len(npair)], a[npair + seq_len(npair)], TRUE)
    if (length(a) %% 2L == 1L) {
      add_edges(a[length(a)], biased_pick(k, 1L), FALSE)
    }
  }

  keep <- from != to
  edges <- cbind(from = from[keep], to = to[keep],
                 reciprocated = as.integer(recip[keep]))

  structure(list(edges = edges, group = grp, degree = d,
                 theta = structure(theta, dimnames = list(labels, labels)),
                 flow = structure(flow, dimnames = list(labels, labels))),
            class = "hcg_graph")
}

#' @export
print.hcg_graph <- function(x, ...) {
  cat("HCG graph\n")
  cat("  nodes =", length(x$group), " groups =", nlevels(x$group), "\n")
  cat("  edges =", nrow(x$edges),
      sprintf("(%.1f%% reciprocated)",
              100 * mean(x$edges[, "reciprocated"] > 0)), "\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# Population structure
# ---------------------------------------------------------------------------

#' Prepare a graph for RDS sampling
#'
#' Builds the adjacency structure [sample_rds()] crawls. Works on a graph from
#' [generate_hcg()] or on an observed edge list.
#'
#' @param edges An `hcg_graph`, or a matrix or data frame of edges. Two columns
#'   are read as undirected ties; a third column marks reciprocation, so that a
#'   non-reciprocated tie can be traversed only from the first column to the
#'   second.
#' @param group Group membership, one entry per node. Taken from `edges` when
#'   that is an `hcg_graph`.
#' @param degree Reported degree per node, which is what a respondent reports and
#'   may exceed the realized recruitable degree. Taken from `edges` when that is
#'   an `hcg_graph`; defaults to the recruitable degree otherwise.
#' @return An object of class `rds_population`.
#' @export
rds_population <- function(edges, group = NULL, degree = NULL) {
  if (inherits(edges, "hcg_graph")) {
    if (is.null(group)) group <- edges$group
    if (is.null(degree)) degree <- edges$degree
    theta <- edges$theta; flow <- edges$flow
    edges <- edges$edges
  } else {
    theta <- NULL; flow <- NULL
  }
  if (is.null(group)) stop("`group` is required", call. = FALSE)
  grp <- as.factor(group)
  N <- length(grp)
  edges <- as.matrix(edges)
  if (ncol(edges) == 2L) {
    edges <- cbind(edges, 1L)
  } else if (ncol(edges) != 3L) {
    stop("`edges` must have two or three columns", call. = FALSE)
  }
  storage.mode(edges) <- "integer"
  keep <- !is.na(edges[, 1]) & !is.na(edges[, 2]) & edges[, 1] != edges[, 2]
  edges <- edges[keep, , drop = FALSE]
  if (nrow(edges) && (min(edges[, 1:2]) < 1L || max(edges[, 1:2]) > N)) {
    stop("edge indices must lie in 1:length(group)", call. = FALSE)
  }

  # Traversable ties: out-ties always, in-ties only when reciprocated.
  rc <- edges[, 3] > 0L
  src <- c(edges[, 1], edges[rc, 2])
  dst <- c(edges[, 2], edges[rc, 1])
  neighbors <- split(dst, factor(src, levels = seq_len(N)))
  neighbors <- lapply(neighbors, function(x) unique(as.integer(x)))
  names(neighbors) <- NULL
  recruitable <- vapply(neighbors, length, integer(1))

  if (is.null(degree)) {
    degree <- recruitable
  } else {
    degree <- as.numeric(degree)
    if (length(degree) != N) {
      stop("`degree` must have one entry per node", call. = FALSE)
    }
  }
  tab <- table(grp)
  structure(list(
    neighbors = neighbors,
    degree = recruitable,
    reported_degree = degree,
    group = grp,
    N = N,
    truth = setNames(as.numeric(tab) / N, levels(grp)),
    mean_degree = setNames(
      vapply(levels(grp), function(g) mean(degree[grp == g]), numeric(1)),
      levels(grp)),
    theta = theta, flow = flow
  ), class = "rds_population")
}

#' @export
print.rds_population <- function(x, ...) {
  cat("RDS population\n")
  cat("  N =", x$N, " groups =", nlevels(x$group), "\n")
  cat("  mean recruitable degree =", round(mean(x$degree), 3), "\n")
  cat("  prevalence:", paste(sprintf("%.4f", x$truth), collapse = " "), "\n")
  invisible(x)
}

# ---------------------------------------------------------------------------
# The sampler
# ---------------------------------------------------------------------------

#' Simulate an RDS sample by crawling a population graph
#'
#' Seeds are drawn under `seed_design`, then recruitment proceeds in continuous
#' time: each sampled subject waits an exponential interval before recruiting,
#' and recruits a uniformly random unsampled neighbour. A subject may recruit at
#' most `coupons` times. When no eligible recruiter remains, a fresh seed is
#' drawn, matching field practice.
#'
#' Drawing a uniformly random unsampled neighbour is exactly drawing a random
#' unused edge end, so on a graph from [generate_hcg()] the group transitions
#' follow `theta` and within-group selection is degree biased with edge-end
#' depletion. That is the HCG recruitment likelihood.
#'
#' @param population An `rds_population` from [rds_population()].
#' @param n Target sample size.
#' @param n_seeds Number of initial seeds. Ignored when `seeds` is given.
#' @param coupons Maximum recruits per subject. Use `Inf` for no cap.
#' @param seed_design How seeds are selected. `"degree"` draws degree-biased
#'   convenience seeds; `"srs"` draws them by simple random sampling; `"ppd"`
#'   draws them with probability proportional to degree; `"group"` draws each
#'   seed from `seed_group` with probability `seed_prop` and degree-biased from
#'   the remaining groups otherwise; `"fixed"` uses `seeds` exactly.
#' @param seeds Node indices to use as seeds. Supplying them selects
#'   `seed_design = "fixed"`.
#' @param seed_group Group label or index favoured by `seed_design = "group"`.
#' @param seed_prop Probability that a `"group"` seed comes from `seed_group`.
#'   The proportional-mixing value is that group's share of the population, so
#'   values above it bias recruitment toward the group and values below it away.
#' @param activity Optional numeric vector of relative recruitment activity by
#'   group, giving differential activity. Recycled to the number of groups.
#' @param report_degree If `TRUE` (default) the `degree` column is the reported
#'   degree; if `FALSE` it is the realized recruitable degree.
#' @return A data frame with columns `id`, `recruiter_id`, `degree`, `outcome`,
#'   `time`, and `seed_weight` (`NA` off seeds, and `NA` throughout for designs
#'   that carry no design weight). Attributes `n_reseeds`, `population_size` and
#'   `seed_design` are attached.
#' @examples
#' set.seed(1)
#' g <- rep(c("a", "b"), c(600, 400))
#' pop <- rds_population(generate_hcg(g, rpois(1000, 5) + 1, lambda = 0.3))
#' head(sample_rds(pop, n = 200, n_seeds = 5))
#' @export
sample_rds <- function(population, n, n_seeds = 10, coupons = 3,
                       seed_design = c("degree", "srs", "ppd", "group", "fixed"),
                       seeds = NULL, seed_group = NULL, seed_prop = 1,
                       activity = NULL, report_degree = TRUE) {
  if (!inherits(population, "rds_population")) {
    stop("`population` must come from rds_population()", call. = FALSE)
  }
  seed_design <- if (!is.null(seeds) && missing(seed_design)) "fixed" else
    match.arg(seed_design)
  if (seed_design == "fixed" && is.null(seeds)) {
    stop("seed_design = \"fixed\" needs `seeds`", call. = FALSE)
  }
  nb <- population$neighbors
  grp <- population$group
  gi <- as.integer(grp)
  N <- population$N
  m <- nlevels(grp)
  deg_report <- if (report_degree) population$reported_degree else
    population$degree
  n <- as.integer(n)
  if (n < 1L || n > N) stop("n must lie in 1:N", call. = FALSE)

  if (seed_design == "fixed") {
    seeds <- as.integer(seeds)
    if (anyNA(seeds) || any(seeds < 1L) || any(seeds > N) ||
        anyDuplicated(seeds)) {
      stop("`seeds` must be distinct node indices in 1:N", call. = FALSE)
    }
    n_seeds <- length(seeds)
  }
  n_seeds <- as.integer(n_seeds)
  if (n_seeds < 1L || n_seeds > n) stop("n_seeds must lie in 1:n", call. = FALSE)

  gact <- rep(1, m)
  if (!is.null(activity)) {
    gact <- rep_len(as.numeric(activity), m)
    if (any(!is.finite(gact)) || any(gact <= 0)) {
      stop("`activity` must be positive and finite", call. = FALSE)
    }
  }

  focal <- NULL
  if (seed_design == "group") {
    if (is.null(seed_group)) {
      stop("seed_design = \"group\" needs `seed_group`", call. = FALSE)
    }
    focal <- if (is.character(seed_group)) match(seed_group, levels(grp)) else
      as.integer(seed_group)
    if (is.na(focal) || focal < 1L || focal > m) {
      stop("unknown `seed_group`", call. = FALSE)
    }
    if (!is.finite(seed_prop) || seed_prop < 0 || seed_prop > 1) {
      stop("`seed_prop` must lie in [0, 1]", call. = FALSE)
    }
    if (m < 2L && seed_prop < 1) {
      stop("seed_prop < 1 needs more than one group", call. = FALSE)
    }
  }

  # Per-node selection weight within whichever pool a seed is drawn from.
  # No fall-through: an unmatched design name must error, not silently draw
  # uniform (the renamed "pps" arm did exactly that for one commit).
  base_w <- switch(seed_design,
    degree = population$degree,
    group  = population$degree,
    ppd    = population$degree,
    srs    = rep(1, N),
    fixed  = rep(1, N),
    stop("unhandled seed_design: ", seed_design))
  if (all(base_w <= 0)) base_w <- rep(1, N)

  sampled <- logical(N)
  sid <- integer(n); rid <- integer(n); stime <- numeric(n)
  rcount <- integer(n); pending <- rep(NA_real_, n)
  nfill <- 0L; n_reseeds <- 0L; clock <- 0

  draw_from <- function(pool) {
    avail <- pool[!sampled[pool]]
    if (!length(avail)) return(NA_integer_)
    p <- base_w[avail]
    if (sum(p) <= 0) p <- rep(1, length(avail))
    if (length(avail) == 1L) avail else
      avail[sample.int(length(avail), 1L, prob = p)]
  }
  all_nodes <- seq_len(N)
  focal_nodes <- if (is.null(focal)) NULL else which(gi == focal)
  other_nodes <- if (is.null(focal)) NULL else which(gi != focal)
  draw_seed <- function() {
    if (seed_design != "group") return(draw_from(all_nodes))
    # Each seed comes from the focal group with probability seed_prop.
    if (stats::runif(1) < seed_prop) {
      s <- draw_from(focal_nodes)
      if (!is.na(s)) return(s)
      return(draw_from(other_nodes))
    }
    s <- draw_from(other_nodes)
    if (!is.na(s)) return(s)
    draw_from(focal_nodes)
  }
  add <- function(node, recr, tm) {
    sampled[node] <<- TRUE
    nfill <<- nfill + 1L
    sid[nfill] <<- node; rid[nfill] <<- recr; stime[nfill] <<- tm
    pending[nfill] <<- tm + stats::rexp(1) / gact[gi[node]]
  }

  for (s in seq_len(n_seeds)) {
    sd <- if (seed_design == "fixed") seeds[s] else draw_seed()
    if (is.na(sd)) break
    clock <- clock + 1e-9
    add(sd, -1L, clock)
  }

  while (nfill < n) {
    live <- which(!is.na(pending[seq_len(nfill)]) &
                    rcount[seq_len(nfill)] < coupons)
    if (length(live)) {
      has_alter <- vapply(live, function(j) {
        nbj <- nb[[sid[j]]]
        length(nbj) > 0L && any(!sampled[nbj])
      }, logical(1))
      pending[live[!has_alter]] <- NA_real_
      live <- live[has_alter]
    }
    if (!length(live)) {
      # Dead frontier: start a fresh chain, as a field study would.
      sd <- if (seed_design == "fixed") NA_integer_ else draw_seed()
      if (is.na(sd)) break
      clock <- max(clock, max(stime[seq_len(nfill)])) + 1
      add(sd, -1L, clock)
      n_reseeds <- n_reseeds + 1L
      next
    }
    j <- live[which.min(pending[live])]
    tm <- pending[j]
    clock <- max(clock, tm)
    recr <- sid[j]
    unsamp <- nb[[recr]][!sampled[nb[[recr]]]]
    pick <- if (length(unsamp) == 1L) unsamp else
      unsamp[sample.int(length(unsamp), 1L)]
    add(pick, recr, tm)
    rcount[j] <- rcount[j] + 1L
    pending[j] <- if (rcount[j] >= coupons) NA_real_ else
      tm + stats::rexp(1) / gact[gi[recr]]
  }

  k <- seq_len(nfill)
  is_seed <- rid[k] == -1L
  seed_weight <- rep(NA_real_, nfill)
  if (seed_design %in% c("srs", "ppd")) {
    drawn <- sid[k][is_seed]
    w <- if (seed_design == "srs") {
      # Equal probability, so the design weights are equal and Kish
      # normalization sends them all to 1.
      rep(1, length(drawn))
    } else {
      # Seeds are drawn one at a time WITHOUT replacement with probability
      # proportional to degree, which is successive sampling. The inclusion
      # probability is therefore NOT proportional to degree: that holds only
      # for the first draw, and the high-degree units deplete as seeds
      # accumulate. Using 1/d as the weight is a first-draw approximation that
      # is fine while the seeds are a negligible share of the population and
      # degrades as that share grows.
      #
      # ss_inclusion_weights() computes the exact quantity, so use it. Its
      # $weights are 1/inclusion, evaluated per element of sample_degree.
      pool <- which(base_w > 0)
      tb <- table(base_w[pool])
      if (length(drawn) < length(pool) && length(tb) > 0) {
        ss_inclusion_weights(base_w[drawn],
                             as.numeric(names(tb)), as.numeric(tb),
                             n = length(drawn))$weights
      } else {
        # Degenerate: a census of the pool, where every inclusion is 1.
        rep(1, length(drawn))
      }
    }
    # Kish normalization: the weights total the effective sample size, which is
    # what the estimator's seed likelihood expects.
    seed_weight[is_seed] <- w * sum(w) / sum(w^2)
  }

  out <- data.frame(
    id = as.character(sid[k]),
    recruiter_id = ifelse(is_seed, "seed", as.character(rid[k])),
    degree = deg_report[sid[k]],
    outcome = factor(levels(grp)[gi[sid[k]]], levels = levels(grp)),
    time = stime[k],
    seed_weight = seed_weight,
    stringsAsFactors = FALSE
  )
  attr(out, "n_reseeds") <- n_reseeds
  attr(out, "population_size") <- N
  attr(out, "seed_design") <- seed_design
  out
}
