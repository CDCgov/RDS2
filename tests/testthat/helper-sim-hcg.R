# Vendored verbatim from prototypes/sim_hcg_m.R so the ported batteries are
# self-contained (the original did source("sim_hcg_m.R") with a relative path).
# Phase 5 promotes this to an exported simulate_hcg(); until then it lives here
# as a test helper. Do not edit -- keep in sync with the prototype.

# m-group HCG sampling-process simulator shared by test_joint.R and ad-hoc
# comparisons. See test_joint.R header for the design.
sample_safe <- function(x, size, prob = NULL, replace = FALSE) {
  x[sample.int(length(x), size, prob = prob, replace = replace)]
}

# ---- m-group HCG sampler ---------------------------------------------------
# Population: group g has group_size[g] members with degrees drawn uniformly
# from degree_support[[g]]. Transition matrix from a balanced flow
#   F(lambda) = lambda * outer(E, E)/sum(E) + (1 - lambda) * diag(E),
# lambda = 1 proportional mixing (no homophily), small lambda = strong
# homophily; rowSums(F) = E by construction, so theta is HCG-consistent.
# Optional stress knobs (defaults reproduce the original process and RNG
# stream exactly):
#   seed_group: NULL = seeds degree-biased from the whole population;
#     an integer g = all seeds degree-biased from group g only.
#   chain_size: NULL = one recruiter pool (recruiter uniform over the whole
#     sample so far); an integer c = each seed starts a chain capped at c
#     members, and recruiters are drawn uniformly from members of unfilled
#     chains (requires n_seeds * chain_size >= n_sample).
simulate_hcg_m <- function(group_size, degree_support, lambda,
                           n_sample, n_seeds,
                           seed_group = NULL, chain_size = NULL) {
  m <- length(group_size)
  group <- rep(seq_len(m), group_size)
  # degree_support[[g]] is either a vector of support values (sampled
  # uniformly, the original behavior) or a function(n) returning n degrees
  # (e.g., function(n) rpois(n, lambda) + 1).
  degree <- unlist(lapply(seq_len(m), function(g) {
    support <- degree_support[[g]]
    if (is.function(support)) {
      support(group_size[g])
    } else {
      sample_safe(support, group_size[g], replace = TRUE)
    }
  }))
  edge_totals <- vapply(seq_len(m), function(g) sum(degree[group == g]),
                        numeric(1))
  flow <- lambda * outer(edge_totals, edge_totals) / sum(edge_totals) +
    (1 - lambda) * diag(edge_totals)
  theta_true <- sweep(flow, 1, rowSums(flow), "/")

  n_population <- length(group)
  sampled <- rep(FALSE, n_population)
  subject <- integer(n_sample)
  recruiter <- character(n_sample)
  members <- split(seq_len(n_population), group)
  if (!is.null(chain_size)) {
    stopifnot(n_seeds * chain_size >= n_sample)
    chain_of <- integer(n_sample)
    chain_members <- integer(n_seeds)
  }
  seed_ids <- if (is.null(seed_group)) {
    sample_safe(seq_len(n_population), n_seeds, prob = degree)
  } else {
    sample_safe(members[[seed_group]], n_seeds,
                prob = degree[members[[seed_group]]])
  }
  for (s in seq_len(n_seeds)) {
    subject[s] <- seed_ids[s]
    recruiter[s] <- "seed"
    sampled[seed_ids[s]] <- TRUE
    if (!is.null(chain_size)) {
      chain_of[s] <- s
      chain_members[s] <- 1L
    }
  }
  for (i in (n_seeds + 1):n_sample) {
    repeat {
      if (is.null(chain_size)) {
        recruiter_position <- sample.int(i - 1L, 1)
      } else {
        open <- which(chain_members[chain_of[seq_len(i - 1)]] < chain_size)
        recruiter_position <- sample_safe(open, 1)
      }
      recruiter_index <- subject[recruiter_position]
      recruiter_group <- group[recruiter_index]
      found <- FALSE
      for (try in 1:200) {
        target <- sample_safe(seq_len(m), 1,
                              prob = theta_true[recruiter_group, ])
        pool <- members[[target]]
        pick <- pool[sample.int(length(pool), 1, prob = degree[pool])]
        if (!sampled[pick]) { found <- TRUE; break }
      }
      if (found) break
    }
    subject[i] <- pick
    recruiter[i] <- as.character(recruiter_index)
    sampled[pick] <- TRUE
    if (!is.null(chain_size)) {
      chain_of[i] <- chain_of[recruiter_position]
      chain_members[chain_of[i]] <- chain_members[chain_of[i]] + 1L
    }
  }
  list(
    data = data.frame(
      id = as.character(subject),
      recruiter_id = recruiter,
      degree = degree[subject],
      outcome = factor(paste0("g", group[subject]),
                       levels = paste0("g", seq_len(m)))
    ),
    y_true = group_size / sum(group_size),
    dbar_true = vapply(seq_len(m), function(g) mean(degree[group == g]),
                       numeric(1))
  )
}

