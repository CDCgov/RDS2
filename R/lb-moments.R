# The latent bottleneck bootstrap: moment estimators on the observed sample.
#
# THE CONTRACT IS studies/bootstrap/LATENT_BOTTLENECK_BOOTSTRAP.md section 3,
# equations (E1)-(E3). Ported from arma_s_moments / .arma_rho in
# studies/empirical_calibration/R/arma_boot_s.R and arma_boot.R.
#
# All moments are computed on the observed sample, per group, UNPOOLED across
# groups: group g's amplitude is identified by group g's own lag-2 excess and
# nothing else (canonical doc section 8, per-group autonomy). Nothing here
# consumes RNG.

# The four pair sets, by tree distance, as row-index matrices with columns
# (i, j, via).
#
#   grandparent  lag 2, lineal    (i, par^2(i))
#   sibling      lag 2            unordered pairs sharing a recruiter
#   ggp          lag 3, lineal    (i, par^3(i))
#   avuncular    lag 3            (i, u) with u != par(i), par(u) = par^2(i)
#
# `via` is the shared ancestor the pair is enumerated through -- the recruiter
# for siblings, the grandparent for avuncular pairs, the intermediate node for
# the lineal sets. It is NOT used by (E1), which reads only i and j; it exists
# so T-LB6 can assert that sibling and avuncular pairs were enumerated off the
# right shared ancestor rather than merely counted correctly.
#
# Seeds have no parent, so `par` is NA there and they enter no pair set as the
# junior endpoint. split() drops NA keys, which is what excludes them from the
# sibling enumeration -- seeds are not each other's siblings.
.lb_pair_sets <- function(id, recruiter_id) {
  par <- match(recruiter_id, id)
  ok1 <- which(!is.na(par))
  gp <- par[par[ok1]]
  ok2 <- ok1[!is.na(gp)]

  grandparent <- cbind(i = ok2, j = par[par[ok2]], via = par[ok2])

  sibling <- do.call(rbind, lapply(split(seq_along(par), par), function(v)
    if (length(v) >= 2L) cbind(t(utils::combn(v, 2L)), v[1L]) else NULL))
  if (!is.null(sibling)) colnames(sibling) <- c("i", "j", "via")

  ok3 <- ok2[!is.na(par[par[par[ok2]]])]
  ggp <- cbind(i = ok3, j = par[par[par[ok3]]], via = par[ok3])

  avuncular <- do.call(rbind, lapply(ok2, function(i) {
    p <- par[i]; g <- par[p]
    unc <- setdiff(which(par == g), p)
    if (length(unc)) cbind(i = unc * 0L + i, j = unc, via = g) else NULL
  }))

  list(grandparent = grandparent, sibling = sibling,
       ggp = ggp, avuncular = avuncular)
}

# (E1) symmetrized pair correlation of a 0/1 vector over a pair set.
#
#   rho = (mean_P(y_i y_j) - ybar_P^2) / (ybar_P (1 - ybar_P))
#
# where ybar_P is the mean over ALL pair endpoints, each counted once per
# appearance -- a node in five pairs contributes five times. That is the
# symmetrizing step: it makes rho invariant to which endpoint is called i.
#
# Fewer than 10 pairs (the frozen floor) or a degenerate endpoint mean
# (every endpoint in the group, or none) returns NA. NA here is a normal
# output that propagates to "this group is not live", never a failure.
.lb_rho <- function(y, pr) {
  if (is.null(pr) || nrow(pr) < 10L) return(NA_real_)
  ends <- c(y[pr[, "i"]], y[pr[, "j"]])
  m <- mean(ends); v <- m * (1 - m)
  if (v <= 0) return(NA_real_)
  (mean(y[pr[, "i"]] * y[pr[, "j"]]) - m^2) / v
}

# (E2) count-weighted average of (E1) over the pair sets at one lag. A
# constituent set enters only if it clears the 10-pair floor AND its (E1) is
# finite; the weights are the pair counts of the sets that entered.
.lb_rho_pooled <- function(y, prs) {
  prs <- Filter(function(x) !is.null(x) && nrow(x) >= 10L, prs)
  if (!length(prs)) return(NA_real_)
  rs <- vapply(prs, function(pr) .lb_rho(y, pr), numeric(1))
  ns <- vapply(prs, nrow, integer(1))
  fin <- is.finite(rs)
  if (!any(fin)) return(NA_real_)
  sum(rs[fin] * ns[fin]) / sum(ns[fin])
}

# (E1)-(E3): the data quantities the latent layer is fitted to.
#
# Returns the observed per-group lag-2/3 correlations, the theta-hat chain's
# own predictions (M7) for the same quantities, the excesses that are the fit
# targets, and the live set.
#
#   e_k,g = rho_k(g) - rho_k^theta(g),   k = 2, 3
#   live  = { g : e_2,g finite and > 0 }
#
# THE LIVE SET IS AN OUTPUT, NOT A FAILURE MODE. A group whose observed lag-2
# correlation sits at or below what the fitted chain already predicts has no
# excess for a latent layer to explain, so its amplitude is pinned at 0 and it
# rides the theta-hat chain -- its SE reverts to the standard bootstrap's.
# An empty live set means the whole method nests (canonical doc section 3).
#
# `theta` and `mu` are the fit's mixing matrix and its stationary law; the
# chain reference is evaluated through .lb_chain_acf at a == 0, which takes
# the (M7) closed form. The `r` passed there is arbitrary (homes are invisible
# at a == 0); 0.5 is the research code's value and is kept so the call is
# literally the same one.
.lb_moments <- function(data, levels, theta, mu, pairs = NULL) {
  if (is.null(pairs)) pairs <- .lb_pair_sets(data$id, data$recruiter_id)
  oc <- as.character(data$outcome)
  m <- length(levels)

  pool2 <- list(pairs$grandparent, pairs$sibling)
  pool3 <- list(pairs$ggp, pairs$avuncular)

  rho2 <- rho3 <- numeric(m)
  for (g in seq_len(m)) {
    y <- as.numeric(oc == levels[g])
    rho2[g] <- .lb_rho_pooled(y, pool2)
    rho3[g] <- .lb_rho_pooled(y, pool3)
  }

  base <- .lb_chain_acf(rep(0, m), 0.5, theta, mu)$acf
  e2 <- rho2 - base[1, ]
  e3 <- rho3 - base[2, ]

  list(rho2 = rho2, rho3 = rho3,
       chain2 = base[1, ], chain3 = base[2, ],
       e2 = e2, e3 = e3,
       live = which(is.finite(e2) & e2 > 0),
       n_pairs = vapply(pairs, function(p) if (is.null(p)) 0L else nrow(p),
                        integer(1)))
}
