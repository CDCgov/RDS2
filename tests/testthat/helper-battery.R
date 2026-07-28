# Shared harness for the prototype batteries ported from ../prototypes/
# (test_dual.R, test_weights.R, test_boost_quad.R).
#
# Those batteries already carried a real assertion harness -- a check(label,
# condition, detail) helper recording PASS/FAIL -- so the conversion is to
# redefine check() in terms of testthat rather than to restructure the
# scripts. Each check() becomes one named test. This deliberately avoids
# wrapping each T-block in test_that(): the blocks share objects freely
# (T2 uses T1's fit, and so on), and test_that() bodies do not export their
# assignments, so wrapping would have required hoisting state across ~1700
# lines with no benefit to coverage.
#
# Consequence to know: `condition` is evaluated eagerly, before test_that()
# is entered. An expectation that FAILS is reported as a test failure; an
# expectation that ERRORS while being computed surfaces as a file-level
# error instead. That is the correct severity for these batteries.
#
# NOTE ON RDS: the original batteries used the RDS package live, both as a
# cross-check oracle and for its rds.data.frame constructor and datasets.
# RDS2 depends on RDS in no way. The oracle values were captured once (see
# tests/testthat/fixtures/rds-oracle.rds and its .provenance string) and are
# now asserted against as frozen constants; the datasets are shipped by RDS2
# itself; and the helpers below replace the rds.data.frame accessors.

# The inclusion-probability kernels became internal in Phase 0 (they are
# implementation detail of ss_fixed_point and ss_inclusion_weights). The weight
# batteries test them directly, so bind them here rather than editing every
# call site.
ss_inclusion_exact  <- RDS2:::ss_inclusion_exact
ss_inclusion_normal <- RDS2:::ss_inclusion_normal
ss_inclusion_mc     <- RDS2:::ss_inclusion_mc

check <- function(label, condition, detail = "") {
  ok <- isTRUE(condition)
  testthat::test_that(label, {
    testthat::expect_true(ok, info = if (nzchar(detail)) detail else NULL)
  })
  invisible(condition)
}

sample_safe <- function(x, size, prob = NULL, replace = FALSE) {
  x[sample.int(length(x), size, prob = prob, replace = replace)]
}

# The n/N -> 0 (Volz-Heckathorn) limit of the successive-sampling mean
# degree. ss_degree_mle returned this as `harmonic_mean_degree`; it was
# removed with the NPMLE, and ss_fixed_point does not report it, so the
# retargeted blocks compute it directly.
harmonic_mean_degree <- function(x) length(x) / sum(1 / x)

# --- recruitment-tree helpers (replacing RDS's accessors) ------------------

# Wave number: 0 for seeds, parent + 1 otherwise. Iterative fixpoint rather
# than RDS's per-node recursion (RDS/R/rds.data.frame-utils.R:99), which is
# O(n * depth) and can hit the expression-nesting limit on deep chains.
# Verified to reproduce RDS::get.wave exactly on rdsmadrona and rdstime
# when the oracle fixture was captured.
tree_wave <- function(id, rid) {
  id <- as.character(id); rid <- as.character(rid)
  parent <- match(rid, id)                 # NA marks a seed
  wave <- rep(NA_integer_, length(id))
  wave[is.na(parent)] <- 0L
  repeat {
    todo <- which(is.na(wave))
    if (!length(todo)) break
    w <- wave[parent[todo]]
    ok <- !is.na(w)
    if (!any(ok)) stop("cycle in recruitment tree")
    wave[todo[ok]] <- w[ok] + 1L
  }
  wave
}

# The battery's canonical ordering, matching what the original order_rds()
# produced via RDS: order(time, wave), with time constant when absent.
tree_order <- function(id, rid, time = NULL) {
  wave <- tree_wave(id, rid)
  if (is.null(time)) time <- rep(1, length(id))
  order(time, wave)
}

# Fit hcg_exact on a plain data.frame, in recruitment order. Replaces
# the original run_dual(), which round-tripped through as.rds.data.frame.
# Calls hcg() -- the dispatcher -- because several blocks pass
# small_fraction=, which is no longer an argument of hcg_exact() itself.
run_dual <- function(df, outcome, population_size,
                     id = "id", rid = "recruiter.id", degree = "net.size",
                     time = NULL, ...) {
  tm <- if (is.null(time)) NULL else df[[time]]
  o <- tree_order(df[[id]], df[[rid]], tm)
  hcg(
    outcome = as.factor(df[[outcome]][o]),
    id = as.character(df[[id]][o]),
    recruiter_id = as.character(df[[rid]][o]),
    degree = df[[degree]][o],
    # rows were just sorted into recruitment order, so the row index IS the
    # recruitment order; say so explicitly for the kernel's order check
    time = seq_along(o),
    population_size = population_size,
    ...
  )
}

# rdstime carries its own column naming (SER / NETWORK / DATEINTERVIEW),
# which the rds.data.frame attributes used to hide. Thin wrapper so the
# battery's rdstime blocks stay readable.
run_dual_rdstime <- function(df, outcome, population_size, ...) {
  run_dual(df, outcome, population_size, id = "SER", rid = "recruiter.id",
           degree = "NETWORK", time = "DATEINTERVIEW", ...)
}

# Frozen RDS reference values (see the note at the top of this file).
rds_oracle <- function() {
  readRDS(testthat::test_path("fixtures", "rds-oracle.rds"))
}

# rds_bootstrap() is fit-only: everything it needs comes from the fit object.
# The ported batteries hand-build partial fits (theta/y_hat/weights) to
# exercise specific draw paths, so this assembles one into the shape the
# function requires -- the data it was "fitted" on, the population size as
# group_size, and the estimator branch as estimation_mode.
boot_fit <- function(fit, outcome, id, recruiter_id, degree,
                     population_size, small_fraction = FALSE,
                     seed_weights = NULL) {
  y <- if (!is.null(fit$y_hat)) fit$y_hat else fit$yhat
  fit$y_hat <- y
  fit$group_size <- as.numeric(y) * population_size
  fit$estimation_mode <- if (isTRUE(small_fraction)) "small_fraction" else
    "finite_population"
  if (!is.null(seed_weights)) fit$seed_weights <- seed_weights
  fit$data <- data.frame(
    subject_id = as.character(id),
    recruiter_id = as.character(recruiter_id),
    degree = degree,
    outcome = as.factor(outcome),
    stringsAsFactors = FALSE
  )
  fit
}
