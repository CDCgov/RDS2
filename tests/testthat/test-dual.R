# Ported from prototypes/test_dual.R (the dual-likelihood HCG battery).
#
# Phase 0 triage -- blocks removed because the code they exercise is deleted:
#   T1, T2   brute-force loglik + optimality of ss_degree_mle (the NPMLE)
#   T14(mle) hcg_exact(degree_engine = "mle")
#   T20      src/ss_loglik.cpp vs its R reference
# Blocks RETARGETED at ss_fixed_point rather than dropped, because the
# property under test belongs to the successive-sampling estimand and not to
# the NPMLE that used to compute it:
#   T3   harmonic-mean (VH) limit as n/N -> 0
#   T4   PPSWOR recovery against known truth at n/N = 0.4
#   T13  near-census stability
#
# check() is defined in helper-battery.R and turns each assertion into one
# named testthat test.

# RDS is NOT a dependency. Where the original battery called it live as a
# cross-check oracle, this file asserts against values captured from it once
# and frozen in fixtures/rds-oracle.rds (see its .provenance string). Blocks
# so converted are marked PINNED.
oracle <- rds_oracle()

cat("\n==================================================================\n")
cat("T3: small-fraction unit test -- mean degree -> harmonic mean\n")
cat("==================================================================\n")
# RETARGETED from ss_degree_mle (removed with the NPMLE in Phase 0) to
# ss_fixed_point. The harmonic-mean limit is a property of the
# successive-sampling estimand, not of the NPMLE, so it must hold for the
# fixed-point engine too. degrees_t1 was defined in the dropped T1 block.
set.seed(101)
degrees_t1 <- sample_safe(1:8, 60, prob = 8:1, replace = TRUE)  # skewed mix
fit_t3 <- ss_fixed_point(degrees_t1, population_size = 1e7)
harmonic_t3 <- harmonic_mean_degree(degrees_t1)
relative_gap <- abs(fit_t3$mean_degree - harmonic_t3) / harmonic_t3
check("T3 n/N -> 0 recovers the harmonic mean (VH limit)",
      relative_gap < 1e-3,
      sprintf("selfconsistent %.5f vs harmonic %.5f", fit_t3$mean_degree,
              harmonic_t3))
cat("\n==================================================================\n")
cat("T4: PPSWOR recovery -- known truth, n/N = 0.40\n")
cat("==================================================================\n")
# RETARGETED from ss_degree_mle to ss_fixed_point (Phase 0). The claim is
# about the successive-sampling estimand beating the VH/harmonic limit at a
# non-negligible sample fraction, which the fixed point targets too -- and
# ss_fixed_point is the same estimand as RDS::gile.ss.weights, so the
# second check should agree more tightly than the NPMLE did, not less.
set.seed(103)
true_degree_value <- 1:8
true_count <- c(80, 70, 60, 50, 40, 40, 30, 30)     # N = 400
population_degrees <- rep(true_degree_value, true_count)
true_mean_degree <- sum(true_degree_value * true_count) / sum(true_count)
draw_ppswor <- function(population_degrees, n_draws) {
  available <- rep(TRUE, length(population_degrees))
  out <- numeric(n_draws)
  for (i in seq_len(n_draws)) {
    pick <- sample_safe(which(available), 1,
                        prob = population_degrees[available])
    out[i] <- population_degrees[pick]
    available[pick] <- FALSE
  }
  out
}
n_reps_t4 <- 120
n_draws_t4 <- 160
sc_means <- harmonic_means <- ss_means <- rep(NA_real_, n_reps_t4)
for (rep_i in seq_len(n_reps_t4)) {
  drawn <- draw_ppswor(population_degrees, n_draws_t4)
  fit <- ss_fixed_point(drawn, population_size = 400)
  sc_means[rep_i] <- fit$mean_degree
  harmonic_means[rep_i] <- harmonic_mean_degree(drawn)
}
gile_ss_mean <- oracle$t4_gile_ss_mean          # PINNED from RDS::gile.ss.weights
cat(sprintf("  truth %.4f | fixed-point SS mean %.4f | harmonic %.4f | Gile-SS %.4f (pinned)\n",
            true_mean_degree, mean(sc_means), mean(harmonic_means),
            gile_ss_mean))
check("T4 fixed-point SS less biased than the harmonic mean at n/N = 0.4",
      abs(mean(sc_means) - true_mean_degree) <
        abs(mean(harmonic_means) - true_mean_degree),
      sprintf("bias %.4f vs %.4f",
              mean(sc_means) - true_mean_degree,
              mean(harmonic_means) - true_mean_degree))
check("T4 fixed-point SS agrees with Gile's simulated SS in direction",
      abs(mean(sc_means) - gile_ss_mean) < 0.25,
      sprintf("fixed point %.4f vs simulated %.4f (pinned)",
              mean(sc_means), gile_ss_mean))
cat("\n==================================================================\n")
cat("T5: rdsmadrona -- dual HCG vs RDS hcg.estimate across N\n")
cat("==================================================================\n")
data(rdsmadrona, package = "RDS2")
cat(sprintf("  %-8s %-22s %-22s %-18s %-18s\n",
            "N", "yhat dual", "yhat RDS (pinned)", "dbar dual", "dbar RDS"))
t5_rows <- list()
for (population_size in c(1e6, 5000, 1500, 750, 600)) {
  dual_fit <- run_dual(rdsmadrona, "disease", population_size,
                       id = "id", rid = "recruiter_id", degree = "degree",
                       small_fraction = population_size >= 1e6)
  rds_fit <- oracle$t5[[as.character(population_size)]]   # PINNED
  t5_rows[[as.character(population_size)]] <-
    list(dual = dual_fit, rds = rds_fit)
  cat(sprintf("  %-8.0f %-22s %-22s %-18s %-18s\n",
              population_size,
              paste(sprintf("%.4f", dual_fit$y_hat), collapse = "/"),
              paste(sprintf("%.4f", rds_fit$yhat), collapse = "/"),
              paste(sprintf("%.2f", dual_fit$mean_degree), collapse = "/"),
              paste(sprintf("%.2f", rds_fit$dbar), collapse = "/")))
}
check("T5 m=2 large-N: dual == current small-fraction estimator",
      max(abs(t5_rows[["1e+06"]]$dual$y_hat -
                t5_rows[["1e+06"]]$rds$yhat)) < 1e-3,
      sprintf("max diff %.2e",
              max(abs(t5_rows[["1e+06"]]$dual$y_hat -
                        t5_rows[["1e+06"]]$rds$yhat))))
check("T5 high fraction (N=600): dual close to RDS ML branch",
      max(abs(t5_rows[["600"]]$dual$y_hat - t5_rows[["600"]]$rds$yhat)) < 0.1,
      sprintf("max yhat diff %.4f",
              max(abs(t5_rows[["600"]]$dual$y_hat -
                        t5_rows[["600"]]$rds$yhat))))
check("T5 dbar moves with sampling fraction in the same direction as SS",
      sign(t5_rows[["600"]]$dual$mean_degree[1] -
             t5_rows[["1e+06"]]$dual$mean_degree[1]) ==
        sign(t5_rows[["600"]]$rds$dbar[1] -
               t5_rows[["1e+06"]]$rds$dbar[1]),
      sprintf("dual moves %+.3f, RDS moves %+.3f",
              t5_rows[["600"]]$dual$mean_degree[1] -
                t5_rows[["1e+06"]]$dual$mean_degree[1],
              t5_rows[["600"]]$rds$dbar[1] -
                t5_rows[["1e+06"]]$rds$dbar[1]))

cat("\n==================================================================\n")
cat("T6: healthy 3-level rdstime -- dual vs RDS small fraction\n")
cat("==================================================================\n")
data(rdstime, package = "RDS2")
# The 3-level W was a seeded draw; the draw itself is pinned alongside the
# oracle so this block cannot drift with RNG changes.
# oracle$t6_W is keyed by SER, not by position: rdstime is shipped in
# recruitment order, which is not the order the draw was captured in.
rdstime$W <- factor(unname(oracle$t6_W[as.character(rdstime$SER)]))
dual_t6 <- run_dual_rdstime(rdstime, "W", 3000, small_fraction = TRUE)
rds_t6_yhat <- oracle$t6_yhat                    # PINNED
cat(sprintf("  dual: %s\n  RDS : %s (pinned)\n",
            paste(sprintf("%.4f", dual_t6$y_hat), collapse = " "),
            paste(sprintf("%.4f", rds_t6_yhat), collapse = " ")))
check("T6 healthy m=3: dual within 0.02 of current estimator",
      max(abs(dual_t6$y_hat - rds_t6_yhat)) < 0.02,
      sprintf("max diff %.4f (reversible vs plug-in differ at m>=3 by design)",
              max(abs(dual_t6$y_hat - rds_t6_yhat))))

cat("\n==================================================================\n")
cat("T7: Hole C six-node -- dual stays finite and positive\n")
cat("==================================================================\n")
hole_c <- data.frame(
  id = as.character(1:6),
  recruiter.id = c("s", "1", "2", "3", "3", "5"),
  net.size = c(4L, 3L, 5L, 3L, 4L, 5L),
  grp = factor(c("a", "b", "c", "b", "a", "c"), levels = c("a", "b", "c"))
)
dual_t7 <- run_dual(hole_c, "grp", 1e6)
cat(sprintf("  dual yhat: %s (reference revmle: .234 .449 .317)\n",
            paste(sprintf("%.3f", dual_t7$y_hat), collapse = " ")))
check("T7 Hole C: all groups strictly positive (no zero collapse)",
      all(dual_t7$y_hat > 0.01))
check("T7 Hole C: matches the reversible-MLE reference",
      max(abs(dual_t7$y_hat - c(0.234, 0.449, 0.317))) < 0.01)

cat("\n==================================================================\n")
cat("T8: three-level rdstime Hole C -- one stray recruitment\n")
cat("==================================================================\n")
set.seed(7)
r_unif <- runif(nrow(rdstime))
rdstime$Z <- factor(
  ifelse(r_unif < .006, "b", ifelse(rdstime$var1 == 1, "a", "c")),
  levels = c("a", "b", "c")
)
# Small-fraction limit: must reproduce the reversible-MLE reference
# (.1442/.0011/.8548, itself near RDS-II .146/.001/.853).
dual_t8_limit <- run_dual_rdstime(rdstime, "Z", 3e6)
# Stated population (n/N = 0.17): the depletion correction is allowed to move
# the estimate, but the rare group must not collapse.
dual_t8 <- run_dual_rdstime(rdstime, "Z", 3000)
cat(sprintf("  dual yhat (N=3e6): %s (revMLE reference: .1442 .0011 .8548)\n",
            paste(sprintf("%.4f", dual_t8_limit$y_hat), collapse = " ")))
cat(sprintf("  dual yhat (N=3000): %s (depletion-adjusted)\n",
            paste(sprintf("%.4f", dual_t8$y_hat), collapse = " ")))
check("T8 Hole C rdstime, small-fraction limit matches revMLE reference",
      max(abs(dual_t8_limit$y_hat - c(0.1442, 0.0011, 0.8548))) < 0.005)
check("T8 Hole C rdstime at n/N = 0.17: rare group survives, all finite",
      all(is.finite(dual_t8$y_hat)) && dual_t8$y_hat[["b"]] > 5e-4 &&
        dual_t8$y_hat[["b"]] < 5e-3,
      sprintf("y_hat[b] = %.4f", dual_t8$y_hat[["b"]]))

cat("\n==================================================================\n")
cat("T9: Hole A leaf-only group -- no NaN\n")
cat("==================================================================\n")
hole_a <- data.frame(
  id = as.character(1:12),
  recruiter.id = c("s", "1", "1", "1", "4", "4", "5", "6", "7", "8", "9", "10"),
  net.size = c(8L, 3L, 4L, 6L, 5L, 7L, 4L, 6L, 5L, 7L, 3L, 5L),
  grp = factor(c("a", "b", "b", "a", "a", "a", "a", "a", "a", "a", "a", "a"),
               levels = c("a", "b"))
)
dual_t9 <- run_dual(hole_a, "grp", 1e6)
cat(sprintf("  dual yhat: %s (reference revmle: .791 .209)\n",
            paste(sprintf("%.3f", dual_t9$y_hat), collapse = " ")))
check("T9 Hole A: finite, matches reversible-MLE reference",
      all(is.finite(dual_t9$y_hat)) &&
        max(abs(dual_t9$y_hat - c(0.791, 0.209))) < 0.01)

cat("\n==================================================================\n")
cat("T10: empty level stays exactly zero\n")
cat("==================================================================\n")
rdstime$Z2 <- factor(ifelse(rdstime$var1 == 1, "a", "c"),
                      levels = c("a", "b", "c"))
dual_t10 <- run_dual_rdstime(rdstime, "Z2", 3000)
cat(sprintf("  dual yhat: %s\n",
            paste(sprintf("%.4f", dual_t10$y_hat), collapse = " ")))
check("T10 empty level b has prevalence exactly 0",
      dual_t10$y_hat[["b"]] == 0)

cat("\n==================================================================\n")
cat("T11: seeds-only group (Hole B) -- no crash, zero prevalence\n")
cat("==================================================================\n")
hole_b <- data.frame(
  id = as.character(1:8),
  recruiter.id = c("s1", "s2", "1", "1", "3", "4", "5", "6"),
  net.size = c(5L, 4L, 3L, 6L, 4L, 5L, 3L, 4L),
  grp = factor(c("a", "b", "a", "a", "a", "a", "a", "a"),
               levels = c("a", "b"))
)
dual_t11 <- hcg_exact(outcome = hole_b$grp, id = hole_b$id, recruiter_id = hole_b$recruiter.id, degree = hole_b$net.size, time = seq_along(hole_b$id), population_size = 1e5)
check("T11 seeds-only group gets zero (identification limit), no crash",
      dual_t11$y_hat[["b"]] == 0 && is.finite(dual_t11$y_hat[["a"]]))

cat("\n==================================================================\n")
cat("T12: degenerate degrees -- every subject reports the same degree\n")
cat("==================================================================\n")
same_degree <- data.frame(
  id = as.character(1:10),
  recruiter.id = c("s", "1", "1", "2", "3", "4", "5", "6", "7", "8"),
  net.size = rep(4L, 10),
  grp = factor(c("a", "a", "b", "a", "b", "a", "b", "a", "a", "b"),
               levels = c("a", "b"))
)
dual_t12 <- hcg_exact(outcome = same_degree$grp, id = same_degree$id, recruiter_id = same_degree$recruiter.id, degree = same_degree$net.size, time = seq_along(same_degree$id), population_size = 200)
check("T12 constant degree: mean degrees equal that degree, yhat finite",
      all(abs(dual_t12$mean_degree - 4) < 1e-6) &&
        abs(sum(dual_t12$y_hat) - 1) < 1e-8,
      sprintf("yhat %s", paste(sprintf("%.3f", dual_t12$y_hat),
                               collapse = " ")))

cat("\n==================================================================\n")
cat("T13: near-census -- N barely above n (extreme depletion)\n")
cat("==================================================================\n")
# RETARGETED from ss_degree_mle to ss_fixed_point (Phase 0).
set.seed(104)
census_degrees <- sample_safe(2:6, 40, replace = TRUE)
fit_t13 <- ss_fixed_point(census_degrees, population_size = 44)
sample_mean_t13 <- mean(census_degrees)
harmonic_t13 <- harmonic_mean_degree(census_degrees)
cat(sprintf("  fixed-point mean degree %.4f | sample mean %.4f | harmonic %.4f\n",
            fit_t13$mean_degree, sample_mean_t13, harmonic_t13))
check("T13 near-census: finite, between harmonic mean and sample mean",
      is.finite(fit_t13$mean_degree) &&
        fit_t13$mean_degree > harmonic_t13 - 1e-9 &&
        fit_t13$mean_degree < sample_mean_t13 + 0.3)
check("T13 near-census: constraint intact",
      abs(sum(fit_t13$population_count) - 44) < 1e-6)
cat("\n==================================================================\n")
cat("T14: single group (m = 1) -- dual reduces to plain likelihood-SS\n")
cat("==================================================================\n")
one_group <- data.frame(
  id = as.character(1:30),
  recruiter.id = c("s", as.character(1:29)),
  net.size = sample_safe(rep(2:7, 5), 30),
  grp = factor(rep("a", 30))
)
# The reduction property: at m = 1 the dual must reduce to a direct
# ss_fixed_point fit. Block B CONDITIONS on the seeds (K = K' + S: the
# estimating equation runs on recruit draws from the depleted pool and the
# seeds' observed degrees are added back exactly), so the direct comparison
# passes the same `seeds`.
dual_t14 <- hcg_exact(outcome = one_group$grp, id = one_group$id, recruiter_id = one_group$recruiter.id, degree = one_group$net.size, time = seq_along(one_group$id), population_size = 300)
t14_is_seed <- !(one_group$recruiter.id %in% one_group$id)
direct_t14_sc <- ss_fixed_point(
  degrees = one_group$net.size, population_size = 300, seeds = t14_is_seed
)
check("T14 m=1: dual (selfconsistent) equals direct ss_fixed_point",
      abs(dual_t14$mean_degree[["a"]] - direct_t14_sc$mean_degree) < 1e-6,
      sprintf("dual %.5f vs direct %.5f",
              dual_t14$mean_degree[["a"]], direct_t14_sc$mean_degree))

cat("\n==================================================================\n")
cat("T15: end-to-end HCG simulation with known truth, n/N = 0.35\n")
cat("==================================================================\n")
set.seed(105)
simulate_hcg_sample <- function(group_size, degree_table, flow_between,
                                n_sample, n_seeds) {
  # Build the population: one row per individual.
  group <- rep(seq_along(group_size), group_size)
  degree <- unlist(lapply(seq_along(group_size), function(g) {
    sample_safe(rep(degree_table[[g]]$value, degree_table[[g]]$count),
                group_size[g])
  }))
  edge_ends <- vapply(seq_along(group_size), function(g) {
    sum(degree[group == g])
  }, numeric(1))
  # Balanced flow matrix: off-diagonal given, diagonal from row sums.
  flow <- diag(edge_ends - flow_between)
  flow[1, 2] <- flow[2, 1] <- flow_between
  theta_true <- sweep(flow, 1, rowSums(flow), "/")

  n_population <- length(group)
  sampled <- rep(FALSE, n_population)
  subject <- integer(n_sample)
  recruiter <- character(n_sample)
  # Seeds: degree-biased, unmodelled -- exactly what the estimator assumes.
  seed_ids <- sample_safe(seq_len(n_population), n_seeds, prob = degree)
  for (s in seq_len(n_seeds)) {
    subject[s] <- seed_ids[s]
    recruiter[s] <- "seed"
    sampled[seed_ids[s]] <- TRUE
  }
  for (i in (n_seeds + 1):n_sample) {
    recruiter_index <- sample_safe(subject[seq_len(i - 1)], 1)
    recruiter_group <- group[recruiter_index]
    repeat {
      target_group <- sample_safe(1:2, 1, prob = theta_true[recruiter_group, ])
      members <- which(group == target_group)
      pick <- sample_safe(members, 1, prob = degree[members])
      if (!sampled[pick]) break
    }
    subject[i] <- pick
    recruiter[i] <- as.character(recruiter_index)
    sampled[pick] <- TRUE
  }
  data.frame(
    id = as.character(subject),
    recruiter_id = recruiter,
    degree = degree[subject],
    outcome = factor(paste0("g", group[subject]), levels = c("g1", "g2"))
  )
}
degree_table_t15 <- list(
  list(value = 2:6, count = c(60, 80, 80, 50, 30)),   # group 1, N1 = 300
  list(value = 1:4, count = c(200, 250, 150, 100))    # group 2, N2 = 700
)
true_prevalence <- c(0.3, 0.7)
n_reps_t15 <- 60
dual_estimates <- matrix(NA_real_, n_reps_t15, 2)
for (rep_i in seq_len(n_reps_t15)) {
  sim <- simulate_hcg_sample(
    group_size = c(300, 700), degree_table = degree_table_t15,
    flow_between = 250, n_sample = 350, n_seeds = 8
  )
  fit <- hcg_exact(outcome = sim$outcome, id = sim$id, recruiter_id = sim$recruiter_id, degree = sim$degree, time = seq_along(sim$id), population_size = 1000)
  dual_estimates[rep_i, ] <- fit$y_hat
}
# The original block also ran 10 RDS:::hcg.estimate reps here purely to print
# a side-by-side mean; no check() depended on it, so it is dropped with the
# RDS dependency rather than pinned.
cat(sprintf("  truth %.3f | dual mean %.4f (sd %.4f, %d reps)\n",
            true_prevalence[1], mean(dual_estimates[, 1]),
            sd(dual_estimates[, 1]), n_reps_t15))
check("T15 dual recovers the true prevalence at n/N = 0.35",
      abs(mean(dual_estimates[, 1]) - true_prevalence[1]) < 0.04,
      sprintf("bias %+.4f", mean(dual_estimates[, 1]) - true_prevalence[1]))

cat("\n==================================================================\n")
cat("T16: near census fits (B-before-A + init gate); only N <= n errors\n")
cat("==================================================================\n")
# 44 subjects, 2 groups, dispersed degrees in group b. Running block B before
# block A feeds block A a depletion-aware mean degree, so the finite-population
# fit stays feasible far past where the harmonic-mean initialization alone
# would have (falsely) declared the region empty.
set.seed(21)
n_t16 <- 44
id_t16 <- as.character(1:n_t16)
rid_t16 <- c("s1", "s2", "s3",
             as.character(c(1, 1, 2, 3, 3, 4, 5, 5, 6, 7, 8, 9, 10, 10, 11, 12,
                            13, 14, 15, 15, 16, 17, 18, 19, 20, 21, 22, 23, 24,
                            25, 26, 27, 28, 29, 30, 31, 32, 33, 34, 35, 36)))[1:n_t16]
grp_t16 <- factor(rep(c("a", "b"), length.out = n_t16), levels = c("a", "b"))
deg_t16 <- ifelse(grp_t16 == "b",
                  sample_safe(c(1, 1, 2, 2, 3, 10, 12, 14), n_t16, replace = TRUE),
                  sample_safe(c(4, 5, 5, 6), n_t16, replace = TRUE))
fit_200 <- hcg_exact(outcome = grp_t16, id = id_t16, recruiter_id = rid_t16, degree = deg_t16, time = seq_along(id_t16), population_size = 200)
check("T16 N=200 (n/N=0.22): fits, method lbfgsb",
      is.finite(fit_200$y_hat[["a"]]) &&
        fit_200$transition_method == "lbfgsb",
      sprintf("yhat_a %.4f", fit_200$y_hat[["a"]]))
fit_60 <- hcg_exact(outcome = grp_t16, id = id_t16, recruiter_id = rid_t16, degree = deg_t16, time = seq_along(id_t16), population_size = 60)
check("T16 N=60 (n/N=0.73): now FITS (was a false empty-region alarm)",
      is.finite(fit_60$y_hat[["a"]]) && fit_60$converged,
      sprintf("yhat %s", paste(round(fit_60$y_hat, 3), collapse = "/")))
# Genuine error boundary: N <= n (census or impossible sub-sample population).
err_census <- tryCatch(
  {
    hcg_exact(outcome = grp_t16, id = id_t16, recruiter_id = rid_t16, degree = deg_t16, time = seq_along(id_t16), population_size = n_t16)
    ""
  },
  error = function(e) conditionMessage(e)
)
cat("  N = n = 44:", err_census, "\n")
check("T16 N = n (census): errors, does not hang or return garbage",
      grepl("not larger than the sample", err_census))
err_sub <- tryCatch(
  {
    hcg_exact(outcome = grp_t16, id = id_t16, recruiter_id = rid_t16, degree = deg_t16, time = seq_along(id_t16), population_size = 40)
    ""
  },
  error = function(e) conditionMessage(e)
)
check("T16 N < n (impossible sub-sample population): errors, no hang",
      grepl("not larger than the sample", err_sub))

cat("\n==================================================================\n")
cat("T17: standalone small-fraction estimator (VH degree + reversible flow)\n")
cat("==================================================================\n")
ord_fm <- rdsmadrona[tree_order(rdsmadrona$id, rdsmadrona$recruiter_id), ]
sf_id <- as.character(ord_fm$id)
sf_rid <- as.character(ord_fm$recruiter_id)
sf_deg <- ord_fm$degree
sf_out <- as.factor(ord_fm$disease)
sf_fit <- hcg_small_fraction(outcome = sf_out, id = sf_id, recruiter_id = sf_rid, degree = sf_deg, population_size = 1e6)
# harmonic (VH) mean degree per group, non-seed
sf_seed <- !(sf_rid %in% sf_id)
harm <- function(x) length(x) / sum(1 / x)
vh_deg <- tapply(sf_deg[!sf_seed], sf_out[!sf_seed], harm)
check("T17 small-fraction degree == harmonic mean (VH), per group",
      max(abs(sf_fit$mean_degree - vh_deg)) < 1e-10,
      sprintf("dbar %s", paste(round(sf_fit$mean_degree, 3), collapse = "/")))
dual_deleg <- hcg(outcome = sf_out, id = sf_id, recruiter_id = sf_rid, degree = sf_deg, time = seq_along(sf_id), population_size = 1e6)
check("T17 hcg() dispatches to the small-fraction branch at small n/N",
      dual_deleg$estimation_mode == "small_fraction" &&
        isTRUE(all.equal(unname(dual_deleg$y_hat), unname(sf_fit$y_hat))),
      sprintf("yhat %s", paste(round(sf_fit$y_hat, 4), collapse = "/")))
rds_sf <- oracle$t5[["1e+06"]]                   # PINNED (same call as T5)
check("T17 matches RDS hcg.estimate(small.fraction=TRUE)",
      max(abs(sf_fit$y_hat - rds_sf$yhat)) < 1e-4 &&
        max(abs(sf_fit$mean_degree - rds_sf$dbar)) < 1e-4)

# ------------------------------------------------------------------
# T18: the C++ Eq. (4) objective (src/flow_loglik.cpp) agrees with the
# reference R implementation kept in hcg-dual.R, on random flows spanning
# the feasible region, its boundary, and deep infeasibility.
# ------------------------------------------------------------------
set.seed(181)
t18_m <- 3L
t18_n <- 200L
t18_dep <- matrix(cumsum(runif(t18_n * t18_m, 0, 3)), t18_n, t18_m)
t18_rg <- sample.int(t18_m, t18_n, replace = TRUE)
t18_cg <- sample.int(t18_m, t18_n, replace = TRUE)
t18_md <- runif(t18_m, 3, 15)
t18_scale <- max(t18_dep, 1)
t18_worst <- 0
t18_flag_ok <- TRUE
t18_n_infeasible <- 0L
for (t18_trial in 1:300) {
  t18_fl <- matrix(rlnorm(t18_m^2, sdlog = runif(1, 0.1, 3)), t18_m, t18_m)
  t18_fl <- (t18_fl + t(t18_fl)) / 2
  t18_a <- RDS2:::flow_negative_loglik_r(t18_fl, t18_dep, t18_rg, t18_cg,
                                         t18_md, 5000, 1e6, t18_scale)
  t18_b <- RDS2:::flow_negative_loglik_cpp(t18_fl, t18_dep, t18_rg, t18_cg,
                                           t18_md, 5000, 1e6, t18_scale)
  t18_flag_ok <- t18_flag_ok && identical(t18_a$feasible, t18_b$feasible)
  t18_worst <- max(t18_worst, abs(t18_a$value - t18_b$value) /
                     max(1, abs(t18_a$value)))
  t18_n_infeasible <- t18_n_infeasible + !t18_a$feasible
}
check("T18 C++ flow objective matches R reference (300 random flows)",
      t18_flag_ok && t18_worst < 1e-12,
      sprintf("worst rel diff %.1e; %d/300 infeasible", t18_worst,
              t18_n_infeasible))

# ------------------------------------------------------------------
# T19: the analytic log-cell gradient (src/flow_loglik.cpp, implementing
# SS_OPTIMIZATION.md section III.7 (R11)-(R13)) matches numDeriv on the
# objective, on both the likelihood branch and the penalty branch.
# ------------------------------------------------------------------
t19_fc <- which(upper.tri(matrix(1, t18_m, t18_m), diag = TRUE),
                arr.ind = TRUE)
t19_build <- function(cells) {
  fl <- matrix(0, t18_m, t18_m)
  fl[t19_fc] <- cells
  fl[t19_fc[, c(2, 1), drop = FALSE]] <- cells
  fl
}
t19_value <- function(log_cells) {
  RDS2:::flow_negative_loglik_r(t19_build(exp(log_cells)), t18_dep, t18_rg,
                                t18_cg, t18_md, 5000, 1e6, t18_scale)$value
}
t19_grad <- function(log_cells) {
  RDS2:::flow_loglik_gradient_cpp(t19_build(exp(log_cells)), t19_fc,
                                  t18_dep, t18_rg, t18_cg, t18_md, 5000,
                                  1e6, t18_scale)
}
t19_edge_ends <- function(log_cells) {
  fl <- t19_build(exp(log_cells))
  fv <- rowSums(fl)
  5000 * fv / sum(fv / t18_md)
}
set.seed(191)
t19_worst_feas <- t19_worst_pen <- t19_worst_euler <- 0
t19_n_pen <- 0L
# numDeriv is a Suggests: these three assertions compare the analytic
# gradient against a numeric one and simply do not run without it.
if (requireNamespace("numDeriv", quietly = TRUE)) {
for (t19_trial in 1:40) {
  t19_lc <- log(rlnorm(nrow(t19_fc), sdlog = 0.5))
  if (t19_trial > 20) {
    t19_lc[4:6] <- t19_lc[4:6] - 7  # starve group 3: penalty branch
  }
  t19_feas <- RDS2:::flow_negative_loglik_r(
    t19_build(exp(t19_lc)), t18_dep, t18_rg, t18_cg, t18_md, 5000, 1e6,
    t18_scale)$feasible
  t19_ga <- t19_grad(t19_lc)
  if (t19_feas) {
    # Richardson on the (well-scaled) likelihood value is accurate here.
    t19_gn <- numDeriv::grad(t19_value, t19_lc, method = "Richardson")
    t19_worst_feas <- max(t19_worst_feas,
                          max(abs(t19_ga - t19_gn) / pmax(1, abs(t19_gn))))
    t19_worst_euler <- max(t19_worst_euler,
                           abs(sum(t19_ga)) / max(abs(t19_ga)))
  } else {
    # The penalty is exactly linear in the edge-end totals, so the true
    # gradient is -(P/s) * count %*% dE/dlog(c) with E smooth and well
    # scaled -- a far tighter reference than Richardson on the 1e6-scale
    # penalty value (which carries ~3e-6 of finite-difference noise).
    t19_n_pen <- t19_n_pen + 1L
    t19_E <- t19_edge_ends(t19_lc)
    t19_uown <- t19_E[t18_cg] -
      t18_dep[cbind(seq_along(t18_cg), t18_cg)]
    t19_count <- tabulate(t18_cg[t19_uown < 0], t18_m)
    t19_gx <- -(1e6 / t18_scale) * as.numeric(
      t19_count %*% numDeriv::jacobian(t19_edge_ends, t19_lc))
    t19_worst_pen <- max(t19_worst_pen,
                         max(abs(t19_ga - t19_gx) / pmax(1, abs(t19_gx))))
  }
}
check("T19 analytic gradient matches numDeriv (likelihood branch)",
      t19_worst_feas < 1e-6,
      sprintf("worst rel diff %.1e", t19_worst_feas))
check("T19 analytic gradient matches numDeriv (penalty branch)",
      t19_n_pen > 0 && t19_worst_pen < 1e-6,
      sprintf("worst rel diff %.1e over %d penalty trials", t19_worst_pen,
              t19_n_pen))
check("T19 Euler identity: log-cell gradient sums to zero",
      t19_worst_euler < 1e-10,
      sprintf("worst rel residual %.1e", t19_worst_euler))
}   # end requireNamespace(numDeriv) guard, T19

# ------------------------------------------------------------------
# TODO(remove-rds-compat): T21/T22 test the RDS-compatibility settings
# (engine = "r", seed_groups = "yhat", seed_depletion = FALSE) and are
# removed together with those options.
# T21/T22: hcg_replicates is output-identical to RDS::HCG.bootstrap --
# same fit + same seed => bit-identical bootstrap samples. T21 uses a
# natural hcg.estimate fit (both small-fraction branches); T22 uses a
# doctored fit that routes draws into an unobserved group, exercising the
# empty-table and seed-pool fallback draws.
# ------------------------------------------------------------------
# source("sim_hcg_m.R") -- now vendored as helper-sim-hcg.R
# PINNED: `ref` is the frozen RDS::HCG.bootstrap output rather than a live
# call. The seed is still set immediately before the RDS2 call, so the RNG
# state RDS2 sees is exactly what it saw when the reference was captured.
t21_run <- function(d, N, sf, B, fit, seed, ref, allow_unidentified = FALSE) {
  set.seed(seed)
  # RDS-compatibility settings: the identity contract holds under these,
  # not under the defaults (observed seeds + seed depletion).
  #
  # rng = "stream" is part of that set. RDS draws all B replicates from one
  # continuous RNG stream; RDS2 defaults to a seed per replicate so that a
  # forked run reproduces a serial one (gap J). The DRAW LOGIC under test is
  # untouched by that choice -- given an RNG state, replicate j is identical
  # either way -- but where replicate j's state comes from is not, so
  # reproducing a whole 25-replicate sequence needs the stream mode.
  mine <- hcg_replicates(boot_fit(list(theta = fit$theta, y_hat = fit$yhat,
                                   weights = fit$weights), outcome = d$outcome, id = d$id, recruiter_id = d$recruiter_id, degree = d$degree, population_size = N, small_fraction = sf), n_samples = B, engine = "r", seed_groups = "yhat", seed_depletion = FALSE, allow_unidentified = allow_unidentified, rng = "stream")
  sum(vapply(seq_len(B), function(j)
    identical(ref[[j]]$degree, unname(mine[[j]]$degree)) &&
    identical(ref[[j]]$outcome,
              as.character(mine[[j]]$outcome)), logical(1)))
}
set.seed(4001)
t21_sim <- simulate_hcg_m(round(1200 * (2:4) / sum(2:4)),
                          lapply(1:3, function(g) seq(g, g + 4)),
                          0.3, 780L, 6L)
t21_d <- t21_sim$data
t21_d$outcome <- factor(as.character(t21_d$outcome))
t21_fit <- oracle$t21_fit                        # PINNED RDS:::hcg.estimate fit
t21_small <- t21_run(t21_d, 1200, sf = TRUE, B = 25, t21_fit, seed = 71,
                     ref = oracle$t21_small)
t21_finite <- t21_run(t21_d, 1200, sf = FALSE, B = 25, t21_fit, seed = 72,
                      ref = oracle$t21_finite)
check("T21 bootstrap output-identical to RDS::HCG.bootstrap",
      t21_small == 25 && t21_finite == 25,
      sprintf("small-fraction %d/25, finite-population %d/25 identical",
              t21_small, t21_finite))

set.seed(31)
t22_n <- 40
t22_d <- data.frame(
  id = as.character(seq_len(t22_n)),
  recruiter_id = c("seed", as.character(seq_len(t22_n - 1))),
  degree = sample(2:6, t22_n, replace = TRUE),
  outcome = factor(rep("A", t22_n), levels = c("A", "B"))
)
t22_fit <- list(theta = rbind(c(0.99, 0.01), c(0.5, 0.5)),
                yhat = c(0.95, 0.05), weights = rep(1, t22_n))
t22_same <- t21_run(t22_d, 400, sf = TRUE, B = 50, t22_fit, seed = 99,
                    ref = oracle$t22, allow_unidentified = TRUE)
check("T22 bootstrap fallback paths identical (doctored empty group)",
      t22_same == 50, sprintf("%d/50 identical", t22_same))

# ------------------------------------------------------------------
# T24/T25: the compiled bootstrap engine (src/hcg_boot_draw.cpp).
# T24: seed-reproducible and structurally valid. T25: distributionally
# equivalent to the R engine -- same fit, large B, group-share and
# mean-degree moments agree within Monte-Carlo tolerance.
# ------------------------------------------------------------------
t24_fit <- list(theta = t21_fit$theta, y_hat = t21_fit$yhat,
                weights = t21_fit$weights)
t24_call <- function(engine, B, seed) {
  set.seed(seed)
  hcg_replicates(boot_fit(t24_fit, outcome = t21_d$outcome, id = t21_d$id, recruiter_id = t21_d$recruiter_id, degree = t21_d$degree, population_size = 1200, small_fraction = FALSE), n_samples = B, engine = engine)
}
t24_a <- t24_call("cpp", 20, seed = 81)
t24_b <- t24_call("cpp", 20, seed = 81)
t24_c <- t24_call("cpp", 20, seed = 82)
t24_valid <- all(vapply(t24_a, function(x) {
  identical(names(x), c("id", "recruiter_id", "degree", "outcome")) &&
    identical(levels(x$outcome), levels(t21_d$outcome)) &&
    !anyNA(x$degree) && all(x$degree > 0) && nrow(x) == nrow(t21_d)
}, logical(1)))
check("T24 cpp bootstrap engine seed-reproducible and valid",
      identical(t24_a, t24_b) && !identical(t24_a, t24_c) && t24_valid)
t24_seed_rows <- which(t21_d$recruiter_id == "seed")
t24_obs_ok <- all(vapply(c("cpp", "r"), function(eng) {
  set.seed(85)
  boots <- hcg_replicates(boot_fit(t24_fit, outcome = t21_d$outcome, id = t21_d$id, recruiter_id = t21_d$recruiter_id, degree = t21_d$degree, population_size = 1200, small_fraction = FALSE), n_samples = 10, engine = eng, seed_groups = "observed")
  all(vapply(boots, function(x)
    identical(as.character(x$outcome[t24_seed_rows]),
              as.character(t21_d$outcome[t24_seed_rows])), logical(1)))
}, logical(1)))
check("T24 seed_groups='observed' holds seeds at observed groups (both engines)",
      t24_obs_ok)

t25_B <- 1500
t25_moments <- function(engine, seed) {
  boots <- t24_call(engine, t25_B, seed)
  shares <- vapply(boots, function(x)
    as.numeric(table(x$outcome)) / nrow(x), numeric(3))
  degs <- vapply(boots, function(x) mean(x$degree), numeric(1))
  list(share = rowMeans(shares), share_sd = apply(shares, 1, sd),
       deg = mean(degs), deg_sd = sd(degs))
}
t25_r <- t25_moments("r", seed = 83)
t25_c <- t25_moments("cpp", seed = 84)
t25_share_z <- max(abs(t25_r$share - t25_c$share) /
                     (sqrt(t25_r$share_sd^2 + t25_c$share_sd^2) /
                        sqrt(t25_B)))
t25_deg_z <- abs(t25_r$deg - t25_c$deg) /
  (sqrt(t25_r$deg_sd^2 + t25_c$deg_sd^2) / sqrt(t25_B))
check("T25 cpp engine distributionally matches R engine",
      t25_share_z < 4 && t25_deg_z < 4,
      sprintf("max share z = %.2f, mean-degree z = %.2f (B = %d each)",
              t25_share_z, t25_deg_z, t25_B))

# ------------------------------------------------------------------
# T23: the C++ reversible fixed point (src/reversible_theta.cpp) is
# BIT-IDENTICAL to the R reference across random count matrices --
# m = 2..6, sparse and dense, structural zeros, table-class inputs with
# dimnames, and the iteration-capped (non-converged) path.
# ------------------------------------------------------------------
set.seed(231)
t23_ok <- TRUE
for (t23_k in 1:150) {
  t23_m <- sample(2:6, 1)
  t23_counts <- matrix(rpois(t23_m^2, sample(c(0.5, 3, 20), 1)),
                       t23_m, t23_m)
  if (t23_k %% 3 == 0) t23_counts[sample(t23_m^2, t23_m)] <- 0L
  t23_input <- if (t23_k %% 5 == 0) {
    t23_tab <- as.table(t23_counts)
    dimnames(t23_tab) <- list(paste0("r", 1:t23_m), paste0("c", 1:t23_m))
    t23_tab
  } else t23_counts
  t23_iter <- if (t23_k %% 7 == 0) 3L else 10000L   # exercise the cap
  t23_ok <- t23_ok && identical(
    hcg_transition(t23_input, max_iterations = t23_iter),
    RDS2:::hcg_transition_r(t23_input, max_iterations = t23_iter))
}
check("T23 C++ reversible fixed point bit-identical to R reference",
      t23_ok, "150 cases incl. tables, zeros, iteration cap")

# ------------------------------------------------------------------
# T26: block-A multistart escapes the zero-in-column local mode. All
# seeds in a rare group + short chains can leave the seeded group with no
# incoming off-diagonal transitions; the reversible warm start then sits
# on the degenerate f_g -> 0 ray and, pre-fix, L-BFGS-B stranded at an
# extreme-homophily mode ~440 nats below the optimum (yhat1 = 0.134 vs
# truth 0.100). The gated multistart recovers the good mode, and the
# estimator warns about the never-recruited-into group.
# ------------------------------------------------------------------
t26_sizes <- c(120L, 1080L)
t26_support <- list(seq(2, 6), seq(3, 7))
set.seed(6002)
for (t26_r in 1:80) {
  t26_sim <- simulate_hcg_m(t26_sizes, t26_support, 0.1, 780L, 78L,
                            seed_group = 1L, chain_size = 10L)
  t26_d <- t26_sim$data
  t26_rec <- t26_d$outcome[match(t26_d$recruiter_id, t26_d$id)]
  if (table(t26_rec, t26_d$outcome)[2, 1] == 0) break
}
t26_warned <- FALSE
t26_fit <- withCallingHandlers(
  hcg_exact(outcome = t26_d$outcome, id = t26_d$id, recruiter_id = t26_d$recruiter_id, degree = t26_d$degree, time = seq_along(t26_d$id), population_size = 1200),
  warning = function(w) {
    if (grepl("never recruited into", conditionMessage(w))) {
      t26_warned <<- TRUE
    }
    invokeRestart("muffleWarning")
  })
check("T26 multistart recovers zero-in-column mode (m=2 corner)",
      t26_warned && abs(t26_fit$y_hat[1] - 0.100) < 0.02,
      sprintf("yhat1 %.4f (truth 0.100, stranded mode gave 0.134); warned %s",
              t26_fit$y_hat[1], t26_warned))

# ------------------------------------------------------------------
# T27: hcg_replicates refuses to manufacture uncertainty from
# unidentifiable fits: zero-in-column data (the T26 dataset) -> error;
# allow_unidentified = TRUE overrides. (The former y_hat*N < n_g
# impossibility refusal was removed by design.)
# ------------------------------------------------------------------
t27_fit <- list(theta = t26_fit$theta, y_hat = t26_fit$y_hat,
                weights = rep(1, nrow(t26_d)))
t27_a <- tryCatch({
  hcg_replicates(boot_fit(t27_fit, outcome = t26_d$outcome, id = t26_d$id, recruiter_id = t26_d$recruiter_id, degree = t26_d$degree, population_size = 1200), n_samples = 2)
  "no error"
}, error = function(e) conditionMessage(e))
t27_c <- tryCatch({
  set.seed(271)
  length(hcg_replicates(boot_fit(t27_fit, outcome = t26_d$outcome, id = t26_d$id, recruiter_id = t26_d$recruiter_id, degree = t26_d$degree, population_size = 1200), n_samples = 2, allow_unidentified = TRUE))
}, error = function(e) -1L)
check("T27 bootstrap errors on unidentified fits",
      grepl("not identified", t27_a) && identical(t27_c, 2L),
      "zero-in-column refused; override honored")

# ------------------------------------------------------------------
# T28: the DUAL structural degeneracy -- a group that recruits but only
# ever within itself (zero outgoing off-diagonal, positive diagonal).
# f_g -> Inf is an exact ray of the reversible fixed point and the fitted
# prevalence is driven toward the upper feasibility bound; per the
# boundary argument this is not rescuable by estimation, so the estimator
# WARNS and the bootstrap REFUSES. Minimal fixture: group A self-recruits
# twice and is recruited into once from B, so only the never-out condition
# fires (incoming > 0 keeps T26/T27's never-in condition silent).
# NOTE m = 3 is required: at m = 2 the two conditions are the same zero
# cell (A never-out == B never-in), so they cannot be separated. Here A
# self-recruits only; B and C exchange; every group has incoming.
# ------------------------------------------------------------------
t28_d <- data.frame(
  id           = c("a1", "b1", "c1", "a2", "a3", "b2", "c2", "b3", "a4"),
  recruiter_id = c("s", "s", "s", "a1", "a2", "b1", "b2", "c2", "b3"),
  degree       = c(3, 4, 5, 3, 3, 4, 5, 4, 3),
  outcome      = factor(c("A", "B", "C", "A", "A", "B", "C", "B", "A"),
                        levels = c("A", "B", "C"))
)
t28_warned <- FALSE
t28_fit <- withCallingHandlers(
  hcg(outcome = t28_d$outcome, id = t28_d$id, recruiter_id = t28_d$recruiter_id, degree = t28_d$degree, population_size = 1e6, small_fraction = TRUE),
  warning = function(w) {
    if (grepl("within themselves", conditionMessage(w))) {
      t28_warned <<- TRUE
    }
    invokeRestart("muffleWarning")
  })
t28_boot_fit <- list(theta = t28_fit$theta, y_hat = t28_fit$y_hat,
                     weights = rep(1, nrow(t28_d)))
t28_err <- tryCatch({
  hcg_replicates(boot_fit(t28_boot_fit, outcome = t28_d$outcome, id = t28_d$id, recruiter_id = t28_d$recruiter_id, degree = t28_d$degree, population_size = 1e6, small_fraction = TRUE), n_samples = 2)
  "no error"
}, error = function(e) conditionMessage(e))
t28_override <- tryCatch({
  set.seed(281)
  length(hcg_replicates(boot_fit(t28_boot_fit, outcome = t28_d$outcome, id = t28_d$id, recruiter_id = t28_d$recruiter_id, degree = t28_d$degree, population_size = 1e6, small_fraction = TRUE), n_samples = 2, allow_unidentified = TRUE))
}, error = function(e) -1L)
check("T28 dual degeneracy: estimator warns, bootstrap refuses",
      t28_warned && grepl("within themselves", t28_err) &&
        identical(t28_override, 2L),
      sprintf("yhat_A %.3f (driven high); warned %s; refused %s; override ok",
              t28_fit$y_hat[1], t28_warned,
              grepl("within themselves", t28_err)))


set.seed(4242)
# ---- T29-T35: design-weighted seeds, small-fraction (S3) fixed point ------
# (SEED_WEIGHTS.md; SEED_IMPLEMENTATION_PLAN.md Step 1)

# Independent implementation of the augmented objective (transition
# multinomial + (S1) weighted seed multinomial), for KKT and cross-checks.
seed_aug_loglik <- function(flow, counts, tally, dbar) {
  f <- rowSums(flow)
  theta <- sweep(flow, 1, pmax(f, .Machine$double.xmin), "/")
  obs <- counts > 0
  value <- sum(counts[obs] * log(theta[obs]))
  if (sum(tally) > 0) {
    y_un <- f / dbar
    y <- y_un / sum(y_un)
    pos <- tally > 0
    if (any(pos & y <= 0)) return(-Inf)
    value <- value + sum(tally[pos] * log(y[pos]))
  }
  value
}
# Max |numeric gradient| over the support cells, in log coordinates.
seed_kkt_gap <- function(flow, counts, tally, dbar, h = 1e-5) {
  support <- flow > 0
  cells <- which(upper.tri(flow, diag = TRUE) & support, arr.ind = TRUE)
  gap <- 0
  for (r in seq_len(nrow(cells))) {
    i <- cells[r, 1]; j <- cells[r, 2]
    up <- flow; dn <- flow
    up[i, j] <- up[j, i] <- flow[i, j] * exp(h)
    dn[i, j] <- dn[j, i] <- flow[i, j] * exp(-h)
    g <- (seed_aug_loglik(up, counts, tally, dbar) -
          seed_aug_loglik(dn, counts, tally, dbar)) / (2 * h)
    gap <- max(gap, abs(g))
  }
  gap
}

t29_counts <- matrix(c(20, 6, 1,
                        3, 30, 9,
                        2, 11, 25), 3, 3, byrow = TRUE)
t29_dbar <- c(5, 4, 3)
t29_r2 <- RDS2:::hcg_transition(t29_counts)
t29_s0 <- RDS2:::reversible_theta_seeded(t29_counts, c(0, 0, 0), t29_dbar)
check("T29 seeded solver with W = 0 reproduces the (R2) fixed point",
      max(abs(t29_r2$theta - t29_s0$theta)) < 1e-9 &&
        max(abs(t29_r2$flow - t29_s0$flow)) < 1e-7,
      sprintf("max theta gap %.1e", max(abs(t29_r2$theta - t29_s0$theta))))

t29_W <- c(4, 6, 10)
t29_fit <- RDS2:::reversible_theta_seeded(t29_counts, t29_W, t29_dbar)
check("T30 KKT: numeric gradient vanishes at the seeded optimum",
      seed_kkt_gap(t29_fit$flow, t29_counts, t29_W, t29_dbar) < 1e-4 &&
        t29_fit$converged,
      sprintf("max |grad| %.2e", seed_kkt_gap(t29_fit$flow, t29_counts,
                                              t29_W, t29_dbar)))

# T31: m = 2 cross-check against direct 2-parameter maximization.
t31_counts <- matrix(c(40, 10, 14, 36), 2, 2, byrow = TRUE)
t31_W <- c(8, 12)
t31_dbar <- c(6, 4)
t31_direct <- local({
  neg <- function(par) {
    a <- plogis(par[1]); b <- plogis(par[2])
    pi1 <- b / (a + b)
    y1 <- (pi1 / t31_dbar[1]) /
      (pi1 / t31_dbar[1] + (1 - pi1) / t31_dbar[2])
    -(t31_counts[1, 1] * log(1 - a) + t31_counts[1, 2] * log(a) +
        t31_counts[2, 1] * log(b) + t31_counts[2, 2] * log(1 - b) +
        t31_W[1] * log(y1) + t31_W[2] * log(1 - y1))
  }
  fit <- optim(c(0, 0), neg, method = "BFGS",
               control = list(reltol = 1e-15, maxit = 1000))
  a <- plogis(fit$par[1]); b <- plogis(fit$par[2])
  pi1 <- b / (a + b)
  y1 <- (pi1 / t31_dbar[1]) /
    (pi1 / t31_dbar[1] + (1 - pi1) / t31_dbar[2])
  list(theta12 = a, theta21 = b, y1 = y1)
})
t31_fit <- RDS2:::reversible_theta_seeded(t31_counts, t31_W, t31_dbar)
t31_y <- (t31_fit$row_flow / t31_dbar) / sum(t31_fit$row_flow / t31_dbar)
check("T31 m=2: seeded fixed point matches direct 2-parameter optimum",
      abs(t31_y[1] - t31_direct$y1) < 1e-6 &&
        abs(t31_fit$theta[1, 2] - t31_direct$theta12) < 1e-6 &&
        abs(t31_fit$theta[2, 1] - t31_direct$theta21) < 1e-6,
      sprintf("y1 %.8f vs direct %.8f", t31_y[1], t31_direct$y1))

# T32: negative-denominator guard -- seed-heavy group that recruits little
# (t_1. = 2 < W_1 = 30, the Hole B-adjacent target case).
t32_counts <- matrix(c(1, 1, 0,
                       5, 20, 6,
                       0, 7, 15), 3, 3, byrow = TRUE)
t32_W <- c(30, 2, 2)
t32_dbar <- c(5, 5, 5)
t32_fit <- RDS2:::reversible_theta_seeded(t32_counts, t32_W, t32_dbar)
t32_gap <- seed_kkt_gap(t32_fit$flow, t32_counts, t32_W, t32_dbar)
t32_y <- (t32_fit$row_flow / t32_dbar) / sum(t32_fit$row_flow / t32_dbar)
t32_y0 <- local({
  r2 <- RDS2:::hcg_transition(t32_counts)
  (r2$row_flow / t32_dbar) / sum(r2$row_flow / t32_dbar)
})
# The monotone line search converges this seed-heavy negative-denominator
# cell (t_1. = 2 < W_1 = 30) to the optimum y1 ~ 0.8535, with y1 pushed up
# by the seed weight vs the unseeded fit. Convergence is declared on the
# objective plateau, which leaves the KKT gap at ~1e-4 on the weakly
# identified within-row theta ridge (y-irrelevant) -- so the threshold is
# loose; correctness is the y1 value.
check("T32 guard: seed-heavy low-recruitment cell converges to the optimum",
      t32_fit$converged && abs(t32_y[1] - 0.8535) < 1e-3 &&
        t32_y[1] > t32_y0[1] && t32_gap < 1e-3,
      sprintf("y1 %.4f (opt 0.8535, unseeded %.3f); KKT gap %.2e; converged %s",
              t32_y[1], t32_y0[1], t32_gap, t32_fit$converged))

# T33: structural zeros stay zero; a seeds-only group (Hole B) lives on its
# diagonal and satisfies its exact first-order condition W_k/f_k = nu/dbar_k.
t33_counts <- matrix(c(25, 8, 0,
                       11, 30, 0,
                       0, 0, 0), 3, 3, byrow = TRUE)
t33_W <- c(5, 3, 4)
t33_dbar <- c(6, 5, 4)
t33_fit <- RDS2:::reversible_theta_seeded(t33_counts, t33_W, t33_dbar)
t33_nu <- sum(t33_W) / sum(t33_fit$row_flow / t33_dbar)
t33_y <- (t33_fit$row_flow / t33_dbar) / sum(t33_fit$row_flow / t33_dbar)
check("T33 Hole B: seeds-only group positive on its diagonal, zeros exact",
      t33_fit$flow[3, 1] == 0 && t33_fit$flow[3, 2] == 0 &&
        t33_fit$flow[3, 3] > 0 && abs(t33_fit$theta[3, 3] - 1) < 1e-12 &&
        abs(t33_W[3] / t33_fit$row_flow[3] - t33_nu / t33_dbar[3]) < 1e-6 &&
        t33_y[3] > 0,
      sprintf("y3 %.4f; FOC gap %.2e", t33_y[3],
              abs(t33_W[3] / t33_fit$row_flow[3] - t33_nu / t33_dbar[3])))

# T34: uniqueness -- from several dispersed starts the plain map lands on
# the same optimum (the seeded objective is effectively unimodal under a
# valid, non-concentrated design; see studies/random_seed/small_fraction
# study 5). Replaces the earlier built-in-multistart check: the solver is a
# single plain map now, and uniqueness is verified by passing explicit
# starts rather than by the function trying many itself.
t34_support <- (t29_counts + t(t29_counts)) > 0
t34_starts <- lapply(1:6, function(s) {
  set.seed(1000 + s)
  J <- matrix(1, nrow(t29_counts), ncol(t29_counts))
  J[t34_support] <- exp(runif(sum(t34_support), -1.5, 1.5))
  J[lower.tri(J)] <- t(J)[lower.tri(J)]
  base <- t29_counts + t(t29_counts)
  base * J
})
t34_ys <- vapply(t34_starts, function(st) {
  f <- RDS2:::reversible_theta_seeded(t29_counts, t29_W, t29_dbar, start = st)
  y <- f$row_flow / t29_dbar; y / sum(y)
}, numeric(nrow(t29_counts)))
t34_spread <- max(apply(t34_ys, 1, function(r) diff(range(r))))
check("T34 uniqueness: 6 dispersed starts reach the same y_hat",
      t34_spread < 1e-5,
      sprintf("max y_hat spread across starts %.2e", t34_spread))

# T35: weight validation and normalization (sum > 1 rule; Kish rescale by
# sum(w^2)/sum(w); single-seed n_eff = 1; finite-population guard).
t35_sim <- simulate_hcg_m(group_size = c(2000, 1000),
                          degree_support = list(4:10, 3:7),
                          lambda = 0.7, n_sample = 150, n_seeds = 10)
t35_d <- t35_sim$data
t35_seed_pos <- t35_d$recruiter_id == "seed"
t35_relative <- ifelse(t35_seed_pos, 0.1, NA)          # sums to 1: relative
t35_warn <- tryCatch({
  withCallingHandlers(
    hcg_small_fraction(outcome = t35_d$outcome, id = t35_d$id, recruiter_id = t35_d$recruiter_id, degree = t35_d$degree, seed_weights = t35_relative),
    warning = function(w) {
      if (grepl("look relative", conditionMessage(w))) {
        invokeRestart("muffleWarning")
      }
    }
  )
}, warning = function(w) NULL)
check("T35 relative weights (sum <= 1) warn and Kish-rescale to n_eff",
      !is.null(t35_warn) && abs(t35_warn$seed_n_eff - 10) < 1e-8,
      sprintf("n_eff %.4f (equal weights: Kish = n_seeds = 10)",
              if (!is.null(t35_warn)) t35_warn$seed_n_eff else NA))
t35_expansion <- ifelse(t35_seed_pos, 300, NA)         # sums to 3000 >> 10
t35_exp_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t35_d$outcome, id = t35_d$id, recruiter_id = t35_d$recruiter_id, degree = t35_d$degree, seed_weights = t35_expansion),
  warning = function(w) invokeRestart("muffleWarning")
)
check("T35 expansion weights (sum > n_seeds) warn and Kish-rescale",
      abs(t35_exp_fit$seed_n_eff - 10) < 1e-8,
      sprintf("n_eff %.4f", t35_exp_fit$seed_n_eff))
t35_bad_nonseed <- ifelse(t35_seed_pos, 1, 2)          # weights on non-seeds
t35_err1 <- tryCatch({
  hcg_small_fraction(outcome = t35_d$outcome, id = t35_d$id, recruiter_id = t35_d$recruiter_id, degree = t35_d$degree, seed_weights = t35_bad_nonseed)
  ""
}, error = function(e) conditionMessage(e))
t35_missing <- ifelse(t35_seed_pos, NA, NA)
t35_missing[which(t35_seed_pos)[1]] <- 1               # only one seed weighted
t35_err2 <- tryCatch({
  hcg_small_fraction(outcome = t35_d$outcome, id = t35_d$id, recruiter_id = t35_d$recruiter_id, degree = t35_d$degree, seed_weights = t35_missing)
  ""
}, error = function(e) conditionMessage(e))
t35_err3 <- tryCatch({
  hcg(outcome = t35_d$outcome, id = t35_d$id, recruiter_id = t35_d$recruiter_id, degree = t35_d$degree, time = seq_along(t35_d$id), population_size = 300, small_fraction = FALSE, seed_weights = ifelse(t35_seed_pos, 1, NA))
  ""
}, error = function(e) conditionMessage(e))
# The finite path accepts seed weights since Step 3; t35_err3 must be "".
check("T35 validation errors: non-seed weights, missing weights; finite ok",
      grepl("non-seed", t35_err1) && grepl("every seed", t35_err2) &&
        t35_err3 == "")
t35_single <- simulate_hcg_m(group_size = c(2000, 1000),
                             degree_support = list(4:10, 3:7),
                             lambda = 0.7, n_sample = 120, n_seeds = 1)
t35_sd <- t35_single$data
t35_sw <- ifelse(t35_sd$recruiter_id == "seed", 5, NA)
t35_single_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t35_sd$outcome, id = t35_sd$id, recruiter_id = t35_sd$recruiter_id, degree = t35_sd$degree, seed_weights = t35_sw),
  warning = function(w) invokeRestart("muffleWarning")
)
check("T35 single seed: weight rescaled to effective size 1",
      abs(t35_single_fit$seed_n_eff - 1) < 1e-12,
      sprintf("n_eff %.4f", t35_single_fit$seed_n_eff))

# T36: no-runaway / no-breakage guard on adversarial cells (regression for
# the solver's convergence design; full sweep in
# studies/random_seed/small_fraction/study4_stress.R). Each must stay
# within the iteration cap with a finite y_hat on the simplex. converged
# may be FALSE on concentrated-weight cells (an accepted tradeoff); the
# correctness guard is a finite, on-simplex y_hat.
t36_cap <- 10000L
t36_yok <- function(fit, dbar) {
  y <- fit$row_flow / dbar
  y <- y / sum(y)
  all(is.finite(y)) && abs(sum(y) - 1) < 1e-8 && all(y >= -1e-12)
}
t36_homophily <- local({
  C <- matrix(0.01, 3, 3); diag(C) <- 1000
  RDS2:::reversible_theta_seeded(C, c(10, 10, 10), c(6, 5, 4))
})
t36_seedheavy <- RDS2:::reversible_theta_seeded(
  matrix(c(1, 2, 1, 3, 4, 2, 1, 2, 3), 3, 3, byrow = TRUE),
  c(50, 40, 45), c(4, 4, 4))
t36_bigm <- local({
  m <- 40; C <- matrix(0, m, m)
  for (i in seq_len(m)) {
    C[i, i] <- 30; j <- i %% m + 1; C[i, j] <- 2; C[j, i] <- 3
  }
  RDS2:::reversible_theta_seeded(C, rep(5, m), seq_len(m) + 1)
})
check("T36 adversarial cells: finite y on simplex, within the iteration cap",
      t36_homophily$iterations <= t36_cap &&
        t36_yok(t36_homophily, c(6, 5, 4)) &&
        t36_seedheavy$iterations <= t36_cap &&
        t36_yok(t36_seedheavy, c(4, 4, 4)) &&
        t36_bigm$iterations <= t36_cap &&
        t36_yok(t36_bigm, seq_len(40) + 1),
      sprintf("homophily %d it (conv %s), seed-heavy %d it, m=40 %d it (cap %d)",
              t36_homophily$iterations, t36_homophily$converged,
              t36_seedheavy$iterations, t36_bigm$iterations, t36_cap))

# ---- T37-T38: finite-population seed addend (SEED_WEIGHTS.md (S2)/(S5);
# plan Step 3). Reuses the T18/T19 fixtures.

# Independent implementation of the seed term ((S2), negative-loglik) and
# its (S5) log-cell gradient, for checking the wired-in versions.
t37_seed_nll <- function(flow, W, md) {
  f <- rowSums(flow)
  -(sum(W[W > 0] * log(f[W > 0])) - sum(W) * log(sum(f / md)))
}
t37_W <- c(9, 4, 14)
# T37a: numeric gradient of the AUGMENTED objective (R reference Eq. (4) +
# independent seed term) matches [cpp gradient + (S5)] on random feasible
# flows in log coordinates.
t37_aug_value <- function(log_cells) {
  fl <- t19_build(exp(log_cells))
  RDS2:::flow_negative_loglik_r(fl, t18_dep, t18_rg, t18_cg, t18_md, 5000,
                                1e6, t18_scale)$value +
    t37_seed_nll(fl, t37_W, t18_md)
}
t37_s5 <- function(log_cells) {
  fl <- t19_build(exp(log_cells))
  f <- rowSums(fl)
  nu <- sum(t37_W) / sum(f / t18_md)
  pg <- t37_W / f - nu / t18_md
  a <- t19_fc[, 1]; b <- t19_fc[, 2]
  -fl[t19_fc] * ifelse(a == b, pg[a], pg[a] + pg[b])
}
set.seed(371)
t37_worst <- 0
# numDeriv is a Suggests; see the T19 guard above.
if (requireNamespace("numDeriv", quietly = TRUE)) {
for (t37_trial in 1:25) {
  t37_lc <- log(rlnorm(nrow(t19_fc), sdlog = 0.5))
  feas <- RDS2:::flow_negative_loglik_r(t19_build(exp(t37_lc)), t18_dep,
                                        t18_rg, t18_cg, t18_md, 5000, 1e6,
                                        t18_scale)$feasible
  if (!feas) next
  t37_ga <- t19_grad(t37_lc) + t37_s5(t37_lc)
  t37_gn <- numDeriv::grad(t37_aug_value, t37_lc, method = "Richardson")
  t37_worst <- max(t37_worst,
                   max(abs(t37_ga - t37_gn) / pmax(1, abs(t37_gn))))
}
# Threshold 1e-5: the (S5) seed part alone matches numDeriv at ~1e-7;
# the residual is the Eq. (4) gradient's own finite-difference noise
# floor on these draws (T19 measures ~2e-6 on the same points).
check("T37 augmented gradient (Eq.(4) + (S5)) matches numDeriv",
      t37_worst < 1e-5, sprintf("worst rel diff %.1e", t37_worst))
}   # end requireNamespace(numDeriv) guard, T37

# T37b: NULL and all-zero seed_tally give the identical hcg_transition_ml
# fit (bit-identity of the unseeded path).
t37_fs <- RDS2:::hcg_transition(matrix(c(30, 8, 3, 9, 40, 6, 2, 7,
                                               25), 3, 3, byrow = TRUE))$flow
t37_null <- RDS2:::hcg_transition_ml(t37_fs, t18_rg, t18_cg, t18_dep,
                                     t18_md, 5000)
t37_zero <- RDS2:::hcg_transition_ml(t37_fs, t18_rg, t18_cg, t18_dep,
                                     t18_md, 5000, seed_tally = c(0, 0, 0))
check("T37 zero seed tally bit-identical to NULL (unseeded reduction)",
      identical(t37_null$flow, t37_zero$flow) &&
        identical(t37_null$log_likelihood, t37_zero$log_likelihood))

# T37c: with seed weight the fit moves, and no jittered re-optimization of
# the augmented objective finds a better point (the wired objective is the
# optimized one).
t37_seeded <- RDS2:::hcg_transition_ml(t37_fs, t18_rg, t18_cg, t18_dep,
                                       t18_md, 5000, seed_tally = t37_W)
t37_obj_at <- function(flow) {
  RDS2:::flow_negative_loglik_r(flow, t18_dep, t18_rg, t18_cg, t18_md,
                                5000, 1e6, t18_scale)$value +
    t37_seed_nll(flow, t37_W, t18_md)
}
set.seed(372)
t37_best_alt <- Inf
for (t37_s in 1:5) {
  jit <- t37_fs * exp(matrix(runif(9, -0.8, 0.8), 3, 3))
  jit <- (jit + t(jit)) / 2
  alt <- tryCatch(RDS2:::hcg_transition_ml(jit, t18_rg, t18_cg, t18_dep,
                                           t18_md, 5000,
                                           seed_tally = t37_W),
                  error = function(e) NULL)
  if (!is.null(alt)) t37_best_alt <- min(t37_best_alt,
                                         t37_obj_at(alt$flow))
}
check("T37 seeded finite fit moves and is not beaten by jittered restarts",
      max(abs(t37_seeded$flow - t37_null$flow)) > 1e-6 &&
        t37_obj_at(t37_seeded$flow) <= t37_best_alt + 1e-5,
      sprintf("obj %.6f vs best alt %.6f",
              t37_obj_at(t37_seeded$flow), t37_best_alt))

# T38: end-to-end -- the seeded finite-population dual fit runs, returns a
# simplex y_hat with seed diagnostics, and the NULL path is unaffected.
set.seed(381)
t38_sim <- simulate_hcg_m(round(2000 * (5:3) / sum(5:3)),
                          list(4:12, 3:9, 2:7), 0.5, 700L, 60L)
t38_d <- t38_sim$data
t38_sw <- ifelse(t38_d$recruiter_id == "seed", 1, NA)
t38_f0 <- hcg(outcome = t38_d$outcome, id = t38_d$id, recruiter_id = t38_d$recruiter_id, degree = t38_d$degree, time = seq_along(t38_d$id), population_size = 2000, small_fraction = FALSE)
t38_f1 <- hcg(outcome = t38_d$outcome, id = t38_d$id, recruiter_id = t38_d$recruiter_id, degree = t38_d$degree, time = seq_along(t38_d$id), population_size = 2000, small_fraction = FALSE, seed_weights = t38_sw)
# T39: the PARAMETRIC seed redraw (SEED_WEIGHTS.md section 6.2; plan
# Step 4). Replicate seed groups are drawn iid from fit$y_hat, degrees
# come from the drawn group's fitted degree table, and slot weights stay
# fixed at the observed w. Pinned with seed_redraw = "srs": this test is
# the srs scheme's contract; the default is the tilted resample
# (SEED_BOOTSTRAP.md), whose contract lives in test-seed-redraw.R.
t39_n_seed <- 8L
t39_w_vals <- c(1, 1, 2, 2, 3, 3, 4, 4)
t39_d <- local({
  set.seed(391)
  sim <- simulate_hcg_m(c(2000, 1000), list(4:10, 3:7), 0.6, 160L,
                        t39_n_seed)
  sim$data
})
t39_sp <- t39_d$recruiter_id == "seed"
t39_sw <- rep(NA_real_, nrow(t39_d)); t39_sw[t39_sp] <- t39_w_vals
t39_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t39_d$outcome, id = t39_d$id, recruiter_id = t39_d$recruiter_id, degree = t39_d$degree, seed_weights = t39_sw),
  warning = function(w) invokeRestart("muffleWarning"))
t39_fit$weights <- rep(1, nrow(t39_d))
t39_gof <- function(eng) {
  set.seed(392)
  reps <- hcg_replicates(boot_fit(t39_fit, outcome = t39_d$outcome, id = t39_d$id, recruiter_id = t39_d$recruiter_id, degree = t39_d$degree, population_size = 1e5, small_fraction = TRUE, seed_weights = t39_sw), n_samples = 250L, seed_redraw = "srs", engine = eng)
  drawn_groups <- unlist(lapply(reps, function(b)
    as.integer(b$outcome[t39_sp])))
  observed <- tabulate(drawn_groups, 2L)
  expected <- length(drawn_groups) * t39_fit$y_hat
  group_degrees <- lapply(1:2, function(g)
    sort(unique(t39_d$degree[as.integer(t39_d$outcome) == g])))
  degree_ok <- all(vapply(reps, function(b) {
    g <- as.integer(b$outcome[t39_sp])
    all(mapply(function(gg, dd) dd %in% group_degrees[[gg]], g,
               b$degree[t39_sp]))
  }, logical(1)))
  list(chisq = sum((observed - expected)^2 / expected),
       degree_ok = degree_ok,
       col_ok = all(vapply(reps, function(b)
         all(is.na(b$seed_weights[!t39_sp])) &&
           all(b$seed_weights[t39_sp] == t39_w_vals), logical(1))))
}
t39_r <- t39_gof("r"); t39_cpp <- t39_gof("cpp")
t39_crit <- qchisq(0.999, df = 1)   # 10.8
check("T39 parametric seed redraw: groups ~ y_hat (GOF both engines)",
      t39_r$chisq < t39_crit && t39_cpp$chisq < t39_crit &&
        t39_r$degree_ok && t39_cpp$degree_ok &&
        t39_r$col_ok && t39_cpp$col_ok,
      sprintf("chisq r %.1f cpp %.1f (crit %.1f); degrees in-table %s/%s; slot weights fixed %s/%s",
              t39_r$chisq, t39_cpp$chisq, t39_crit,
              t39_r$degree_ok, t39_cpp$degree_ok,
              t39_r$col_ok, t39_cpp$col_ok))
t39_e1 <- tryCatch({
  hcg_replicates(boot_fit(t39_fit, outcome = t39_d$outcome, id = t39_d$id, recruiter_id = t39_d$recruiter_id, degree = t39_d$degree, population_size = 1e5, small_fraction = TRUE, seed_weights = t39_sw), n_samples = 2L, seed_groups = "yhat")
  ""
}, error = function(e) conditionMessage(e))
t39_e2 <- tryCatch({
  hcg_replicates(boot_fit(t39_fit, outcome = t39_d$outcome, id = t39_d$id, recruiter_id = t39_d$recruiter_id, degree = t39_d$degree, population_size = 1e5, small_fraction = TRUE, seed_weights = t39_w_vals), n_samples = 2L)  # wrong length
  ""
}, error = function(e) conditionMessage(e))
check("T39 parametric seed redraw validation: yhat mode and length error",
      grepl("observed", t39_e1) && grepl("one entry per subject", t39_e2))

check("T38 seeded finite-population dual fit: converges, simplex, wired",
      t38_f1$converged && abs(sum(t38_f1$y_hat) - 1) < 1e-8 &&
        !is.null(t38_f1$seed_tally) && is.finite(t38_f1$seed_chi_sq) &&
        max(abs(t38_f1$y_hat - t38_f0$y_hat)) > 1e-6 &&
        abs(t38_f1$seed_n_eff - 60) < 1e-8,
      sprintf("yhat %s (unseeded %s), chi2 %.3f",
              paste(sprintf("%.3f", t38_f1$y_hat), collapse = "/"),
              paste(sprintf("%.3f", t38_f0$y_hat), collapse = "/"),
              t38_f1$seed_chi_sq))

# ---- T40: (S10) sample weights out (SEED_WEIGHTS.md section 6.4; plan
# Step 5). Uses the T38 finite sim data and a fresh small-fraction sim.
set.seed(401)
t40_sim <- simulate_hcg_m(c(20000, 10000), list(4:10, 3:8), 0.5, 460L, 60L)
t40_d <- t40_sim$data
t40_sp <- t40_d$recruiter_id == "seed"
t40_sw <- rep(NA_real_, nrow(t40_d))
t40_sw[t40_sp] <- rep(c(1, 2, 4), length.out = sum(t40_sp))  # heterogeneous
t40_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t40_d$outcome, id = t40_d$id, recruiter_id = t40_d$recruiter_id, degree = t40_d$degree, seed_weights = t40_sw),
  warning = function(w) invokeRestart("muffleWarning"))
# Everything is derived from the fit: an unseeded fit gives the standard
# construction, a seeded fit the (S10) construction, and a fit with
# population_size carries group_size (hence N) into the weights.
t40_fit0 <- hcg_small_fraction(outcome = t40_d$outcome, id = t40_d$id, recruiter_id = t40_d$recruiter_id, degree = t40_d$degree)
t40_fitN1 <- withCallingHandlers(
  hcg_small_fraction(outcome = t40_d$outcome, id = t40_d$id, recruiter_id = t40_d$recruiter_id, degree = t40_d$degree, population_size = 1e5, seed_weights = t40_sw),
  warning = function(w) invokeRestart("muffleWarning"))
t40_fitN2 <- withCallingHandlers(
  hcg_small_fraction(outcome = t40_d$outcome, id = t40_d$id, recruiter_id = t40_d$recruiter_id, degree = t40_d$degree, population_size = 1e6, seed_weights = t40_sw),
  warning = function(w) invokeRestart("muffleWarning"))
t40_w0 <- rds_weights(t40_fit0)
t40_w1 <- rds_weights(t40_fit)
t40_wN1 <- rds_weights(t40_fitN1)
t40_wN2 <- rds_weights(t40_fitN2)
t40_rel <- function(w) w$weights / sum(w$weights)
t40_shares <- tapply(t40_w1$weights, t40_d$outcome, sum) /
  sum(t40_w1$weights)
# unseeded reduction: weight * degree constant within group over the
# RECRUITS; seeds are conditioned on, and on the small-fraction path the
# certainty-unit weight's N -> Inf limit is 0.
t40_is_seed <- !(t40_d$recruiter_id %in% t40_d$id)
t40_g1 <- t40_d$outcome == "g1" & !t40_is_seed
t40_wd <- t40_w0$weights[t40_g1] * t40_d$degree[t40_g1]
check("T40 weights: unseeded reduction (1/degree in-group), shares = y_hat",
      sd(t40_wd) / mean(t40_wd) < 1e-12 &&
        all(t40_w0$weights[t40_is_seed] == 0) &&
        max(abs(t40_shares - t40_fit$y_hat)) < 1e-10,
      sprintf("CV(w*d) %.1e; max share gap %.1e",
              sd(t40_wd) / mean(t40_wd),
              max(abs(t40_shares - t40_fit$y_hat))))
check("T40 weights: N-free form matches N-form (Decision 1b cancellation)",
      max(abs(t40_rel(t40_wN1) - t40_rel(t40_wN2))) < 1e-5 &&
        max(abs(t40_rel(t40_w1) - t40_rel(t40_wN2))) < 1e-5,
      sprintf("rel-weight gaps %.1e / %.1e",
              max(abs(t40_rel(t40_wN1) - t40_rel(t40_wN2))),
              max(abs(t40_rel(t40_w1) - t40_rel(t40_wN2)))))
# invariance to w -> c*w (only relative seed weights matter)
t40_fitc <- withCallingHandlers(
  hcg_small_fraction(outcome = t40_d$outcome, id = t40_d$id, recruiter_id = t40_d$recruiter_id, degree = t40_d$degree, seed_weights = t40_sw * 37),
  warning = function(w) invokeRestart("muffleWarning"))
t40_w1c <- rds_weights(t40_fitc)
check("T40 weights: invariant to seed-weight rescaling",
      max(abs(t40_rel(t40_w1c) - t40_rel(t40_w1))) < 1e-12)
# multiplicity + design ordering, on a hand-built micro-example where the
# comparisons exist by construction: two same-group same-degree seeds with
# w = 1 vs 4 (weight must increase in w), and a same-group same-degree
# recruit. A seed with w below the seed-mean has a LARGER TLS channel than
# the recruits' imputed average (pi_T = sum(w)/w_s > n_seeds), so it must
# weigh LESS than the recruit; a seed with w above the mean must weigh
# MORE.
t40_mi <- data.frame(
  id = as.character(1:8),
  recruiter_id = c("s", "s", "s", "1", "2", "3", "6", "4"),
  degree = c(5, 5, 4, 5, 6, 4, 5, 5),
  outcome = factor(c("g1", "g1", "g2", "g1", "g1", "g2", "g2", "g1")),
  stringsAsFactors = FALSE)
t40_mi_sw <- c(1, 4, 2, NA, NA, NA, NA, NA)
t40_mi_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t40_mi$outcome, id = t40_mi$id, recruiter_id = t40_mi$recruiter_id, degree = t40_mi$degree, seed_weights = t40_mi_sw),
  warning = function(w) invokeRestart("muffleWarning"))
t40_mi_w <- rds_weights(t40_mi_fit)$weights
# rows: 1 = seed(g1,d5,w=1), 2 = seed(g1,d5,w=4), 4 = recruit(g1,d5);
# seed mean w = 7/3, so w=1 < mean < w=4.
check("T40 weights: seed weight monotone in w; brackets same-degree recruit",
      t40_mi_w[1] < t40_mi_w[2] &&
        t40_mi_w[1] < t40_mi_w[4] && t40_mi_w[2] > t40_mi_w[4],
      sprintf("seed w=1: %.3g < recruit: %.3g < seed w=4: %.3g",
              t40_mi_w[1], t40_mi_w[4], t40_mi_w[2]))
# finite-population fit: ss method runs and calibrates
t40_wss <- rds_weights(t38_f1)
t40_ss_shares <- tapply(t40_wss$weights, t38_d$outcome, sum) / 2000
check("T40 weights: ss method auto-selected for finite fit, calibrates",
      t40_wss$method == "ss" &&
        max(abs(t40_ss_shares - t38_f1$y_hat)) < 1e-10,
      sprintf("max share gap %.1e", max(abs(t40_ss_shares - t38_f1$y_hat))))


# ---- T41: rds_seed_weights (ungrouped SS/VH; plan Step 5b) -- the m = 1
# case of the section 6.4 construction. Keystone check: a single-group HCG
# fit run through rds_weights must reproduce it.
set.seed(411)
# hand-rolled single-group RDS (simulate_hcg_m does not support m = 1)
t41_n <- 260L
t41_d <- data.frame(
  id = as.character(seq_len(t41_n)),
  recruiter_id = c(rep("s", 30L),
                   as.character(sample.int(30L, t41_n - 30L,
                                           replace = TRUE))),
  degree = sample(3:9, t41_n, replace = TRUE),
  outcome = factor(rep("g1", t41_n)),
  stringsAsFactors = FALSE)
t41_sp <- t41_d$recruiter_id == "s"
t41_sw <- rep(NA_real_, nrow(t41_d))
t41_sw[t41_sp] <- rep(c(1, 2, 3), length.out = sum(t41_sp))
t41_rel <- function(w) w / sum(w)
# VH path vs m=1 small-fraction HCG
t41_hfit <- withCallingHandlers(
  hcg_small_fraction(outcome = t41_d$outcome, id = t41_d$id, recruiter_id = t41_d$recruiter_id, degree = t41_d$degree, seed_weights = t41_sw),
  warning = function(w) invokeRestart("muffleWarning"))
t41_hw <- rds_weights(t41_hfit)$weights
# Plan 12 invariant 23: this cross-implementation check used to run through
# rds_weights.default (deleted); it now goes through the front door, which
# is the only seeded SS/VH surface. The construction being compared is the
# same one.
t41_rw <- rds_estimate(outcome, id, recruiter_id, degree, data = t41_d,
                       method = "ss", seed_weights = t41_sw)$fit$weights
check("T41 VH path == m=1 HCG small-fraction weights",
      max(abs(t41_rel(t41_hw) - t41_rel(t41_rw))) < 1e-10,
      sprintf("max rel gap %.1e",
              max(abs(t41_rel(t41_hw) - t41_rel(t41_rw)))))
# SS path vs m=1 finite-population HCG
t41_hfit2 <- withCallingHandlers(
  hcg(outcome = t41_d$outcome, id = t41_d$id, recruiter_id = t41_d$recruiter_id, degree = t41_d$degree, time = seq_along(t41_d$id), population_size = 3000, small_fraction = FALSE, seed_weights = t41_sw),
  warning = function(w) invokeRestart("muffleWarning"))
t41_hw2 <- rds_weights(t41_hfit2)$weights
t41_rw2 <- rds_estimate(outcome, id, recruiter_id, degree, data = t41_d,
                        method = "ss", population_size = 3000,
                        seed_weights = t41_sw)$fit$weights
check("T41 SS path == m=1 HCG finite-population weights",
      max(abs(t41_rel(t41_hw2) - t41_rel(t41_rw2))) < 1e-5,
      sprintf("max rel gap %.1e",
              max(abs(t41_rel(t41_hw2) - t41_rel(t41_rw2)))))
t41_e1 <- tryCatch({
  rds_estimate(outcome, id, recruiter_id, degree, data = t41_d, method = "ss",
               seed_weights = rep(NA_real_, nrow(t41_d))); ""
}, error = function(e) conditionMessage(e))
check("T41 validation: seed weights not matching the tree refused",
      grepl("NA pattern|exactly the seed rows", t41_e1))


# ---- T42: seeded-diagonal support rule (every seeded group owns its
# diagonal; self-collapsing when W_k <= t_k.). The one-recruitment corner
# (m = 5, seeds in 4 groups) with ASYMMETRIC weights is where the old
# Hole-B-only support returned a wrong (tied) MLE.
t42_lv <- paste0("g", 1:5)
t42_d <- data.frame(
  id = as.character(1:9),
  recruiter_id = c(rep("s", 8), "1"),
  degree = c(5, 7, 4, 6, 3, 8, 5, 6, 5),
  outcome = factor(c("g1", "g1", "g2", "g2", "g3", "g3", "g4", "g4",
                     "g5"), levels = t42_lv),
  stringsAsFactors = FALSE)
t42_sw <- c(10, 10, .2, .2, .2, .2, .2, .2, NA)
t42_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t42_d$outcome, id = t42_d$id, recruiter_id = t42_d$recruiter_id, degree = t42_d$degree, seed_weights = t42_sw),
  warning = function(w) invokeRestart("muffleWarning"))
# direct numerical optimization of the augmented objective over the SAME
# widened support (F15, F11, D22, D33, D44), independent implementation
t42_direct <- local({
  W <- t42_fit$seed_tally
  md <- t42_fit$mean_degree
  obj <- function(z) {
    F15 <- exp(z[1]); F11 <- exp(z[2]); D <- exp(z[3:5])
    f <- c(F15 + F11, D[1], D[2], D[3], F15)
    y <- (f / md) / sum(f / md)
    -(log(F15 / f[1]) + sum(W[W > 0] * log(y[W > 0])))
  }
  o <- optim(rep(0, 5), obj, method = "BFGS",
             control = list(maxit = 2000, reltol = 1e-15))
  F15 <- exp(o$par[1]); F11 <- exp(o$par[2]); D <- exp(o$par[3:5])
  f <- c(F15 + F11, D[1], D[2], D[3], F15)
  (f / md) / sum(f / md)
})
check("T42 asymmetric surplus: fit matches direct optimum, breaks the tie",
      max(abs(t42_fit$y_hat - t42_direct)) < 1e-4 &&
        t42_fit$y_hat[1] > t42_fit$y_hat[5] + 0.01,
      sprintf("yhat %s vs direct %s",
              paste(sprintf("%.3f", t42_fit$y_hat), collapse = "/"),
              paste(sprintf("%.3f", t42_direct), collapse = "/")))
# collapse property: a zero-diagonal row with W_k < t_k. keeps its opened
# diagonal at (numerically) zero and the estimate matches the
# no-diagonal direct optimum
t42_counts <- matrix(c(0, 6, 2,
                       5, 30, 4,
                       3, 5, 20), 3, 3, byrow = TRUE)  # t_11 = 0
t42_W2 <- c(2, 6, 5)                                    # W_1 < t_1. = 8
t42_db <- c(5, 4, 3)
t42_f2 <- RDS2:::reversible_theta_seeded(t42_counts, t42_W2, t42_db)
check("T42 collapse: no-surplus opened diagonal stays at the boundary",
      t42_f2$flow[1, 1] < 1e-6 * max(t42_f2$flow),
      sprintf("F11 = %.2e (max flow %.2f)", t42_f2$flow[1, 1],
              max(t42_f2$flow)))


# T43: the seeded-diagonal support in the FINITE branch, on CONSISTENT
# subject-level data (transition table realized as an actual recruitment
# tree). The warm start carries opened diagonals into hcg_transition_ml's
# free cells; the scale pin must never be a collapsing diagonal (fixed
# 2026-07-24: pin the largest warm-start cell on the seeded path). Group
# 1 has t_11 = 0 in both variants; seeds per group control the surplus.
t43_mk <- function(tab, n_seed_per) {
  set.seed(431)
  ids <- 0; rows <- list(); seed_ids <- character(0)
  for (g in 1:3) for (j in seq_len(n_seed_per[g])) {
    ids <- ids + 1
    rows[[ids]] <- data.frame(id = as.character(ids), recruiter_id = "s",
      degree = sample(3:9, 1), outcome = paste0("g", g),
      stringsAsFactors = FALSE)
    seed_ids <- c(seed_ids, as.character(ids))
  }
  members <- split(seed_ids, rep(1:3, n_seed_per))
  names(members) <- as.character(1:3)
  for (gf in 1:3) for (gt in 1:3) {
    k <- tab[gf, gt]
    if (k == 0) next
    for (r in seq_len(k)) {
      ids <- ids + 1
      rec <- sample(members[[as.character(gf)]], 1)
      rows[[ids]] <- data.frame(id = as.character(ids), recruiter_id = rec,
        degree = sample(3:9, 1), outcome = paste0("g", gt),
        stringsAsFactors = FALSE)
      members[[as.character(gt)]] <-
        c(members[[as.character(gt)]], as.character(ids))
    }
  }
  d <- do.call(rbind, rows)
  d$outcome <- factor(d$outcome, levels = paste0("g", 1:3))
  d
}
t43_tab_ns <- matrix(c(0, 45, 25, 40, 120, 30, 20, 35, 80), 3, 3,
                     byrow = TRUE)                # t_1. = 70 >> seeds
t43_d1 <- t43_mk(t43_tab_ns, c(10, 10, 10))
t43_sw1 <- rep(NA_real_, nrow(t43_d1))
t43_sw1[t43_d1$recruiter_id == "s"] <- 1
t43_f1 <- withCallingHandlers(
  hcg(outcome = t43_d1$outcome, id = t43_d1$id, recruiter_id = t43_d1$recruiter_id, degree = t43_d1$degree, time = seq_along(t43_d1$id), population_size = 4000, small_fraction = FALSE, seed_weights = t43_sw1),
  warning = function(w) invokeRestart("muffleWarning"))
t43_tab_s <- matrix(c(0, 3, 1, 40, 120, 30, 20, 35, 80), 3, 3,
                    byrow = TRUE)                 # t_1. = 4 < 20 seeds
t43_d2 <- t43_mk(t43_tab_s, c(20, 5, 5))
t43_sw2 <- rep(NA_real_, nrow(t43_d2))
t43_sw2[t43_d2$recruiter_id == "s"] <- 1
t43_f2 <- withCallingHandlers(
  hcg(outcome = t43_d2$outcome, id = t43_d2$id, recruiter_id = t43_d2$recruiter_id, degree = t43_d2$degree, time = seq_along(t43_d2$id), population_size = 4000, small_fraction = FALSE, seed_weights = t43_sw2),
  warning = function(w) invokeRestart("muffleWarning"))
check("T43 finite branch: no-surplus diagonal collapses, surplus interior",
      t43_f1$converged &&
        t43_f1$flow[1, 1] / max(t43_f1$flow) < 1e-8 &&
        t43_f2$converged &&
        t43_f2$flow[1, 1] / max(t43_f2$flow) > 1e-4,
      sprintf("collapsed rel %.1e; surplus rel %.3f",
              t43_f1$flow[1, 1] / max(t43_f1$flow),
              t43_f2$flow[1, 1] / max(t43_f2$flow)))

# ---- T44: the C++ port of the seeded fixed point agrees with the R
# reference (SEED_IMPLEMENTATION_PLAN.md Step 7). The R implementation
# reversible_theta_seeded_r is the oracle; the shipped
# reversible_theta_seeded calls src/reversible_theta_seeded.cpp. Checks the
# structural corners (Hole B, the seeded diagonal opened and collapsed, the
# fused pair, the unseeded reduction) plus a randomized battery, and
# requires identical iteration counts and convergence flags -- a weaker
# tolerance would hide a solver that takes a different path.
t44_cases <- list(
  list("unseeded", matrix(c(10, 3, 2, 4, 20, 5, 1, 6, 15), 3, 3, byrow = TRUE),
       c(0, 0, 0), c(5, 6, 7)),
  list("ordinary", matrix(c(10, 3, 2, 4, 20, 5, 1, 6, 15), 3, 3, byrow = TRUE),
       c(4, 5, 6), c(5, 6, 7)),
  list("hole B", matrix(c(10, 3, 0, 4, 20, 0, 0, 0, 0), 3, 3, byrow = TRUE),
       c(2, 3, 5), c(5, 6, 7)),
  list("seed-heavy", matrix(c(10, 3, 2, 4, 20, 5, 1, 6, 15), 3, 3, byrow = TRUE),
       c(200, 5, 6), c(5, 6, 7)),
  list("one-recruit corner", local({ z <- matrix(0, 5, 5); z[1, 5] <- 1; z }),
       c(1, 1, 1, 1, 0), rep(5, 5)),
  list("fused plateau", local({ z <- matrix(0, 5, 5); z[5, 1] <- 200; z }),
       c(0, 300, 300, 300, 300), rep(5, 5)),
  list("starfish", local({ z <- matrix(0, 5, 5); z[2, 1] <- 1; z[3, 1] <- 1
                           z[4, 1] <- 1; z[5, 1] <- 4; z }),
       c(0, 10, 10, 10, 10), rep(5, 5))
)
t44_worst <- 0
t44_worst_ll <- 0
t44_path_ok <- TRUE
t44_rel_ll <- function(a, b) {
  if (is.na(a$loglik) || is.na(b$loglik)) return(0)
  abs(a$loglik - b$loglik) / max(1, abs(a$loglik))
}
for (case in t44_cases) {
  a <- RDS2:::reversible_theta_seeded_r(case[[2]], case[[3]], case[[4]])
  b <- RDS2:::reversible_theta_seeded(case[[2]], case[[3]], case[[4]])
  ya <- rowSums(a$flow) / case[[4]]; ya <- ya / sum(ya)
  yb <- rowSums(b$flow) / case[[4]]; yb <- yb / sum(yb)
  t44_worst <- max(t44_worst, max(abs(ya - yb)))
  t44_worst_ll <- max(t44_worst_ll, t44_rel_ll(a, b))
  if (a$iterations != b$iterations || a$converged != b$converged) {
    t44_path_ok <- FALSE
  }
}
set.seed(4411)
for (trial in 1:40) {
  m <- sample(2:6, 1)
  cnt <- matrix(rpois(m * m, sample(c(0.3, 2, 15), 1)), m, m)
  W <- if (runif(1) < 0.15) rep(0, m) else
    round(runif(m, 0, sample(c(3, 30, 300), 1)), 3)
  db <- runif(m, 2, 15)
  ok <- tryCatch({ RDS2:::reversible_theta_seeded_r(cnt, W, db); TRUE },
                 error = function(e) FALSE)
  if (!ok) next
  a <- RDS2:::reversible_theta_seeded_r(cnt, W, db)
  b <- RDS2:::reversible_theta_seeded(cnt, W, db)
  ya <- rowSums(a$flow) / db; ya <- ya / sum(ya)
  yb <- rowSums(b$flow) / db; yb <- yb / sum(yb)
  t44_worst <- max(t44_worst, max(abs(ya - yb)))
  t44_worst_ll <- max(t44_worst_ll, t44_rel_ll(a, b))
  if (a$converged != b$converged) t44_path_ok <- FALSE
}
# Tolerances, and why they differ. The OBJECTIVE is the tight invariant --
# both implementations must locate the same optimum value. The ARGMIN is
# not always well conditioned: in the extreme seed-heavy regime (this
# battery generates W ~ 300 against recruitment row sums of 1-4) the
# augmented objective has a nearly flat ridge, the map crawls for
# thousands of iterations, and the objective-improvement stopping rule
# fires while the iterate is still drifting along it. The two
# implementations then stop at slightly different points on the same
# ridge: worst case measured at 3.4e-8 in yhat while the log-likelihoods
# agree to 5.4e-13 relative, and TIGHTENING tol makes the yhat gap larger
# (1.7e-6 at tol = 1e-16), which is the signature of a flat direction
# rather than of a semantic difference. 1e-6 on yhat is far below any
# statistically meaningful resolution; 1e-10 on the relative objective is
# the real regression guard.
check("T44 C++ seeded solver matches the R reference",
      t44_worst < 1e-6 && t44_worst_ll < 1e-10 && t44_path_ok,
      sprintf("worst |dy| %.2e, worst rel |dloglik| %.2e over %d cases; same path %s",
              t44_worst, t44_worst_ll, length(t44_cases) + 40L, t44_path_ok))
# The unseeded reduction must be EXACT: it is the (R2) contraction, and the
# port must not perturb the no-seed path at all.
t44_u <- matrix(c(10, 3, 2, 4, 20, 5, 1, 6, 15), 3, 3, byrow = TRUE)
check("T44 unseeded path is bit-identical",
      identical(RDS2:::reversible_theta_seeded_r(t44_u, c(0, 0, 0),
                                                 c(5, 6, 7))$flow,
                RDS2:::reversible_theta_seeded(t44_u, c(0, 0, 0),
                                               c(5, 6, 7))$flow),
      "flow matrices identical")

# ---- T45: hcg_replicates(parallel = , ncores = ). Phase 3 made `parallel`
# and `ncores` PURE PERFORMANCE KNOBS: per-replicate seeds are drawn once in
# the parent, so slot j's RNG state is a property of j and not of which
# worker picked it up. The contract is therefore stronger than it was --
# same seed, same replicates, whatever `parallel` and `ncores` say -- and it
# holds under the caller's own generator with no RNGkind() call anywhere.
# Also checked: retries accumulate across workers, a replicate's error is
# re-raised as the original condition rather than mclapply's try-error
# wrapper, and the session RNG is left in one state by both paths.
# Forking is unavailable on Windows, where the option falls back to serial.
set.seed(4501)
t45_sim <- simulate_hcg_m(c(700, 500), list(3:9, 3:9), 0.4, 260L, 40L)
t45_d <- t45_sim$data
t45_fit <- withCallingHandlers(
  hcg_small_fraction(outcome = t45_d$outcome, id = t45_d$id, recruiter_id = t45_d$recruiter_id, degree = t45_d$degree),
  warning = function(w) invokeRestart("muffleWarning"))
t45_fit$weights <- rep(1, nrow(t45_d))
t45_boot_fit <- boot_fit(t45_fit, outcome = t45_d$outcome, id = t45_d$id,
                         recruiter_id = t45_d$recruiter_id,
                         degree = t45_d$degree, population_size = 1200,
                         small_fraction = TRUE)
t45_boot <- function(fun = function(b) mean(b$degree), ...)
  hcg_replicates(t45_boot_fit, n_samples = 24L, fun = fun, ...)

t45_kind_before <- RNGkind()
set.seed(451); t45_default <- t45_boot()
set.seed(451); t45_serial <- t45_boot(parallel = FALSE)
set.seed(452); t45_other <- t45_boot()
check("T45 the serial path is reproducible from the caller's seed alone",
      identical(t45_default, t45_serial) &&
        !identical(t45_default, t45_other) &&
        identical(attr(t45_default, "retries"), attr(t45_serial, "retries")),
      sprintf("%d replicates, retries %d", length(t45_default),
              attr(t45_default, "retries")))

# The RNG state must be left in ONE place regardless of path, and the
# generator kind must be exactly what the caller had. A forked worker cannot
# write back, so the serial path restores rather than accumulating.
set.seed(451); t45_boot(); t45_state_serial <- .Random.seed
check("T45 the generator kind is untouched",
      identical(RNGkind(), t45_kind_before),
      paste(RNGkind(), collapse = ", "))

if (.Platform$OS.type == "windows") {
  check("T45 parallel path (skipped: no fork on Windows)", TRUE, "skipped")
} else {
  # 2 cores, not 3: R CMD check --as-cran sets _R_CHECK_LIMIT_CORES_, and
  # parallel::mclapply refuses to spawn more than 2 under it. Two forks
  # still exercise the parallel path and the error-propagation contract.
  t45_ncores <- 2L
  set.seed(451); t45_p1 <- t45_boot(parallel = TRUE, ncores = t45_ncores)
  set.seed(451); t45_p2 <- t45_boot(parallel = TRUE, ncores = 1L)
  set.seed(453); t45_p3 <- t45_boot(parallel = TRUE, ncores = t45_ncores)
  set.seed(451); t45_boot(parallel = TRUE, ncores = t45_ncores)
  t45_state_parallel <- .Random.seed
  t45_err <- tryCatch({
    t45_boot(parallel = TRUE, ncores = t45_ncores, fun = function(b) stop("t45 boom"))
    "no error"
  }, error = function(e) conditionMessage(e))
  # THE gap J assertion: same seed, same answer, whatever parallel/ncores say.
  check("T45 parallel and serial runs are bit-identical from the same seed",
        identical(t45_p1, t45_serial) && identical(t45_p2, t45_serial) &&
          !identical(t45_p1, t45_p3),
        sprintf("parallel==serial %s; ncores-invariant %s; seed still matters %s",
                identical(t45_p1, t45_serial), identical(t45_p2, t45_serial),
                !identical(t45_p1, t45_p3)))
  check("T45 both paths leave the RNG in the same state",
        identical(t45_state_serial, t45_state_parallel) &&
          identical(RNGkind(), t45_kind_before))
  check("T45 parallel bootstrap: right shape, errors propagate",
        length(t45_p1) == 24L && all(is.finite(unlist(t45_p1))) &&
          identical(attr(t45_p1, "retries"), 0L) &&
          identical(t45_err, "t45 boom"),
        sprintf("error %s", t45_err))
}
