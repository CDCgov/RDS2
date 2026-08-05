# The `seed_design` convenience form: declare how the seeds were drawn and
# have their design weights generated, instead of building the vector by
# hand. SEED_CONDITIONING_PLAN2.md section 11.
#
# WHY THIS GENERATES WEIGHTS RATHER THAN MODELLING pi_T DIRECTLY. Seed
# weights feed TWO consumers: the inclusion channel pi_T (via a Hajek
# ratio), and the (S1) seed likelihood augmentation, where the per-group
# weighted seed tally enters reversible_theta_seeded() as pseudo-counts.
# The second genuinely needs numbers, not a probability model. Producing a
# real seed_weights vector also means `seed_parametric <-
# !is.null(seed_weights)` in hcg-replicates.R fires as it always has, so
# the bootstrap redraws the seeds and the generator layer is untouched.

# THE DECLARATION SPACE (author's ruling, 2026-08-05; LB_MIGRATION_PLAN.md
# section 2 and decision 2):
#
#   "convenience"  DEFAULT. The seeds are a convenience sample: no design,
#                  no weights, and the bootstrap injects the entry variance
#                  by resampling the observed seed tuples with replacement.
#   "fixed"        DEPRECATED, RETAINED. Strictly seed-conditional: the
#                  bootstrap leaves the seed rows alone.
#   "srs" / "ppd"  A declared probability design; weights are generated and
#                  the bootstrap redraws the seeds parametrically.
#
# Estimation is IDENTICAL under "convenience" and "fixed" -- neither
# generates weights, so neither touches the inclusion channel or the (S1)
# likelihood augmentation. The two differ only in what the bootstraps do,
# which is why the level has to be carried on the fit
# (`seed_design_declared`) rather than inferred from the weights.
#
# "fixed" IS SCAFFOLDING WITH AN EXPIRY. It is retained only so the existing
# battery and panel numbers stay reproducible through the package during the
# LB migration; the reasoning for its removal stands (if conditioning is
# worse, no one should use it). EXPIRY: remove once the LBB panel and the
# seed battery have been re-run and re-pinned under "convenience". A gate,
# not a date. After removal, seed-conditional inference stays reachable by
# driving hcg_replicates/lb_replicates directly and leaving the seed rows
# untouched.
#
# FALSE FRIEND: sample_rds() -- the SIMULATOR -- has its own `seed_design`
# argument where "fixed" means "place these explicit seed ids". That
# parameter is unrelated to this inferential declaration and is untouched,
# both now and at removal.

# Validate the declaration against the weights, and catch the combinations
# that assert two contradictory things.
#
# The default in every caller's signature is
#   seed_design = if (is.null(seed_weights)) "convenience" else "srs"
# which makes every case decidable from the VALUES alone, with no missing()
# gymnastics: with weights present the default would have produced "srs",
# so seeing "convenience"/"fixed" means the caller typed it.
.check_seed_design <- function(seed_design, seed_weights) {
  # NULL means "not specified" and resolves by the same rule the signature
  # defaults state. Handled HERE as well as in the signatures because an
  # internal caller that forwards `seed_design = NULL` bypasses the default
  # entirely -- and match.arg(NULL, choices) silently returns choices[1],
  # which would then collide with any supplied weights. That is exactly how
  # rds_weights.default broke on first run. The two statements of the rule
  # must agree; change both together.
  if (is.null(seed_design)) {
    return(if (is.null(seed_weights)) "convenience" else "srs")
  }
  seed_design <- match.arg(seed_design,
                           c("convenience", "fixed", "srs", "ppd"))
  if (seed_design %in% c("convenience", "fixed") && !is.null(seed_weights)) {
    stop("seed_design = \"", seed_design, "\" and seed_weights contradict ",
         "each other: \"", seed_design, "\" says the seeds are not a ",
         "probability sample with known inclusion probabilities, while ",
         "seed_weights says they are. Drop one -- supply seed_weights alone ",
         "(the design is then assumed \"srs\" unless you say otherwise), or ",
         "seed_design = \"", seed_design, "\" alone.",
         call. = FALSE)
  }
  seed_design
}

# Does this declaration generate seed weights? "convenience" and "fixed" do
# not; "srs" and "ppd" do. One statement of the rule, so the weight-side and
# the bootstrap-side cannot drift apart.
.seed_design_is_weighted <- function(seed_design) {
  !is.null(seed_design) && seed_design %in% c("srs", "ppd")
}

# Generate seed weights from a declared design, or pass supplied ones
# through untouched. Returns a full-length vector, NA off the seeds --
# the same shape a user supplies -- so the result goes through
# normalize_seed_weights() exactly as supplied weights do. Called just
# BEFORE that function, never inside it: validation must not be bypassed
# for generated weights.
#
# THE KISH RESCALE IS MANDATORY, not cosmetic. normalize_seed_weights()
# only rescales when sum(w) <= 1 or sum(w) > n_seeds. Raw 1/d lands inside
# that accepted band for ordinary degrees -- measured on rdsmadrona's 10
# seeds, sum(1/d) = 1.422 against Kish n_eff = 8.659 -- so it would pass
# through unscaled and the seeds would contribute 1.42 pseudo-observations
# to the transition likelihood instead of 8.66. Which branch fires also
# depends on the degree SCALE (degrees near 100 give sum ~ 0.1 and DO get
# rescaled, with a warning; degrees near 7 do not), so leaving it to that
# function makes behaviour depend on an incidental property of the data.
# Rescaling here lands sum(w) on n_eff, which lies in [1, n_seeds] by
# construction, so neither corrective branch can fire.
#
# The scale is inert for the WEIGHTING channel -- seeds enter the inclusion
# side as the Hajek ratio sum(w)/w, invariant under w -> c*w -- and
# load-bearing only for the likelihood tally. Do not "simplify" it away.
.seed_weights_from_design <- function(seed_weights, degree, is_seed,
                                      seed_design, population_size = NULL) {
  if (!is.null(seed_weights)) return(seed_weights)
  if (!.seed_design_is_weighted(seed_design)) return(NULL)

  d <- as.numeric(degree[is_seed])
  m <- length(d)
  if (m == 0L) {
    stop("seed_design = \"", seed_design, "\" declares how the seeds were ",
         "drawn, but no seeds were found (a seed is a subject whose ",
         "recruiter is not itself in the sample).", call. = FALSE)
  }

  w <- if (identical(seed_design, "srs")) {
    # Equal probability: every seed carries the same weight. This is the
    # equal-degree case of the "ppd" branch, not a separate rule -- the
    # rescale below is the identity on constant weights.
    rep(1, m)
  } else {
    # "ppd". 1/degree is the FIRST-ORDER weight, exact only as the seed
    # draw fails to deplete the frame. Above a 1% seed fraction of the
    # population, and only when N is known, use the exact successive
    # sampling inclusion instead -- fitted on the SEED DEGREES ALONE, so it
    # never touches the estimator's own solve and seed_weights stays data
    # rather than becoming a fitted quantity. The bootstrap depends on
    # that: both redraw schemes treat a seed's weight as data attached to
    # a unit -- frozen at the slot under "srs", riding with the resampled
    # tuple under "tilted" (hcg-replicates.R) -- never re-derived from a
    # replicate's fit.
    #
    # THE 1% BOUNDARY IS A REAL DISCONTINUITY, measured 2026-08-03 rather
    # than assumed. Comparing the two rules on identical seeds, both Kish
    # scaled, the weights differ by:
    #
    #   seed fraction   0.001    0.005    0.010    0.05     0.10
    #   light degrees   0.05%    0.23%    0.46%    2.3%     4.8%
    #   heavy tail      0.36%    1.79%    3.61%   19.3%    41.9%
    #
    # so a sample at 0.0099 and one at 0.0101 get answers up to 3.6% apart
    # on heavy tails. The threshold is the author's ruling (2026-08-03),
    # taken with that number in hand. For the record, the alternative
    # considered was to use successive sampling whenever N is known: it is
    # continuous, converges in 9-11 iterations and under 2 ms even at 5
    # seeds, and recovers 1/d as its own limit (deviation 0.00004 at a
    # 0.01% seed fraction). Revisit here if the discontinuity ever shows up
    # in a study.
    use_ss <- !is.null(population_size) &&
      is.finite(population_size) && m / population_size > 0.01
    if (use_ss) {
      ss_fixed_point(d, population_size = population_size)$weights
    } else {
      1 / d
    }
  }
  if (!all(is.finite(w)) || any(w <= 0)) {
    stop("generated seed weights are not positive and finite; this is a bug",
         call. = FALSE)
  }
  w <- w * sum(w) / sum(w^2)          # Kish: sum(w) becomes n_eff

  out <- rep(NA_real_, length(degree))
  out[is_seed] <- w
  out
}
