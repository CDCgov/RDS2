# The unified seed channel: one place that decides what a replicate does with
# the seed rows, consumed by BOTH generators (hcg_replicates and, from Stage 2,
# lb_replicates). LB_MIGRATION_PLAN.md section 2.
#
# FOUR DECLARATIONS, THREE TRANSFORMATIONS:
#
#   declaration      seed_weights   what a replicate does with the seed rows
#   ---------------  -------------  ------------------------------------------
#   "convenience"    absent         k-of-k WR resample of the observed
#                                   (group, degree) tuples -- uniform
#   "fixed"          absent         nothing; the observed seed rows stand
#   "srs" / "ppd"    generated      the parametric redraw, whose sub-choice
#                                   is `seed_redraw` ("tilted" or "srs")
#
# "convenience" is deliberately the untilted, unweighted sibling of "tilted":
# the SAME with-replacement resample of the SAME observed tuples, differing
# only in that the tilt's calibrating probabilities and the weights that ride
# with each tuple are absent because there is no declared design to calibrate
# to. Keeping them one code path is the point -- the seed tests exercise every
# arm through this function.
#
# WHY THE RESAMPLE IS AT THE SLOT LEVEL AND NOT ON THE DATA FRAME
# (author's ruling, 2026-08-05). The research implementation
# (studies/empirical_calibration/R/arma_boot_s.R:251-255) resampled the fit's
# data frame before handing it to the engine. That has two consequences that
# are artifacts rather than design:
#   1. hcg-replicates.R builds the population degree tables from the handed-in
#      frame, so resampling seed rows there re-estimates the POPULATION every
#      replicate. The population is fixed at the fit; redrawing which seeds
#      entered should not move it.
#   2. that code resampled (outcome, degree) while passing `weights`
#      unpermuted, pairing person i's weight with person j's degree.
# Doing it at the slot level avoids both. The cost is that R-LB1 cannot be
# bit-exact against the research code; that divergence is this comment.

# WHAT "fixed" DOES AND DOES NOT FIX -- pre-existing behaviour, recorded here
# because the contrast with "convenience" is easy to misread. The engine's
# long-standing seed model keeps each seed's observed GROUP and redraws its
# DEGREE size-biased from that group's observed degree pool. So the
# conditional mode conditions on the seed groups, not on the seed degrees, and
# "fixed" is not an identity on the seed rows. hcg_replicates reaches that
# behaviour through its own branch rather than through this file's "fixed"
# arm; the arm here is the identity used by callers that hand the channel
# their own slots (lb_replicates, and the unit tests).
#
# "convenience" therefore changes TWO things at once relative to "fixed": the
# seed groups start moving, and the seed degree stops being a fresh
# size-biased population draw and becomes the degree of whichever observed
# seed was resampled. That is what canonical doc B2.1 specifies -- the tuple
# is resampled jointly -- and it is the honest empirical distribution of the
# seeds that actually entered, rather than a population draw conditioned on a
# group label.
#
# KNOWN DEFECT IN "fixed", DELIBERATELY NOT FIXED (author's ruling,
# 2026-08-05). Conditioning on a seed's group but redrawing its degree is
# half a conditioning: a seed is a person, and conditioning on the person
# means conditioning on the (group, degree) pair. "fixed" should hold the
# degree and does not.
#
# It is left alone because "fixed" is scheduled for removal (see the expiry
# in .seed_scheme's declaration table and LB_MIGRATION_PLAN.md section 2),
# and until then legacy behaviour is what keeps the old battery numbers
# reproducible -- which is the entire reason the level was retained.
#
# Measured 2026-08-05 so the decision is on the record rather than assumed:
# holding the degrees instead moves SEs by a median ratio of 1.0033 over 18
# group-cells (heavy-tailed NegBin degrees, seeds 8/20/45, B = 250), range
# [0.915, 1.159] against an MC band of +/- 6.3% on a single ratio. There is
# no detectable systematic effect -- so this defect is a coherence problem,
# not an accuracy one, and removing the level resolves it either way.
#
# NOTE FOR WHOEVER REMOVES IT: the seed degree draw lives in BOTH engines --
# the R path in hcg_replicates' non-redraw branch, and the compiled path,
# which ignores seed_fixed_degree when the scheme is "fixed" and draws from
# the pool itself. A one-sided change would silently make engine = "r" and
# engine = "cpp" disagree.

# Resolve a declaration to the scheme a replicate actually runs.
#
# THE HAND-BUILT-FIT RULE. `hcg_replicates` accepts fit-shaped lists from
# anywhere -- it is the documented escape hatch, lb_replicates uses it
# internally, and the RDS-compatibility contract is built on it. Such a fit
# carries no `seed_design_declared`. An absent declaration therefore means
# "fixed": seed rows untouched, no RNG consumed, behaviour byte-identical to
# every release before the convenience channel existed.
#
# THIS DEFAULT IS LOAD-BEARING, NOT DEFENSIVE. Defaulting an absent
# declaration to "convenience" would silently start resampling seeds for every
# existing hand-built caller -- breaking the RDS::HCG.bootstrap bit-identity
# contract, and making lb_replicates resample twice (once when it builds the
# coloured fit, once inside the engine). That is the AI_LESSONS section 1
# shape exactly: a default that changes an estimator's behaviour for callers
# who never asked. Tests assert it as a precondition rather than trusting it.
.seed_scheme <- function(seed_design_declared, seed_parametric, seed_redraw) {
  if (seed_parametric) {
    # A declared probability design: the parametric redraw, whose sub-choice
    # has already been resolved (including any tilt-infeasible fallback).
    return(seed_redraw)
  }
  if (is.null(seed_design_declared)) return("fixed")
  switch(seed_design_declared,
         convenience = "convenience",
         fixed       = "fixed",
         # "srs"/"ppd" without weights cannot happen: .check_seed_design
         # generates weights for them, so seed_parametric would be TRUE.
         stop("unhandled seed_design declaration: ",
              seed_design_declared, call. = FALSE))
}

# Build the per-replicate seed-slot draw for a scheme. Returns a function of
# no arguments yielding list(group, degree, w), where `w` is NULL for the
# unweighted schemes (the caller then omits the seed_weights column).
#
# The switch has an explicit stop() default: an unmatched name must error, not
# return NULL and be silently treated as "no seeds drawn" (AI_LESSONS
# section 1, the pps -> ppd rename incident).
.seed_channel <- function(scheme,
                          seed_slot_group, seed_slot_degree,
                          seed_slot_w = NULL, p_tilt = NULL,
                          n_groups = NULL, y_hat = NULL,
                          degree_tables = NULL, observed_pool = NULL) {
  n_slots <- length(seed_slot_group)

  switch(scheme,

    # No redraw. Consumes NO RNG, which is what preserves every bit-identity
    # contract that predates the channel.
    fixed = function() {
      list(group = seed_slot_group, degree = seed_slot_degree, w = NULL)
    },

    # k-of-k with replacement over the observed tuples, uniform. The tuple
    # rides intact, so a seed's degree stays attached to its group -- which
    # also guarantees the drawn (group, degree) pair is present in that
    # group's degree table, so the depletion bookkeeping downstream never
    # silently misses.
    convenience = function() {
      idx <- sample.int(n_slots, n_slots, replace = TRUE)
      list(group = seed_slot_group[idx], degree = seed_slot_degree[idx],
           w = NULL)
    },

    # The same resample under the calibrating tilt, with each tuple's design
    # weight riding along (SEED_BOOTSTRAP.md).
    tilted = function() {
      idx <- sample.int(n_slots, n_slots, replace = TRUE, prob = p_tilt)
      list(group = seed_slot_group[idx], degree = seed_slot_degree[idx],
           w = seed_slot_w[idx])
    },

    # The parametric redraw: groups iid from y_hat, degree a PERSON draw from
    # the drawn group's fitted population table, weights frozen at the slots.
    srs = function() {
      drawn_group <- sample.int(n_groups, n_slots, replace = TRUE,
                                prob = y_hat)
      drawn_degree <- vapply(drawn_group, function(g) {
        counts <- degree_tables[[g]]$count
        if (any(counts > 0)) {
          degree_tables[[g]]$value[sample.int(length(counts), 1,
                                              prob = counts)]
        } else {
          pool <- observed_pool[[g]]
          pool[sample.int(length(pool), 1, prob = pool)]
        }
      }, numeric(1))
      list(group = drawn_group, degree = drawn_degree, w = seed_slot_w)
    },

    stop("unhandled seed channel scheme: ", scheme, call. = FALSE)
  )
}
