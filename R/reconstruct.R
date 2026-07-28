# Reconstructing original outcome values in bootstrap replicates.
#
# The estimators fit on a RECODED outcome: quantile bins for a continuous
# variable, a pooled bucket for rare groups. So a replicate drawn from the
# fitted model carries bin labels or bucket labels, not the values the user
# asked about -- and without this step a bootstrap can only support statistics
# of `degree`, not of the outcome.
#
# The fix is one mechanism for both cases, which is only obvious once pooling
# exists: build a map from (fitted group, degree) to the multiset of ORIGINAL
# values observed in that cell, and have each replicate unit draw one
# uniformly. For a continuous outcome that draws a raw value; for a pooled
# group it draws an original group label. Same operation, different payload.
#
# Three properties this is built to have:
#
#   * Condition on DEGREE as well as group. Any association between the
#     outcome and degree is precisely what RDS weighting exists to correct
#     for; drawing from the group alone would break it and pull the replicate
#     distribution toward independence.
#   * Draw UNIFORMLY within the cell rather than using a representative value
#     (a bin midpoint, say). The uniform draw preserves the within-cell
#     empirical distribution INCLUDING its variance; a midpoint would zero
#     that variance out and understate Var(Y).
#   * Fall back to the GROUP-MARGINAL pool when a (group, degree) cell was
#     never observed, and count how often that happens. RDS yields NA there
#     (gile-bootstrap.R:625-627), which silently drops replicate units. A high
#     fallback rate means the bins or groups are too fine for the observed
#     degree support, which is otherwise invisible.

# Flatten the observed data into offset/count tables so a whole replicate can
# be reconstructed with vectorised arithmetic rather than a per-row lookup.
.recon_table <- function(group, degree, original) {
  key <- paste0(as.character(group), "\r", degree)
  o <- order(key)
  ks <- key[o]
  starts <- which(!duplicated(ks))
  gkey <- as.character(group)
  go <- order(gkey)
  gs <- gkey[go]
  gstarts <- which(!duplicated(gs))
  list(
    keys    = ks[starts],
    offset  = starts,
    count   = diff(c(starts, length(ks) + 1L)),
    values  = original[o],
    gkeys   = gs[gstarts],
    goffset = gstarts,
    gcount  = diff(c(gstarts, length(gs) + 1L)),
    gvalues = original[go]
  )
}

.recon_draw <- function(group, degree, tab) {
  key <- paste0(as.character(group), "\r", degree)
  out <- tab$values[rep(NA_integer_, length(key))]   # right type, all NA
  i <- match(key, tab$keys)
  hit <- !is.na(i)
  if (any(hit)) {
    ii <- i[hit]
    out[hit] <- tab$values[tab$offset[ii] +
                             floor(stats::runif(length(ii)) * tab$count[ii])]
  }
  miss <- which(!hit)
  n_fallback <- length(miss)
  if (n_fallback) {
    gi <- match(as.character(group)[miss], tab$gkeys)
    ok <- !is.na(gi)
    if (any(ok)) {
      gg <- gi[ok]
      out[miss[ok]] <- tab$gvalues[tab$goffset[gg] +
                                     floor(stats::runif(length(gg)) * tab$gcount[gg])]
    }
  }
  list(value = out, n_fallback = n_fallback)
}
