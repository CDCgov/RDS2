# Recruitment-tree helpers and structural validation.
#
# All iterative rather than recursive. RDS computes wave and seed id by
# per-node parent-chasing with sapply + match (RDS/R/rds.data.frame-utils.R:62,
# :99), which is O(n * depth) with an R-level recursion per node and can hit
# the expression-nesting limit on long chains. A single match() vector iterated
# to a fixpoint is both faster and unbounded in depth.

# Parent row index for each subject; NA marks a seed. The one primitive the
# rest of this file is built on.
.parent_index <- function(id, recruiter_id) {
  match(as.character(recruiter_id), as.character(id))
}

#' Structural checks on a recruitment tree
#'
#' Every failure here is a hard error, not a warning. Each one silently
#' corrupts an estimate rather than announcing itself: a duplicate id makes
#' `match()` bind recruits to the wrong parent, a missing id makes
#' `recruiter_id %in% id` false so the subject is silently reclassified as a
#' seed, and self-recruitment creates a zero-length cycle.
#'
#' @param id,recruiter_id Subject and recruiter identifiers.
#' @param data Optional data frame the variables are resolved against.
#' @return Invisibly `TRUE`; called for its errors.
#' @examples
#' data(rdsmadrona)
#' rds_validate_tree(id, recruiter_id, data = rdsmadrona)
#' @export
rds_validate_tree <- function(id, recruiter_id, data = NULL) {
  .e <- parent.frame()
  id <- .getvar(substitute(id), data, .e, "id")
  recruiter_id <- .getvar(substitute(recruiter_id), data, .e, "recruiter_id")
  .validate_tree(id, recruiter_id)
}

.validate_tree <- function(id, recruiter_id) {
  if (length(id) != length(recruiter_id)) {
    stop(sprintf("id and recruiter_id have different lengths (%d vs %d)",
                 length(id), length(recruiter_id)), call. = FALSE)
  }
  if (!length(id)) stop("no subjects", call. = FALSE)
  ids <- as.character(id)
  rids <- as.character(recruiter_id)

  bad <- which(is.na(ids))
  if (length(bad)) {
    stop(sprintf("id is missing for %d subject(s) (row%s %s). Subject ids must be present: a missing id cannot be matched by anyone's recruiter_id, so that subject's recruits would be silently treated as seeds.",
                 length(bad), if (length(bad) > 1) "s" else "",
                 .row_list(bad)), call. = FALSE)
  }
  dup <- which(duplicated(ids))
  if (length(dup)) {
    stop(sprintf("id is not unique: %d duplicate(s), first at row%s %s (id %s). Recruits are matched to recruiters by id, so a duplicate silently binds them to whichever copy comes first.",
                 length(dup), if (length(dup) > 1) "s" else "", .row_list(dup),
                 paste(unique(ids[dup])[seq_len(min(3, length(unique(ids[dup]))))],
                       collapse = ", ")), call. = FALSE)
  }
  # An NA recruiter is the quietest corruption in the whole package: `NA %in%
  # ids` is FALSE, so the subject is silently reclassified as a SEED and its
  # recruitment edge vanishes from the transition table without a word.
  bad_rid <- which(is.na(rids))
  if (length(bad_rid)) {
    stop(sprintf("recruiter_id is missing for %d subject(s) (row%s %s). This is not treated as a seed: a seed is a subject whose recruiter_id names nobody in the sample, which is a statement about the data, whereas a missing recruiter_id is an absence of information. Give seeds an explicit sentinel value (any value not appearing in `id`, e.g. \"seed\").",
                 length(bad_rid), if (length(bad_rid) > 1) "s" else "",
                 .row_list(bad_rid)), call. = FALSE)
  }
  self <- which(!is.na(rids) & rids == ids)
  if (length(self)) {
    stop(sprintf("%d subject(s) recruited themselves (row%s %s). This is a cycle in the recruitment tree.",
                 length(self), if (length(self) > 1) "s" else "",
                 .row_list(self)), call. = FALSE)
  }
  is_seed <- !(rids %in% ids)
  if (all(is_seed)) {
    stop("every subject is a seed: no recruitments, so there is nothing to estimate.",
         call. = FALSE)
  }
  if (!any(is_seed)) {
    stop("no seeds: every recruiter_id matches a subject in the sample, which cannot happen in a real recruitment tree (it implies a cycle).",
         call. = FALSE)
  }
  invisible(TRUE)
}

.row_list <- function(i, n = 5) {
  s <- paste(utils::head(i, n), collapse = ", ")
  if (length(i) > n) paste0(s, ", ...") else s
}

#' Recruitment wave
#'
#' Wave 0 for seeds, recruiter's wave plus one otherwise.
#'
#' @inheritParams rds_validate_tree
#' @return Integer vector of wave numbers.
#' @examples
#' data(rdsmadrona)
#' table(rds_wave(id, recruiter_id, data = rdsmadrona))
#' @export
rds_wave <- function(id, recruiter_id, data = NULL) {
  .e <- parent.frame()
  id <- .getvar(substitute(id), data, .e, "id")
  recruiter_id <- .getvar(substitute(recruiter_id), data, .e, "recruiter_id")
  .tree_wave(id, recruiter_id)
}

.tree_wave <- function(id, recruiter_id) {
  parent <- .parent_index(id, recruiter_id)
  wave <- rep(NA_integer_, length(id))
  wave[is.na(parent)] <- 0L
  repeat {
    todo <- which(is.na(wave))
    if (!length(todo)) break
    w <- wave[parent[todo]]
    ok <- !is.na(w)
    if (!any(ok)) {
      stop(sprintf("cycle in the recruitment tree involving %d subject(s); no wave can be assigned",
                   length(todo)), call. = FALSE)
    }
    wave[todo[ok]] <- w[ok] + 1L
  }
  wave
}

#' Number of recruits per subject
#'
#' @inheritParams rds_validate_tree
#' @return Integer vector.
#' @examples
#' data(rdsmadrona)
#' table(rds_n_recruits(id, recruiter_id, data = rdsmadrona))
#' @export
rds_n_recruits <- function(id, recruiter_id, data = NULL) {
  .e <- parent.frame()
  id <- .getvar(substitute(id), data, .e, "id")
  recruiter_id <- .getvar(substitute(recruiter_id), data, .e, "recruiter_id")
  .tree_n_recruits(id, recruiter_id)
}

# tabulate over the parent index -- O(n), replacing RDS's O(n^2)
# sapply(which(...)) at rds.data.frame-utils.R:141.
.tree_n_recruits <- function(id, recruiter_id) {
  tabulate(.parent_index(id, recruiter_id), nbins = length(id))
}

#' Seed heading each subject's chain
#'
#' @inheritParams rds_validate_tree
#' @return Character vector of seed ids.
#' @examples
#' data(rdsmadrona)
#' length(unique(rds_seed_id(id, recruiter_id, data = rdsmadrona)))
#' @export
rds_seed_id <- function(id, recruiter_id, data = NULL) {
  .e <- parent.frame()
  id <- .getvar(substitute(id), data, .e, "id")
  recruiter_id <- .getvar(substitute(recruiter_id), data, .e, "recruiter_id")
  .tree_seed_id(id, recruiter_id)
}

.tree_seed_id <- function(id, recruiter_id) {
  ids <- as.character(id)
  parent <- .parent_index(id, recruiter_id)
  root <- seq_along(ids)
  repeat {
    up <- parent[root]
    if (all(is.na(up))) break
    root[!is.na(up)] <- up[!is.na(up)]
  }
  ids[root]
}

#' Floor degrees at their observed recruitment-tree degree
#'
#' A subject's reported network size cannot be smaller than the number of
#' network members actually observed: everyone they recruited, plus their own
#' recruiter if they are not a seed. This returns the degree vector with that
#' floor applied.
#'
#' @param degree Reported network size.
#' @inheritParams rds_validate_tree
#' @return Numeric vector of conditioned degrees, with attribute `n_raised`
#'   giving how many were increased.
#' @details
#' Deliberately a separate function that the user calls explicitly, rather
#' than something folded into imputation. RDS applies this floor inside
#' `impute.degree()` (`RDS/R/impute-degree.R:39-40`), where it silently edits
#' *observed* data as a side effect of filling in missing data. Keeping it
#' separate means the change is visible and countable.
#' @examples
#' data(rdsmadrona)
#' d <- condition_degree(degree, id, recruiter_id, data = rdsmadrona)
#' attr(d, "n_raised")
#' @export
condition_degree <- function(degree, id, recruiter_id, data = NULL) {
  .e <- parent.frame()
  degree <- .getvar(substitute(degree), data, .e, "degree")
  id <- .getvar(substitute(id), data, .e, "id")
  recruiter_id <- .getvar(substitute(recruiter_id), data, .e, "recruiter_id")
  .validate_tree(id, recruiter_id)
  floor_deg <- .tree_n_recruits(id, recruiter_id) +
    as.integer(!is.na(.parent_index(id, recruiter_id)))
  out <- pmax(degree, floor_deg)
  attr(out, "n_raised") <- sum(!is.na(degree) & degree < floor_deg)
  out
}
