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
#' @param time Optional recruitment time: numeric, `Date`, or `POSIXct`.
#'   Resolved from a `time` column of `data` when not supplied. Given one,
#'   this also checks that no subject was interviewed before the recruiter
#'   who enrolled them.
#' @param data Optional data frame the variables are resolved against.
#' @return Invisibly `TRUE`; called for its errors.
#' @details
#' The time check is separate from the structural ones because a recruitment
#' time that runs backwards down a chain does not corrupt the tree, it
#' contradicts it. [rds_estimate()] moves such a subject forward to their
#' recruiter's time so the sequence it reads is well defined, which changes the
#' answer quietly; checking here is how you see it first.
#' @examples
#' data(rdsmadrona)
#' rds_validate_tree(id, recruiter_id, data = rdsmadrona)
#'
#' # With a time, the ordering is checked against the tree as well.
#' data(rdscascade1000)
#' rds_validate_tree(id, recruiter_id, time, data = rdscascade1000)
#' @export
rds_validate_tree <- function(id, recruiter_id, time, data = NULL) {
  .m <- c(time = missing(time))
  id <- .getvar(enquo(id), data, "id")
  recruiter_id <- .getvar(enquo(recruiter_id), data, "recruiter_id")
  tm <- .optvar(if (.m[["time"]]) NULL else enquo(time), data, "time",
                supplied = !.m[["time"]])
  .validate_tree(id, recruiter_id, tm)
}

.validate_tree <- function(id, recruiter_id, time = NULL) {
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
  if (!is.null(time)) .validate_time(ids, rids, time)
  invisible(TRUE)
}

# Recruitment time must be a type whose sort order is temporal. A character
# time sorts lexicographically -- "10" before "2" -- which silently reorders
# the sample, and a factor sorts by level codes; both are rejected rather
# than coerced, because whether "3/4/2021" is March or April is not this
# package's guess to make.
.check_time_class <- function(time, arg = "time") {
  if (is.null(time)) return(invisible(NULL))
  if (is.numeric(time) || inherits(time, c("Date", "POSIXt", "difftime"))) {
    return(invisible(time))
  }
  stop(sprintf(
    "`%s` is %s; it must be numeric or a date/time (Date, POSIXct, difftime). Character times sort lexicographically (\"10\" before \"2\") and factors sort by level code, either of which silently reorders the sample. Convert it yourself -- as.numeric(), as.Date(), or as.POSIXct() with the right format.",
    arg, class(time)[1]), call. = FALSE)
}

# Recruitment time must not run backwards down a chain. Missing times are not
# an error here -- they are imputed from the tree, with a warning, when an
# estimator needs them.
.validate_time <- function(ids, rids, time) {
  .check_time_class(time)
  if (length(time) != length(ids)) {
    stop(sprintf("time has %d element(s) but id has %d", length(time),
                 length(ids)), call. = FALSE)
  }
  parent <- match(rids, ids)
  t <- as.numeric(time)
  bad <- which(!is.na(parent) & !is.na(t) & !is.na(t[parent]) & t < t[parent])
  if (length(bad)) {
    stop(sprintf("%d subject(s) were interviewed before the recruiter who enrolled them (row%s %s). Recruitment time cannot run backwards down a chain. Check how the dates were parsed, or set the affected times to NA so they are imputed from the tree instead.",
                 length(bad), if (length(bad) > 1) "s" else "",
                 .row_list(bad)), call. = FALSE)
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
  id <- .getvar(enquo(id), data, "id")
  recruiter_id <- .getvar(enquo(recruiter_id), data, "recruiter_id")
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
  id <- .getvar(enquo(id), data, "id")
  recruiter_id <- .getvar(enquo(recruiter_id), data, "recruiter_id")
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
  id <- .getvar(enquo(id), data, "id")
  recruiter_id <- .getvar(enquo(recruiter_id), data, "recruiter_id")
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

#' Fill and repair recruitment times from the tree
#'
#' Returns a recruitment time with every missing value filled from the
#' recruitment tree, and with any subject recorded as interviewed before their
#' recruiter moved forward to the recruiter's time.
#'
#' @param time Recruitment time.
#' @inheritParams rds_validate_tree
#' @return Numeric vector of repaired times, with attributes `n_imputed` and
#'   `n_repaired` giving how many values were filled and how many were moved
#'   forward.
#' @details
#' Missing values are filled in three passes: a subject with a recruiter whose
#' time is known takes that time; a subject who recruited others takes the
#' earliest of their recruits' times; anyone still missing takes the median of
#' the observed times. The repair pass then walks the tree from the seeds down
#' and raises each subject to their recruiter's time where it is earlier.
#'
#' [rds_estimate()] does exactly this internally when it needs an order, and
#' warns when it moves anyone. Call this yourself when you would rather see the
#' result, compare it against the original and decide before estimating.
#' Use [rds_validate_tree()] with a `time` to find out whether anything needs
#' repairing at all.
#' @seealso [condition_degree()], the same idea for network size.
#' @examples
#' data(rdscascade1000)
#' d <- rdscascade1000
#' # Record one subject as interviewed before their recruiter.
#' child <- which(d$recruiter_id != "seed")[1]
#' d$time[child] <- d$time[match(d$recruiter_id[child], d$id)] - 100
#'
#' tm <- repair_time(time, id, recruiter_id, data = d)
#' attr(tm, "n_repaired")
#' attr(tm, "n_imputed")
#' @export
repair_time <- function(time, id, recruiter_id, data = NULL) {
  time <- .getvar(enquo(time), data, "time")
  id <- .getvar(enquo(id), data, "id")
  recruiter_id <- .getvar(enquo(recruiter_id), data, "recruiter_id")
  .check_time_class(time)
  .validate_tree(id, recruiter_id)
  if (length(time) != length(id)) {
    stop(sprintf("time has %d element(s) but id has %d", length(time),
                 length(id)), call. = FALSE)
  }
  n_imputed <- sum(is.na(time))
  # The counts come back as attributes, so the warnings .impute_time() raises
  # for a caller who did not ask would only repeat what is already returned.
  out <- suppressWarnings(
    .impute_time(time, id, recruiter_id, .tree_wave(id, recruiter_id)))
  attr(out, "n_imputed") <- n_imputed
  attr(out, "n_repaired") <- sum(out != time & !is.na(time))
  out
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
#' This edits *observed* data, so it is a separate step you call rather than
#' part of imputation: apply it when you know the degree question did not count
#' recruiters. The `n_raised` attribute counts how many degrees moved, so the
#' change is visible.
#' @examples
#' data(rdsmadrona)
#' d <- condition_degree(degree, id, recruiter_id, data = rdsmadrona)
#' attr(d, "n_raised")
#' @export
condition_degree <- function(degree, id, recruiter_id, data = NULL) {
  degree <- .getvar(enquo(degree), data, "degree")
  id <- .getvar(enquo(id), data, "id")
  recruiter_id <- .getvar(enquo(recruiter_id), data, "recruiter_id")
  .validate_tree(id, recruiter_id)
  floor_deg <- .tree_n_recruits(id, recruiter_id) +
    as.integer(!is.na(.parent_index(id, recruiter_id)))
  out <- pmax(degree, floor_deg)
  attr(out, "n_raised") <- sum(!is.na(degree) & degree < floor_deg)
  out
}
