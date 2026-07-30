# Recovering the recruitment tree from coupon records.
#
# Ported from RDS/R/rds.data.frame-utils.R:19-50. Two changes:
#
#   * VECTORISED. The original loops over rows, and inside each row does
#     `which(subject.coupon %in% coupons.given)` -- an O(n) scan per row, so
#     O(n^2) overall, on what is a single join. Stacking the coupon columns
#     into one long vector and calling match() once is O(n k) and, at the sizes
#     real studies reach, the difference between instant and noticeable.
#   * A COUPON HELD BY TWO SUBJECTS IS AN ERROR, not a silent overwrite. The
#     original assigns `recruiter.id[recruitees] <- subject.id[row]` in row
#     order, so when two respondents report giving out the same coupon number
#     the later row wins and nothing is said. That is a data-entry problem the
#     analyst needs to know about: it means the tree is wrong, not that a
#     tie-break is needed.

#' Recover recruiter ids from coupon records
#'
#' Studies usually record coupons rather than recruiters: each subject reports
#' the coupon they arrived with, and the coupon numbers they were given to
#' pass on. This turns that into the `recruiter_id` column the rest of the
#' package expects.
#'
#' @param subject_id Subject identifiers.
#' @param subject_coupon The coupon each subject arrived with. Subjects whose
#'   coupon matches nobody's issued coupon are seeds.
#' @param coupons The coupon numbers each subject was **given** to pass on:
#'   either a character vector of column names in `data`, or the columns
#'   themselves as `c(coupon1, coupon2, coupon3)`. Missing and blank entries
#'   are ignored, so unused coupons need no special coding.
#' @param data Optional data frame the variables are resolved against.
#' @param seed_id Value assigned to seeds. If it collides with a real subject
#'   id a numbered variant is used instead, so the result can always be told
#'   apart from a genuine recruiter.
#' @return Character vector of recruiter ids, with `seed_id` for seeds and
#'   attribute `n_seeds`.
#' @details
#' **A coupon issued by two different subjects is an error.** It means the
#' tree cannot be reconstructed unambiguously, and the message names the
#' offending coupons. RDS silently lets the later row win.
#'
#' Coupons that were issued but never redeemed are ignored -- that is the
#' normal case, not a problem.
#' @examples
#' # Three subjects; 1 recruits 2 and 3.
#' d <- data.frame(
#'   id = c("a", "b", "c"),
#'   own_coupon = c("", "c1", "c2"),
#'   coupon1 = c("c1", "c3", NA),
#'   coupon2 = c("c2", NA, NA),
#'   stringsAsFactors = FALSE
#' )
#' rid_from_coupons(id, own_coupon, c(coupon1, coupon2), data = d)
#'
#' # Column names as strings work too.
#' rid_from_coupons(id, own_coupon, c("coupon1", "coupon2"), data = d)
#' @export
rid_from_coupons <- function(subject_id, subject_coupon, coupons,
                             data = NULL, seed_id = "seed") {
  subject_id <- .getvar(enquo(subject_id), data, "id", "subject_id")
  subject_coupon <- .getvar(enquo(subject_coupon), data,
                            "subject_coupon")
  ids <- as.character(subject_id)
  n <- length(ids)
  coupon_cols <- .coupon_columns(enquo(coupons), data, n)
  if (anyNA(ids)) {
    stop(sprintf("subject_id is missing for %d subject(s); every subject needs an identifier.",
                 sum(is.na(ids))), call. = FALSE)
  }
  dup <- unique(ids[duplicated(ids)])
  if (length(dup)) {
    stop(sprintf("subject_id is not unique; duplicated: %s",
                 paste(utils::head(dup, 5), collapse = ", ")), call. = FALSE)
  }
  own <- .blank_to_na(subject_coupon)
  if (length(own) != n) {
    stop(sprintf("subject_coupon has %d entries but there are %d subjects",
                 length(own), n), call. = FALSE)
  }
  bad <- vapply(coupon_cols, length, integer(1)) != n
  if (any(bad)) {
    stop(sprintf("coupon column %d has %d entries but there are %d subjects",
                 which(bad)[1], length(coupon_cols[[which(bad)[1]]]), n),
         call. = FALSE)
  }

  # One long (coupon, issuer) table, then a single join. `issuer` repeats the
  # subject index once per coupon column.
  issued <- unlist(lapply(coupon_cols, .blank_to_na), use.names = FALSE)
  issuer <- rep(seq_len(n), times = length(coupon_cols))
  keep <- !is.na(issued)
  issued <- issued[keep]
  issuer <- issuer[keep]

  clash <- unique(issued[duplicated(issued)])
  if (length(clash)) {
    stop(sprintf("%d coupon number(s) were issued by more than one subject (%s). The recruitment tree cannot be reconstructed unambiguously; fix the coupon records first.",
                 length(clash), paste(utils::head(clash, 5), collapse = ", ")),
         call. = FALSE)
  }

  hit <- match(own, issued)
  recruiter <- rep(NA_character_, n)
  recruiter[!is.na(hit)] <- ids[issuer[hit[!is.na(hit)]]]

  self <- which(!is.na(recruiter) & recruiter == ids)
  if (length(self)) {
    stop(sprintf("%d subject(s) redeemed a coupon they issued themselves (row%s %s).",
                 length(self), if (length(self) > 1) "s" else "",
                 .row_list(self)), call. = FALSE)
  }

  # A seed sentinel that cannot be mistaken for a subject.
  seed_code <- as.character(seed_id)[1]
  i <- 0L
  while (seed_code %in% ids) {
    seed_code <- paste0(as.character(seed_id)[1], i)
    i <- i + 1L
  }
  recruiter[is.na(recruiter)] <- seed_code
  attr(recruiter, "n_seeds") <- sum(recruiter == seed_code)
  recruiter
}

# Resolve the `coupons` argument into a list of per-subject vectors, one per
# coupon column. Accepts a character vector of column names, a bare
# c(coupon1, coupon2, ...), a data frame or matrix, or a single column.
#
# This works from the EXPRESSION rather than the evaluated value, and has to.
# `c(coupon1, coupon2)` with bare column names cannot be evaluated in the
# caller's frame at all, so forcing the argument to inspect it would error
# before any of the branches below were reached. And evaluating it whole in
# `data` would succeed but concatenate the columns into one long vector,
# destroying exactly the structure this function exists to recover.
.coupon_columns <- function(quo, data, n = NULL) {
  # Re-splitting an already-captured expression, so the parts are rewrapped
  # with new_quosure() rather than enquo(): enquo() expanded any `!!` at the
  # call site, so what is left here is unquote-free by construction.
  sym <- rlang::quo_get_expr(quo)
  env <- rlang::quo_get_env(quo)
  part <- function(p) .mask_eval(rlang::new_quosure(p, env), data)
  if (is.call(sym) && identical(sym[[1]], as.name("c"))) {
    vals <- lapply(as.list(sym)[-1], part)
    # Every element a single string: this is c("coupon1", "coupon2") naming
    # columns, which is distinguishable from c(coupon1, coupon2) only here,
    # since both are calls to `c`. A study with one subject per coupon column
    # is not a study, so reading these as data is never the right guess.
    strings <- length(vals) > 0 &&
      all(vapply(vals, function(v) is.character(v) && length(v) == 1L,
                 logical(1)))
    if (strings) return(.coupon_by_name(unlist(vals), data))
    return(vals)
  }

  value <- .mask_eval(quo, data)
  if (is.matrix(value)) {
    return(lapply(seq_len(ncol(value)), function(j) value[, j]))
  }
  if (is.data.frame(value) || is.list(value)) return(as.list(value))
  # A character vector is either a column SPEC or one column of coupon values,
  # which are themselves character. Two things distinguish them: every entry
  # naming a column, and the LENGTH -- a spec has one entry per coupon column,
  # data has one per subject. Length matters because without it the same typo
  # is reported two different ways: `c("a", "b")` written inline reaches the
  # branch above and is told the columns do not exist, while the identical
  # vector passed in a variable lands here, fails the name test, and is
  # treated as a 2-row column of coupon numbers -- so the user gets a length
  # complaint about a mistake that was never about lengths.
  if (is.character(value) && !is.null(data) && length(value) &&
      (all(value %in% names(data)) ||
       (!is.null(n) && length(value) != n))) {
    return(.coupon_by_name(value, data))
  }
  list(value)
}

# Look up coupon columns by name, or say precisely which names were not found.
.coupon_by_name <- function(nms, data) {
  if (is.null(data)) {
    stop(sprintf("`coupons` names column(s) %s, but no `data` was given to look them up in.",
                 .backtick(nms)), call. = FALSE)
  }
  miss <- setdiff(nms, names(data))
  if (!length(miss)) return(lapply(nms, function(v) data[[v]]))
  have <- names(data)
  stop(sprintf("`coupons` names column(s) %s, which %s not in `data`. `data` has %s%s.",
               .backtick(miss), if (length(miss) > 1) "are" else "is",
               .backtick(utils::head(have, 12)),
               if (length(have) > 12) ", ..." else ""), call. = FALSE)
}

.backtick <- function(x) paste0("`", x, "`", collapse = ", ")

# Treat "" and whitespace as missing: coupon fields left blank are the normal
# way an unused coupon is recorded, and they must not match each other.
.blank_to_na <- function(x) {
  x <- as.character(x)
  x[!nzchar(trimws(x)) | is.na(x)] <- NA_character_
  x
}
