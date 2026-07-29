# Argument resolution.
#
# Every argument that names a per-subject column is resolved as
#   eval(substitute(arg), data, parent.frame())
# so a bare column name, an extracted vector, and a computed expression are
# all the same call:
#
#   hcg(gender, data = dat, population_size = 5000)      # conventional columns
#   hcg(gender, id = SER, degree = NETWORK, data = dat)  # names differ
#   hcg(dat$gender, dat$id, dat$recruiter_id, dat$degree)  # no data= at all
#   hcg(dat[[v]], data = dat)                            # programmatic
#
# This is one rule, not two APIs: when `data` is absent, or the name is not a
# column of it, evaluation falls through to the caller, which is exactly the
# raw-vector case. Functions taking fitted tables or matrices rather than
# respondent columns (hcg_transition, ss_inclusion_weights, the inclusion
# kernels) get no `data` argument at all.
#
# Required-but-inferrable arguments carry NO default -- writing `= NULL` would
# advertise them as optional when they are not. They are detected with
# missing() and fall back to a same-named column of `data`. (A self-referential
# default such as `function(id = id)` cannot be used: R raises "recursive
# default argument reference".)

# Resolve one argument. `sym` is substitute(arg), or NULL when the caller did
# not supply it; `col` is the conventional column name to fall back to.
.getvar <- function(sym, data, env, col, arg = col) {
  # `data` sitting where a vector was meant is the failure mode when a caller
  # passes arguments positionally against a changed signature. Left to eval(),
  # a numeric `data` is read as a frame index and the error is the useless
  # "not that many frames on the stack".
  if (!is.null(data) && !is.data.frame(data) && !is.list(data)) {
    stop(sprintf(
      "`data` must be a data frame or list, not %s. Did an argument get passed positionally into `data`?",
      class(data)[1]), call. = FALSE)
  }
  if (is.null(sym)) {
    if (is.null(data) || !col %in% names(data)) {
      stop(sprintf(
        "`%s` was not supplied and `data` %s. Pass it directly (%s = <vector>), name the column (%s = <column>), or supply a `data` with a '%s' column.",
        arg,
        if (is.null(data)) "was not given" else sprintf("has no column '%s'", col),
        arg, arg, col
      ), call. = FALSE)
    }
    return(data[[col]])
  }
  eval(sym, data, env)
}

# The optional counterpart of .getvar(): resolve a same-named column of `data`
# when the argument was not supplied, but return NULL rather than erroring if
# there is no such column.
#
# This is for arguments that are genuinely optional -- `time` is the only one
# -- where absence has a defined meaning (fall back to wave) rather than being
# a mistake. Keeping it separate from .getvar() keeps that distinction
# explicit: .getvar() is for things whose absence is an error.
.optvar <- function(sym, data, env, col, supplied) {
  if (!supplied) {
    if (!is.null(data) && col %in% names(data)) return(data[[col]])
    return(NULL)
  }
  eval(sym, data, env)
}

# Guard for functions carrying `...` for internal/testing options. A bare
# `...` silently swallows a misspelling -- rds_bootstrap(n_sample = 100) would
# be ignored and the default n_samples used -- which is exactly the class of
# silent failure this package is being reworked to remove.
.check_dots <- function(dots, known, call_name) {
  nms <- names(dots)
  if (is.null(nms) && length(dots)) {
    stop(sprintf("%s(): unnamed arguments passed through `...`", call_name),
         call. = FALSE)
  }
  bad <- setdiff(nms, known)
  if (length(bad)) {
    stop(sprintf("%s(): unrecognized argument(s) %s. Known `...` options: %s.",
                 call_name, paste0("`", bad, "`", collapse = ", "),
                 paste0("`", known, "`", collapse = ", ")), call. = FALSE)
  }
  invisible(TRUE)
}

# Pull one option out of `...` with a default.
.dot <- function(dots, name, default) {
  if (name %in% names(dots)) dots[[name]] else default
}
