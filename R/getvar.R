# Argument resolution.
#
# Every argument that names a per-subject column is captured with
# rlang::enquo() and resolved with rlang::eval_tidy() against `data`, so a bare
# column name, an extracted vector, and a computed expression are all the same
# call:
#
#   hcg(gender, data = dat, population_size = 5000)      # conventional columns
#   hcg(gender, id = SER, degree = NETWORK, data = dat)  # names differ
#   hcg(dat$gender, dat$id, dat$recruiter_id, dat$degree)  # no data= at all
#   hcg(.data[[v]], data = dat)                          # programmatic
#
# This is one rule, not two APIs: when `data` is absent, or the name is not a
# column of it, evaluation falls through to the caller, which is exactly the
# raw-vector case. Functions taking fitted tables or matrices rather than
# respondent columns (hcg_transition, ss_inclusion_weights, the inclusion
# kernels) get no `data` argument at all.
#
# WHY TIDY EVALUATION RATHER THAN base eval(expr, data, env)
#
# Data masking searches `data` FIRST, so a column shadows a caller variable of
# the same name. That is deliberate -- the point of `data = dat` is that
# `gender` means the column -- and it is what dplyr and ggplot2 do. The problem
# is not the default, it is that base eval() gives the user no way to override
# it, so a collision had no remedy at all:
#
#   dat$v <- 1; v <- "gender"; hcg(dat[[v]], data = dat)   # cryptic error
#   x <- dat$gender; dat$x <- 1; hcg(x, data = dat)        # SILENTLY wrong
#
# Tidy evaluation supplies the spellings that say which one was meant, and they
# are the ones a tidyverse user already knows:
#
#   .data$gender   the column, always; errors if there is no such column
#   .env$gender    the caller's variable, always
#   .data[[v]]     the column named by the caller's `v` -- immune, because
#                  rlang evaluates a pronoun subscript outside the mask
#   !!gender       inject the caller's value before evaluation
#
# Capture must be enquo(), never substitute(). `!!` is expanded when an
# expression is CAPTURED, so new_quosure(substitute(x), env) has already lost
# it and reads `!!x` as double negation -- silently returning a logical vector
# rather than the injected value. (rlang::expr_interp() would expand it after
# the fact, but is deprecated in favour of inject().) Quosures also carry their
# own environment, which is why the helpers below need no `env` argument and
# why passing one down through a wrapper is safe.
#
# Required-but-inferrable arguments carry NO default -- writing `= NULL` would
# advertise them as optional when they are not. They are detected with
# missing() and fall back to a same-named column of `data`. (A self-referential
# default such as `function(id = id)` cannot be used: R raises "recursive
# default argument reference".)

# Evaluate one captured column expression against `data`. Centralized so the
# NSE dialect is defined in exactly one place.
.mask_eval <- function(quo, data) {
  rlang::eval_tidy(quo, data = data)
}

# `data` sitting where a vector was meant is the failure mode when a caller
# passes arguments positionally against a changed signature. Left to the mask
# builder, a numeric `data` reports "Must subset the data pronoun" or similar,
# which names neither the argument nor the cause.
.check_data <- function(data) {
  if (!is.null(data) && !is.data.frame(data) && !is.list(data)) {
    stop(sprintf(
      "`data` must be a data frame or list, not %s. Did an argument get passed positionally into `data`?",
      class(data)[1]), call. = FALSE)
  }
  invisible(TRUE)
}

# Resolve one argument. `quo` is enquo(arg), or NULL when the caller did not
# supply it; `col` is the conventional column name to fall back to.
.getvar <- function(quo, data, col, arg = col) {
  .check_data(data)
  if (is.null(quo)) {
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
  .mask_eval(quo, data)
}

# The optional counterpart of .getvar(): resolve a same-named column of `data`
# when the argument was not supplied, but return NULL rather than erroring if
# there is no such column.
#
# This is for arguments that are genuinely optional -- `time` is the only one
# -- where absence has a defined meaning (fall back to wave) rather than being
# a mistake. Keeping it separate from .getvar() keeps that distinction
# explicit: .getvar() is for things whose absence is an error.
.optvar <- function(quo, data, col, supplied) {
  if (!supplied) {
    if (!is.null(data) && col %in% names(data)) return(data[[col]])
    return(NULL)
  }
  .mask_eval(quo, data)
}

# Guard for functions carrying `...` for internal/testing options. A bare
# `...` silently swallows a misspelling -- hcg_bootstrap(n_sample = 100) would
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
