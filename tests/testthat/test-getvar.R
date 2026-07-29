# Argument resolution: .getvar(), .check_dots(), .dot().
#
# These underpin every user-facing entry point, so the resolution rule itself
# is tested rather than only its consequences.

dat <- data.frame(id = as.character(1:4),
                  recruiter_id = c("s", "1", "1", "2"),
                  degree = c(4, 3, 5, 2),
                  gender = c("m", "f", "m", "f"),
                  stringsAsFactors = FALSE)

# A stand-in with the same shape as the real entry points.
f <- function(outcome, id, recruiter_id, data = NULL) {
  m <- c(id = missing(id), recruiter_id = missing(recruiter_id))
  list(outcome = RDS2:::.getvar(rlang::enquo(outcome), data, "outcome"),
       id = RDS2:::.getvar(if (m[["id"]]) NULL else rlang::enquo(id), data, "id"),
       rid = RDS2:::.getvar(if (m[["recruiter_id"]]) NULL else
                            rlang::enquo(recruiter_id), data, "recruiter_id"))
}

test_that("bare names resolve against data", {
  out <- f(gender, data = dat)
  expect_equal(out$outcome, dat$gender)
  expect_equal(out$id, dat$id)
  expect_equal(out$rid, dat$recruiter_id)
})

test_that("raw vectors work with no data at all", {
  out <- f(dat$gender, dat$id, dat$recruiter_id)
  expect_equal(out$outcome, dat$gender)
  expect_equal(out$id, dat$id)
})

test_that("bare names and raw vectors give identical results", {
  expect_identical(f(gender, data = dat), f(dat$gender, dat$id, dat$recruiter_id))
})

test_that("explicitly named columns override the convention", {
  d2 <- setNames(dat, c("SER", "recr", "NETWORK", "gender"))
  out <- f(gender, id = SER, recruiter_id = recr, data = d2)
  expect_equal(out$id, d2$SER)
  expect_equal(out$rid, d2$recr)
})

test_that("a supplied vector and data resolution can be mixed", {
  out <- f(gender, id = dat$id, data = dat)
  expect_equal(out$id, dat$id)
  expect_equal(out$rid, dat$recruiter_id)     # still from data
})

test_that("resolution falls through to the caller when data lacks the name", {
  outcome_vec <- c("x", "y", "z", "w")
  out <- f(outcome_vec, data = dat)
  expect_equal(out$outcome, outcome_vec)
})

test_that("data takes precedence over a caller object of the same name", {
  gender <- c("SHOULD", "NOT", "BE", "USED")
  expect_equal(f(gender, data = dat)$outcome, dat$gender)
})

test_that("the programmatic escape hatch dat[[v]] works", {
  v <- "gender"
  expect_equal(f(dat[[v]], data = dat)$outcome, dat$gender)
})

test_that("a computed expression is evaluated in data", {
  expect_equal(f(toupper(gender), data = dat)$outcome, toupper(dat$gender))
})

test_that("a missing argument with no fallback column errors actionably", {
  d2 <- setNames(dat, c("SER", "recr", "NETWORK", "gender"))
  expect_error(f(gender, data = d2), "`id` was not supplied")
  expect_error(f(gender, data = d2), "id = <vector>")
})

test_that("a missing argument with no data at all errors", {
  expect_error(f(c("a", "b")), "was not supplied")
})

test_that("a non-list data is rejected with a diagnosis, not a frame error", {
  # 3000 landing in `data` is what happens when a caller passes arguments
  # positionally against a changed signature; the mask builder would otherwise
  # report a subsetting failure that names neither the argument nor the cause.
  q <- rlang::new_quosure(quote(x), environment())
  expect_error(RDS2:::.getvar(q, 3000, "x"), "must be a data frame or list")
  expect_error(RDS2:::.getvar(q, 3000, "x"), "positionally")
})

test_that("a list works as data, not only a data frame", {
  out <- RDS2:::.getvar(rlang::new_quosure(quote(a), environment()),
                        list(a = 1:3), "a")
  expect_equal(out, 1:3)
})

# ---- tidy evaluation -------------------------------------------------------
#
# Column arguments are captured with enquo() and resolved with eval_tidy(), so
# the package speaks the same NSE dialect as dplyr and ggplot2. Masking is the
# default -- a column shadows a caller variable, as tested above -- and these
# are the spellings that override it when that is not what was meant.

test_that(".data$col forces the data mask", {
  gender <- c("SHOULD", "NOT", "BE", "USED")
  expect_equal(f(.data$gender, data = dat)$outcome, dat$gender)
})

test_that(".data$ errors on a column that does not exist", {
  # A bare misspelling silently falls through to the caller and can pick up an
  # unrelated object; .data$ cannot, which is the point of using it.
  expect_error(f(.data$gendre, data = dat), "not found in")
})

test_that(".env$x forces the calling environment past a shadowing column", {
  d2 <- dat
  d2$x <- 1                                  # would mask a caller `x`
  x <- dat$gender
  expect_equal(f(.env$x, data = d2)$outcome, dat$gender)
})

test_that("a bare name IS masked by a shadowing column (the documented default)", {
  # The hazard .env$ exists to answer: this is not a bug, it is data masking,
  # and it is why the remedy above is documented.
  d2 <- dat
  d2$x <- rep(1, 4)
  x <- dat$gender
  expect_equal(f(x, data = d2)$outcome, rep(1, 4))
})

test_that(".data[[v]] is immune to a column named v; dat[[v]] is not", {
  d2 <- dat
  d2$v <- rep(1, 4)                          # collides with the index variable
  v <- "gender"
  expect_equal(f(.data[[v]], data = d2)$outcome, dat$gender)
  # The unguarded spelling resolves `v` to the column and fails. Loudly, at
  # least: any column is length nrow, so `[[` cannot silently succeed.
  expect_error(f(d2[[v]], data = d2), "recursive indexing")
})

test_that("!!x injects the value rather than double-negating it", {
  # The trap that makes enquo() mandatory: new_quosure(substitute(x)) never
  # sees `!!`, so it would read this as !(!x) and return a logical vector.
  x <- dat$degree
  out <- f(!!x, data = dat)$outcome
  expect_equal(out, dat$degree)
  expect_false(is.logical(out))
})

test_that("a quosure carries its environment through a wrapper", {
  # substitute() loses the caller's frame one level up; a quosure does not.
  wrap <- function(dd, val) f(!!val, dd$id, dd$recruiter_id)$outcome
  expect_equal(wrap(dat, dat$gender), dat$gender)
})

test_that("the excluded reserved level survives .data$ resolution", {
  # The pronoun must not change what the outcome IS -- only where it is found.
  d2 <- dat
  d2$gender[2] <- NA
  expect_identical(f(.data$gender, data = d2)$outcome, d2$gender)
})

# ---- .check_dots / .dot ---------------------------------------------------

test_that(".check_dots accepts known names", {
  expect_true(RDS2:::.check_dots(list(engine = "r"), c("engine", "x"), "fn"))
  expect_true(RDS2:::.check_dots(list(), c("engine"), "fn"))
})

test_that(".check_dots rejects an unknown name and lists what is allowed", {
  expect_error(RDS2:::.check_dots(list(n_sample = 5), c("n_samples", "engine"), "fn"),
               "unrecognized argument")
  expect_error(RDS2:::.check_dots(list(n_sample = 5), c("n_samples", "engine"), "fn"),
               "n_samples")
})

test_that(".check_dots rejects unnamed pass-through arguments", {
  expect_error(RDS2:::.check_dots(list(1), c("engine"), "fn"), "unnamed")
})

test_that(".dot returns the option or its default", {
  expect_equal(RDS2:::.dot(list(engine = "r"), "engine", "cpp"), "r")
  expect_equal(RDS2:::.dot(list(), "engine", "cpp"), "cpp")
})

# ---- the guard actually fires on the real entry point ---------------------

test_that("hcg_replicates rejects a misspelled argument rather than ignoring it", {
  data(rdsmadrona, package = "RDS2")
  fit <- hcg(disease, data = rdsmadrona, population_size = 1000,
             time = seq_len(nrow(rdsmadrona)), weights = TRUE)
  expect_error(
    hcg_replicates(fit, n_samples = 2, n_sample = 5),
    "unrecognized argument")
})

test_that("hcg_replicates accepts its documented internal options", {
  data(rdsmadrona, package = "RDS2")
  fit <- hcg(disease, data = rdsmadrona, population_size = 1000,
             time = seq_len(nrow(rdsmadrona)), weights = TRUE)
  reps <- hcg_replicates(fit, n_samples = 3, fun = function(b) mean(b$degree),
                        engine = "r")
  expect_length(reps, 3)
})
