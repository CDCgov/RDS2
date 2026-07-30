# rid_from_coupons(): recovering the recruitment tree from coupon records.

cp <- data.frame(
  id = c("a", "b", "c", "d", "e"),
  own = c("", "c1", "c2", "", "c3"),
  cp1 = c("c1", "c3", NA, NA, NA),
  cp2 = c("c2", NA, NA, NA, NA),
  stringsAsFactors = FALSE
)
# a issues c1, c2 -> recruits b, c.  b issues c3 -> recruits e.  d is a seed.
cp_expected <- c("seed", "a", "a", "seed", "b")

test_that("the tree is recovered from coupons", {
  # as.character() rather than unname(): the result carries an `n_seeds`
  # attribute, which unname() leaves in place.
  expect_equal(as.character(rid_from_coupons(id, own, c(cp1, cp2), data = cp)),
               cp_expected)
})

test_that("all four ways of naming the coupon columns agree", {
  bare <- rid_from_coupons(id, own, c(cp1, cp2), data = cp)
  strs <- rid_from_coupons(id, own, c("cp1", "cp2"), data = cp)
  chr <- rid_from_coupons(id, own, c("cp1", "cp2"), data = cp)
  lst <- rid_from_coupons(cp$id, cp$own, list(cp$cp1, cp$cp2))
  mat <- rid_from_coupons(cp$id, cp$own, as.matrix(cp[, c("cp1", "cp2")]))
  frm <- rid_from_coupons(cp$id, cp$own, cp[, c("cp1", "cp2")])
  for (got in list(strs, chr, lst, mat, frm)) {
    expect_equal(as.character(got), as.character(bare))
  }
})

test_that("a bare c() of columns is not concatenated into one vector", {
  # The failure this guards: evaluating `c(cp1, cp2)` whole in `data` gives a
  # single length-10 vector, which would silently misalign every subject.
  got <- rid_from_coupons(id, own, c(cp1, cp2), data = cp)
  expect_length(got, nrow(cp))
})

test_that("seeds are those whose coupon nobody issued", {
  got <- rid_from_coupons(id, own, c(cp1, cp2), data = cp)
  expect_equal(attr(got, "n_seeds"), 2L)
  expect_equal(which(got == "seed"), c(1L, 4L))
})

test_that("blank and NA coupon fields are both treated as absent", {
  # "" is how an unused coupon is usually recorded; two blanks must not match
  # each other and make one subject the other's recruiter.
  d <- cp
  d$own <- c("", "c1", "", "", "")
  got <- rid_from_coupons(id, own, c(cp1, cp2), data = d)
  expect_equal(attr(got, "n_seeds"), 4L)
})

test_that("issued-but-unredeemed coupons are not an error", {
  # b issues c3 and nobody redeems it in this variant
  d <- cp
  d$own[5] <- ""
  expect_silent(rid_from_coupons(id, own, c(cp1, cp2), data = d))
})

test_that("the seed sentinel avoids colliding with a real id", {
  d <- cp
  d$id[1] <- "seed"                      # a real subject now called "seed"
  got <- rid_from_coupons(id, own, c(cp1, cp2), data = d)
  # Subjects 2 and 3 really were recruited by the subject whose id is "seed",
  # so their recruiter_id is "seed". The SEEDS must therefore get something
  # else, or the two would be indistinguishable.
  expect_equal(as.character(got)[2:3], c("seed", "seed"))
  expect_equal(as.character(got)[c(1L, 4L)], c("seed0", "seed0"))
  expect_true(rds_validate_tree(d$id, got))
})

test_that("the result feeds straight into the tree helpers", {
  d <- cp
  d$recruiter_id <- rid_from_coupons(id, own, c(cp1, cp2), data = d)
  expect_true(rds_validate_tree(id, recruiter_id, data = d))
  expect_equal(rds_wave(id, recruiter_id, data = d), c(0L, 1L, 1L, 0L, 2L))
})

# ---- errors ----------------------------------------------------------------

test_that("a coupon issued by two subjects is an error, not a silent overwrite", {
  # RDS assigns in row order and lets the later row win. That makes the tree
  # wrong with no indication, which is exactly the class of failure this
  # package exists to remove.
  d <- cp
  d$cp1[2] <- "c1"                       # both a and b claim to issue c1
  expect_error(rid_from_coupons(id, own, c(cp1, cp2), data = d),
               "issued by more than one subject")
  expect_error(rid_from_coupons(id, own, c(cp1, cp2), data = d), "c1")
})

test_that("a duplicate or missing subject_id is refused", {
  d <- cp; d$id[2] <- "a"
  expect_error(rid_from_coupons(id, own, c(cp1, cp2), data = d), "not unique")
  d2 <- cp; d2$id[2] <- NA
  expect_error(rid_from_coupons(id, own, c(cp1, cp2), data = d2), "missing")
})

test_that("redeeming your own coupon is refused", {
  d <- cp
  d$own[1] <- "c1"                       # a redeems the coupon a issued
  expect_error(rid_from_coupons(id, own, c(cp1, cp2), data = d),
               "issued themselves")
})

test_that("a mismatched column length is caught", {
  expect_error(rid_from_coupons(cp$id, cp$own, list(cp$cp1, cp$cp2[1:3])),
               "coupon column 2 has 3 entries")
  expect_error(rid_from_coupons(cp$id, cp$own[1:2], list(cp$cp1)),
               "subject_coupon has 2 entries")
})

test_that("character column names that are not in data are diagnosed", {
  expect_error(rid_from_coupons(cp$id, cp$own, c("nope1", "nope2")),
               "no `data` was given")
  expect_error(rid_from_coupons(id, own, c("nope1", "nope2"), data = cp),
               "names column")
})

test_that("a lone character column is read as data, not as column names", {
  # cp1 holds coupon VALUES, which are character. Reading a character column
  # as a list of column names would break every single-coupon study.
  got <- rid_from_coupons(cp$id, cp$own, cp$cp1)
  expect_equal(as.character(got), c("seed", "a", "seed", "seed", "b"))
})

# ---- internals -------------------------------------------------------------

test_that(".blank_to_na treats whitespace as missing", {
  expect_equal(RDS2:::.blank_to_na(c("a", "", "  ", NA, "b")),
               c("a", NA, NA, NA, "b"))
})

test_that(".coupon_columns keeps columns separate for every input form", {
  q <- function(e) rlang::new_quosure(e, environment())
  got <- RDS2:::.coupon_columns(q(quote(c(cp1, cp2))), cp)
  expect_length(got, 2L)
  expect_equal(got[[1]], cp$cp1)
  got2 <- RDS2:::.coupon_columns(q(quote(c("cp1", "cp2"))), cp)
  expect_equal(got2, got)
})

test_that(".coupon_columns handles a single column", {
  got <- RDS2:::.coupon_columns(
    rlang::new_quosure(quote(cp1), environment()), cp)
  expect_length(got, 1L)
  expect_equal(got[[1]], cp$cp1)
})

test_that("coupons accept the tidy pronouns like any other column argument", {
  # `c(.data$cp1, .data$cp2)` must still be split into two columns rather than
  # concatenated, so the pronoun has to survive the expression surgery in
  # .coupon_columns() rather than be evaluated whole.
  got <- rid_from_coupons(id, own, c(.data$cp1, .data$cp2), data = cp)
  expect_equal(got, rid_from_coupons(id, own, c(cp1, cp2), data = cp))
})

test_that("a missing coupon column says which name is missing, not which is present", {
  # The message used to read "`coupons` names column(s) `nope1`, `nope2`, but
  # `data` has `nope1`, `nope2`." -- setdiff() returns what is MISSING, and
  # the sentence claimed it was what was present.
  expect_error(rid_from_coupons(id, own, c("nope1", "nope2"), data = cp),
               "which are not in `data`")
  expect_error(rid_from_coupons(id, own, c("nope1", "nope2"), data = cp),
               "`nope1`, `nope2`")
  expect_error(rid_from_coupons(id, own, c("cp1", "nope2"), data = cp),
               "names column\\(s\\) `nope2`, which is not in `data`")
})

test_that("a column spec in a variable errors the same way as one written inline", {
  # Same typo, two spellings. The variable form used to miss the name branch,
  # be read as a 2-row column of coupon numbers, and report a LENGTH problem.
  v <- c("nope1", "nope2")
  inline <- tryCatch(rid_from_coupons(id, own, c("nope1", "nope2"), data = cp),
                     error = conditionMessage)
  viavar <- tryCatch(rid_from_coupons(id, own, v, data = cp),
                     error = conditionMessage)
  expect_equal(viavar, inline)
  expect_false(grepl("entries but there are", viavar))
})

test_that("a character column of coupon values is still read as data", {
  # The length test must not capture the legitimate one-column case: a vector
  # with one entry per subject is coupon numbers, whatever it contains.
  one <- rid_from_coupons(id, own, cp$cp1, data = cp)
  expect_equal(one, rid_from_coupons(id, own, c(cp1), data = cp))
})
