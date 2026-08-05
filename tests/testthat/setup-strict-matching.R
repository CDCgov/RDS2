# Surface `$` partial matching during the test run.
#
# WHY THIS IS ON. An rds_estimate is a list whose bootstrap fields (`se`,
# `ci`, `deff`, `n_samples`, `replicates`) are ABSENT until rds_bootstrap()
# runs, and the print/summary/confint methods decide whether a bootstrap
# happened by asking whether the field is there. `$` partial-matches, so any
# new field whose name merely STARTS with an absent field's name silently
# answers for it.
#
# That is not hypothetical: on 2026-08-05 adding `seed_design_declared` to the
# estimate made `x$se` return the string "convenience" on un-bootstrapped
# estimates, so print and summary reported a bootstrap that never ran and
# round() was handed a character matrix. It was caught only because tests
# happened to cover printing an un-bootstrapped estimate.
#
# The fix at the call sites is exact matching (`x[["se"]]`) wherever a field's
# PRESENCE is the question. This option is the detector that keeps it fixed:
# with it on, a reintroduced partial match warns during the suite instead of
# waiting for someone to print the wrong object. Verified zero warnings across
# the suite when it was switched on, so it starts from a clean state.
#
# Optional named list elements are a genuinely dangerous pattern in R for this
# reason. Prefer exact matching for presence checks; do NOT "fix" it by
# materialising the field as NA, which converts "never ran" into "ran and
# produced NA" and defeats the refusals this package is built on.
options(warnPartialMatchDollar = TRUE)
