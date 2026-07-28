# Example datasets. Both are plain data.frames: RDS2 has no rds.data.frame
# class and no attribute-carried metadata, so the column roles and the
# population size -- which the originals stored as attributes -- are recorded
# here in the documentation instead. Renamed from the RDS package's faux*
# datasets to make clear these are RDS2 objects of a different type, not the
# same objects re-exported. ("faux" marked them as simulated, which they
# still are; see the Source sections.)

#' Simulated RDS sample from a Madrona-type population
#'
#' A simulated respondent-driven sampling study of 500 subjects drawn from a
#' population of 1000, used throughout the RDS2 tests and examples. Unlike
#' its counterpart in the RDS package this is a plain `data.frame`; the
#' design metadata that used to live in attributes is documented below and
#' must be passed explicitly to RDS2's functions.
#'
#' @format A `data.frame` with 500 rows and 9 columns:
#' \describe{
#'   \item{id}{subject identifier (character)}
#'   \item{recruiter.id}{identifier of the subject's recruiter; a value not
#'     appearing in `id` marks a seed}
#'   \item{degree}{self-reported network size}
#'   \item{disease}{binary outcome, the trait of interest}
#'   \item{todiseased, tonondiseased}{number of the subject's ties to
#'     diseased and non-diseased alters (known because the population is
#'     simulated; not observable in a real study)}
#'   \item{wave}{recruitment wave, 0 for seeds}
#'   \item{seed}{identifier of the seed heading this subject's chain}
#'   \item{weights}{weights carried over from the original dataset}
#' }
#'
#' @section Design metadata:
#' Population size 1000 (the original recorded 500 / 1000 / 1500 as a
#' low / mid / high triple), maximum 2 coupons per subject. There is **no**
#' recruitment-time variable, so recruitment order must be derived from the
#' tree rather than from a timestamp.
#'
#' @source Simulated. Adapted from the `fauxmadrona` dataset in the RDS
#'   package by stripping the `rds.data.frame` class and all design
#'   attributes.
#' @examples
#' data(rdsmadrona)
#' str(rdsmadrona)
"rdsmadrona"

#' Simulated RDS sample with recruitment times
#'
#' A simulated respondent-driven sampling study of 511 subjects carrying
#' genuine recruitment timestamps, which makes it the fixture of choice for
#' anything that depends on recruitment ordering. A plain `data.frame`; see
#' the note on `[rdsmadrona]`.
#'
#' @format A `data.frame` with 511 rows and 5 columns:
#' \describe{
#'   \item{SER}{subject identifier (character)}
#'   \item{NETWORK}{self-reported network size}
#'   \item{DATEINTERVIEW}{interview date-time (`POSIXct`), the recruitment
#'     time}
#'   \item{var1}{binary outcome}
#'   \item{recruiter.id}{identifier of the subject's recruiter; seeds carry
#'     the literal value `"seed"`}
#' }
#'
#' @section Design metadata:
#' Population size 3000. Note the non-obvious column naming: the identifier
#' is `SER` and the degree variable is `NETWORK`.
#'
#' @section Row order:
#' Shipped in recruitment order -- sorted by `order(DATEINTERVIEW, wave)` so
#' that every subject's recruiter precedes them, which the finite-population
#' estimator requires. The RDS original was not in this order.
#'
#' The tie structure is the interesting part: 484 of 511 interviews share a
#' timestamp, because times are recorded to the minute. Sorting on
#' `DATEINTERVIEW` **alone** is therefore not enough to put recruiters before
#' recruits on this data -- the wave tiebreak does almost all the work. That
#' is why the ordering key is `(time, wave, id)` rather than `time`, and this
#' dataset is the fixture that demonstrates it.
#'
#' @source Simulated. Adapted from the `fauxtime` dataset in the RDS package
#'   by stripping the `rds.data.frame` class and all design attributes.
#' @examples
#' data(rdstime)
#' str(rdstime)
"rdstime"
