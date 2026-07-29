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

# ---- the cascade family -----------------------------------------------------

#' Simulated RDS studies of an HIV care cascade
#'
#' Five simulated respondent-driven sampling studies of the same 95-95-95
#' HIV care cascade, drawn from a homophily configuration graph so that the
#' population truth is known exactly (see [rdscascade_truth]). Each study
#' samples n = 500 from a different population size, and the study design
#' gets harder as N grows: differential activity and homophily step up
#' together, so each dataset is one coherent scenario rather than a cell of
#' a factorial design.
#'
#' | dataset | N | fraction | differential activity | homophily |
#' |---|---|---|---|---|
#' | `rdscascade1000`  | 1,000   | 0.50  | none     | none |
#' | `rdscascade2500`  | 2,500   | 0.20  | low      | none |
#' | `rdscascade5000`  | 5,000   | 0.10  | moderate | low |
#' | `rdscascade10000` | 10,000  | 0.05  | high     | low |
#' | `rdscascade100k`  | 100,000 | 0.005 | high     | moderate |
#'
#' **The two knobs do different jobs, and the same table cannot show both.**
#' Differential activity *biases* the unweighted estimate; homophily inflates
#' its *variance* and leaves the expected value alone. Measured over 30
#' replicate studies per scenario:
#'
#' | dataset | HIV+/HIV- degree | naive | HCG | lambda2 | deff |
#' |---|---|---|---|---|---|
#' | `rdscascade1000`  | 0.98 | 0.396 | 0.400 | 0.00 | 1.61 |
#' | `rdscascade2500`  | 1.23 | 0.444 | 0.401 | 0.00 | 1.53 |
#' | `rdscascade5000`  | 1.55 | 0.494 | 0.395 | 0.20 | 1.98 |
#' | `rdscascade10000` | 2.03 | 0.558 | 0.401 | 0.20 | 2.01 |
#' | `rdscascade100k`  | 2.02 | 0.578 | 0.398 | 0.36 | 2.64 |
#'
#' The truth is 0.400 throughout. Read the *naive* column against the degree
#' ratio -- that is differential activity, and it moves the unweighted
#' estimate from 0.396 to 0.578 while the HCG estimate does not move at all.
#' Read *deff* against `lambda2`, the second eigenvalue of the fitted
#' transition matrix -- that is homophily, worth about one unit of design
#' effect on top of the 1.6 that differential activity alone contributes.
#' Looking for homophily in the point estimates will find nothing, because
#' there is nothing there to find.
#'
#' Those are scenario averages, not properties of the shipped draw. A single
#' dataset's bootstrap design effect carries a standard deviation of about
#' 0.25, so `rdscascade100k` reads nearer 3.0 than its scenario's 2.64; the
#' shipped `naive` and `HCG` values likewise differ from the table by up to a
#' sampling standard deviation.
#'
#' @format Each is a plain `data.frame` with 500 rows and 10 columns:
#' \describe{
#'   \item{id}{subject identifier (character)}
#'   \item{recruiter_id}{the recruiter's `id`; `"seed"` for the 10 seeds}
#'   \item{degree}{network size (lognormal in the population; correlated
#'     with cascade state when differential activity is on)}
#'   \item{time}{interview date (`Date`). Recorded to the day, so
#'     timestamps tie heavily -- the case where recruitment order needs the
#'     wave tiebreak, which [rds_estimate()] applies automatically.}
#'   \item{age}{age in years, 18--70, negatively correlated with network
#'     size}
#'   \item{hiv}{factor, `Negative`/`Positive` (population share 0.4
#'     positive)}
#'   \item{diagnosed}{factor, `No`/`Yes`; **`NA` for HIV-negative subjects**}
#'   \item{on_art}{factor, `No`/`Yes`; `NA` unless diagnosed -- you cannot be
#'     on treatment for a diagnosis you do not have}
#'   \item{suppressed}{factor, `No`/`Yes`; `NA` only for HIV-negative
#'     subjects. Measured on everyone HIV+, treated or not: a viral load is
#'     drawn from every diagnosed patient in a real survey, and an untreated
#'     person is essentially never suppressed}
#'   \item{cascade}{all of the above as one five-level factor: `HIV-`,
#'     `HIV+ undiagnosed`, `HIV+ diagnosed, no ART`,
#'     `HIV+ on ART, unsuppressed`, `HIV+ on ART, suppressed`}
#' }
#'
#' @details
#' **The cascade.** p(HIV+) = 0.4 and each of the three 95-style steps at
#' 0.9 conditional on the one before, giving population shares 0.6000 /
#' 0.0400 / 0.0360 / 0.0324 / 0.2916 across the five states.
#'
#' **The conditional coding is deliberate, and the three rules differ.** Each
#' indicator is `NA` exactly where the question does not apply, so each step
#' of the cascade is a direct estimate with no subsetting:
#' `rds_estimate(suppressed, data = d, population_size = N)` reports viral
#' suppression among **all** people living with HIV -- the UNAIDS reading,
#' truth `0.9^3 = 0.729` here -- while `rds_estimate(on_art, ...)` conditions
#' on the diagnosed and so uses fewer subjects. The excluded-level machinery
#' keeps the recruitment chains intact through the `NA` subjects either way.
#'
#' **The indicators are labelled factors**, so `rds_estimate()` reads them as
#' categorical from the declared type with no `factor()` wrapper, and prints
#' as words. The affirmative level is **last** in each pair
#' (`Negative`/`Positive`, `No`/`Yes`): that preserves the 0/1 semantics these
#' replaced, makes the binary diagnostic plots show the affirmative rather
#' than its complement, and gives `glm()` the negative level as its
#' reference.
#'
#' **Differential activity** makes the undiagnosed the best-connected group
#' and the suppressed the least (among HIV+), so at the higher levels the
#' unweighted sample substantially over-represents HIV+ subjects -- the
#' classic RDS confound these datasets exist to demonstrate. **Homophily**
#' clusters recruitment on HIV status, with a milder secondary clustering
#' among those in care; it is never applied to the cascade states
#' uniformly, which would assert that virally suppressed people
#' preferentially know one another as such.
#'
#' @section These are typical draws, chosen as such:
#' Each shipped dataset is the first simulation seed (scanned in a fixed
#' order) whose HCG estimate of HIV prevalence lands within one sampling
#' standard deviation of the truth and whose unweighted sample prevalence
#' is within one standard deviation of its scenario's typical value. The
#' estimator is unbiased in these scenarios (measured bias at most 0.007
#' over pilot replications), so this rejects tail draws, not inconvenient
#' ones. The consequence: **do not use these datasets to assess estimator
#' variability or interval coverage** -- they are centred by construction.
#' Simulate fresh draws with `data-raw/rdscascade.R` for that.
#'
#' @source Simulated; `data-raw/rdscascade.R` regenerates every dataset
#'   byte-for-byte, and documents the generating model in full.
#' @seealso [rdscascade_truth] for the exact population values.
#' @examples
#' data(rdscascade10000)
#'
#' # The confound, and the correction: at high differential activity the
#' # unweighted sample over-represents HIV+ subjects.
#' mean(rdscascade10000$hiv == "Positive")         # naive, inflated
#' rds_estimate(hiv, data = rdscascade10000,
#'              population_size = 10000)           # corrected (truth 0.40)
#'
#' # Each step of the cascade, among exactly those it applies to. No factor()
#' # wrapper: the columns are already labelled factors.
#' rds_estimate(diagnosed, data = rdscascade10000,
#'              population_size = 10000)           # truth 0.90
#' rds_estimate(suppressed, data = rdscascade10000,
#'              population_size = 10000)           # truth 0.9^3 = 0.729
#' @name rdscascade
NULL

#' @rdname rdscascade
"rdscascade1000"

#' @rdname rdscascade
"rdscascade2500"

#' @rdname rdscascade
"rdscascade5000"

#' @rdname rdscascade
"rdscascade10000"

#' @rdname rdscascade
"rdscascade100k"

#' Population truth for the rdscascade datasets
#'
#' The exact population composition each [rdscascade] study was drawn from,
#' one row per dataset x cascade state. Because the populations are
#' simulated, these are realized values (after integer rounding of group
#' sizes and the lognormal degree draw), not the nominal targets -- they
#' are what an estimator should recover.
#'
#' @format A `data.frame` with 25 rows and 9 columns:
#' \describe{
#'   \item{dataset}{which `rdscascade*` dataset the row describes}
#'   \item{N, n, fraction}{population size, sample size, and n/N}
#'   \item{activity, homophily}{the scenario's differential-activity and
#'     homophily levels}
#'   \item{group}{cascade state}
#'   \item{share}{the state's realized population share}
#'   \item{mean_degree}{the state's realized population mean degree}
#' }
#' @examples
#' data(rdscascade_truth)
#' # What should rds_estimate(cascade, ...) recover on rdscascade5000?
#' subset(rdscascade_truth, dataset == "rdscascade5000",
#'        select = c(group, share, mean_degree))
"rdscascade_truth"
