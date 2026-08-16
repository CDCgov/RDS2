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
#' The two knobs do different jobs: differential activity *biases* the
#' unweighted estimate, while homophily inflates its *variance*. On the shipped
#' data, where HIV prevalence is 0.400 in every population:
#'
#' | dataset | HIV+/HIV- degree | naive | HCG | lambda2 | deff |
#' |---|---|---|---|---|---|
#' | `rdscascade1000`  | 1.04 | 0.396 | 0.400 | -0.02 | 1.54 |
#' | `rdscascade2500`  | 1.17 | 0.450 | 0.418 | +0.03 | 1.62 |
#' | `rdscascade5000`  | 1.32 | 0.472 | 0.370 | +0.24 | 1.63 |
#' | `rdscascade10000` | 2.31 | 0.576 | 0.391 | +0.20 | 2.26 |
#' | `rdscascade100k`  | 1.97 | 0.554 | 0.413 | +0.41 | 3.30 |
#'
#' Read *naive* against the degree ratio for differential activity, and *deff*
#' against `lambda2` for homophily. `deff` is from [hcg_bootstrap()] at
#' `n_samples = 200`; `lambda2` from [rds_homophily()].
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
#' consequence: **do not use these datasets to assess estimator variability or
#' interval coverage** -- they are centred by construction.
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

#' Three RDS studies in one country, for pooling
#'
#' `rdswest`, `rdsnorth` and `rdseast` are simulated RDS studies in three
#' regions of one country, built so that the choice of pooling weight
#' matters. Same columns as [rdscascade10000].
#'
#' @format Data frames with `id`, `recruiter_id`, `degree`, `time`, `age`,
#'   `hiv`, `diagnosed`, `on_art`, `suppressed` and `cascade`.
#' @details
#' Population size and HIV prevalence run in **opposite** directions, so a
#' region's population and its HIV-positive population are not proportional:
#'
#' | dataset | N | n | p(HIV+) | HIV+ population | share of N | share of HIV+ |
#' |---|---|---|---|---|---|---|
#' | `rdswest`  | 12,000 | 600 | 0.08 | 960 | 0.686 | 0.394 |
#' | `rdsnorth` |  4,000 | 500 | 0.20 | 800 | 0.229 | 0.329 |
#' | `rdseast`  |  1,500 | 400 | 0.45 | 675 | 0.086 | 0.277 |
#'
#' West is a large region with a generalised epidemic and a strong treatment
#' programme; east is small, with a concentrated epidemic and a weak one. The
#' cascade steps differ to match: diagnosis at 0.95, 0.85 and 0.60.
#'
#' The consequence is that pooling the second 95 by population gives 0.897 and
#' pooling it by the population the indicator describes gives 0.820 -- a gap
#' of nearly eight points, where the `rdscascade*` studies (all at
#' p(HIV+) = 0.4) differ in the fourth decimal. See
#' `vignette("aggregation")`.
#'
#' Differential activity is `moderate` in all three, so it cannot confound the
#' comparison. Homophily is `moderate` in east and `low` elsewhere: it inflates
#' variance without moving the expected estimate, so varying it is safe, and a
#' concentrated epidemic is the more clustered network.
#'
#' **The deeper cascade states are thin in `rdswest`** -- 8% prevalence split
#' five ways leaves a handful of subjects in the bottom states at n = 600.
#' Rare-group pooling handles it for the transition fit, but use
#' [rdscascade10000] when the full five-state cascade is the subject; these
#' datasets are for `hiv` and `diagnosed`.
#'
#' @source Simulated; `data-raw/rdssites.R` regenerates them, sharing its
#'   population model with `data-raw/rdscascade.R`.
#' @seealso [rdssites_truth] for the population values.
#' @examples
#' data(rdswest); data(rdsnorth); data(rdseast)
#' # Weight by population, or by the population the estimand describes.
#' w <- rds_estimate(diagnosed, data = rdswest, population_size = 12000)
#' sum(weights(w))                                    # 12,000
#' ws <- rds_estimate(diagnosed, data = rdswest, population_size = 12000,
#'                    subset = hiv == "Positive")
#' sum(weights(ws))                                   # about 960
#' @name rdssites
"rdswest"

#' @rdname rdssites
"rdsnorth"

#' @rdname rdssites
"rdseast"

#' Population values behind the rdssites studies
#'
#' The exact population composition each of [rdswest], [rdsnorth] and
#' [rdseast] was drawn from.
#'
#' @format A data frame with one row per dataset and cascade state:
#'   \describe{
#'     \item{dataset}{which study}
#'     \item{N, n, fraction}{population size, sample size, and n/N}
#'     \item{activity, homophily}{the generating settings}
#'     \item{group}{cascade state}
#'     \item{share}{that state's exact population share}
#'     \item{mean_degree}{that state's population mean degree}
#'     \item{p_hiv}{the site's nominal HIV prevalence}
#'   }
#' @source Simulated; see `data-raw/rdssites.R`.
#' @seealso [rdssites]
#' @examples
#' data(rdssites_truth)
#' # HIV-positive population by site: the correct pooling weight for any
#' # indicator conditional on being HIV positive.
#' with(rdssites_truth,
#'      tapply(share * N, dataset, function(x) sum(x[-1])))
"rdssites_truth"
