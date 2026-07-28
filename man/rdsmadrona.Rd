% Hand-written; regenerate from R/data.R roxygen when the package moves to a
% roxygen-generated NAMESPACE (Phase 1).
\name{rdsmadrona}
\alias{rdsmadrona}
\docType{data}
\title{Simulated RDS sample from a Madrona-type population}
\description{
A simulated respondent-driven sampling study of 500 subjects drawn from a
population of 1000. Unlike its counterpart in the RDS package this is a
plain \code{data.frame}: RDS2 has no \code{rds.data.frame} class, so the
design metadata that used to live in attributes is documented here and must
be passed explicitly to RDS2's functions.
}
\usage{data(rdsmadrona)}
\format{
A \code{data.frame} with 500 rows and 9 columns:
\describe{
  \item{id}{subject identifier (character)}
  \item{recruiter.id}{identifier of the subject's recruiter; a value not
    appearing in \code{id} marks a seed}
  \item{degree}{self-reported network size}
  \item{disease}{binary outcome, the trait of interest}
  \item{todiseased, tonondiseased}{number of ties to diseased and
    non-diseased alters (known because the population is simulated; not
    observable in a real study)}
  \item{wave}{recruitment wave, 0 for seeds}
  \item{seed}{identifier of the seed heading this subject's chain}
  \item{weights}{weights carried over from the original dataset}
}
}
\section{Design metadata}{
Population size 1000 (the original recorded 500 / 1000 / 1500 as a
low / mid / high triple), maximum 2 coupons per subject. There is \strong{no}
recruitment-time variable, so recruitment order must be derived from the
tree rather than from a timestamp.
}
\source{
Simulated. Adapted from the \code{fauxmadrona} dataset in the RDS package by
stripping the \code{rds.data.frame} class and all design attributes.
}
\examples{
data(rdsmadrona)
str(rdsmadrona)
}
\keyword{datasets}
