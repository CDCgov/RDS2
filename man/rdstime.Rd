% Hand-written; regenerate from R/data.R roxygen when the package moves to a
% roxygen-generated NAMESPACE (Phase 1).
\name{rdstime}
\alias{rdstime}
\docType{data}
\title{Simulated RDS sample with recruitment times}
\description{
A simulated respondent-driven sampling study of 511 subjects carrying genuine
recruitment timestamps, which makes it the fixture of choice for anything
depending on recruitment ordering. A plain \code{data.frame}; see the note in
\code{\link{rdsmadrona}}.
}
\usage{data(rdstime)}
\format{
A \code{data.frame} with 511 rows and 5 columns:
\describe{
  \item{SER}{subject identifier (character)}
  \item{NETWORK}{self-reported network size}
  \item{DATEINTERVIEW}{interview date-time (\code{POSIXct}), the recruitment
    time}
  \item{var1}{binary outcome}
  \item{recruiter.id}{identifier of the subject's recruiter; seeds carry the
    literal value \code{"seed"}}
}
}
\section{Design metadata}{
Population size 3000. Note the non-obvious column naming: the identifier is
\code{SER} and the degree variable is \code{NETWORK}.
}
\source{
Simulated. Adapted from the \code{fauxtime} dataset in the RDS package by
stripping the \code{rds.data.frame} class and all design attributes.
}
\examples{
data(rdstime)
str(rdstime)
}
\keyword{datasets}
