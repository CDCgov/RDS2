% Hand-written in Phase 0 to repair a roxygen misattachment: the block in
% R/hcg-dual.R was separated from reversible_theta_mle() by a plain-comment
% block, so roxygen attached this title/description to the internal
% warn_structural_degeneracies() instead, leaving the exported function
% undocumented and the internal one documented. Regenerate from roxygen once
% the tags are reattached (Phase 1).
\name{reversible_theta_mle}
\alias{reversible_theta_mle}
\title{Reversible (balance-constrained) MLE of the HCG transition matrix}
\usage{
reversible_theta_mle(transition_counts, tol = 1e-12, max_iterations = 10000L)
}
\arguments{
\item{transition_counts}{Square matrix of recruiter-group by recruit-group
counts (rows = recruiter's group).}

\item{tol}{Convergence tolerance on the flow matrix.}

\item{max_iterations}{Cap on fixed-point iterations.}
}
\value{
List with \code{theta} (row-stochastic), the symmetric \code{flow} matrix,
its row sums \code{row_flow} (proportional to group edge-end totals),
\code{iterations}, and \code{converged}.
}
\description{
Fixed point (R2): \verb{flow[k, l] <- pooled[k, l] / (row_total[k] / row_flow[k]}
\verb{+ row_total[l] / row_flow[l])}, where pooled = counts + t(counts). The
fitted chain satisfies the HCG flow-balance identity exactly; structural
zeros (\code{pooled[k, l] == 0}) stay exactly zero.
}
