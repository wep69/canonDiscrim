\name{cda_suppression}
\alias{cda_suppression}
\title{Exploratory DRC suppression and conditioning diagnostics}
\usage{
cda_suppression(fit, parallel_max = NULL, total_min = .25,
  small_root_share = .02)
}
\arguments{
  \item{fit}{Native H/E fit.}
  \item{parallel_max}{Maximum absolute parallel ratio for a possible suppressor; NULL uses 1/(2p).}
  \item{total_min}{Minimum total DRC magnitude.}
  \item{small_root_share}{Residual correlation eigenvalue share threshold.}
}
\description{Exploratory DRC suppression and conditioning diagnostics.}
\details{Thresholds are exploratory and configurable; .25 is a package convention, not a published significance criterion. Small parallel and large total DRC suggest possible suppression. Negative parallel ratios and small residual eigenvalues merit sensitivity analysis. Not formal tests.}
\value{Table with flags and residual eigenvalue shares as an attribute.}
\examples{
f <- cda(y=iris[,1:4], group=iris$Species)
r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
# Case cda_suppression-01: Default exploratory flags
cda_suppression(f)
# Case cda_suppression-02: Alternative screening thresholds
cda_suppression(f, parallel_max=.05, total_min=.4)
# Case cda_suppression-03: Ridge directions
cda_suppression(r)
}
