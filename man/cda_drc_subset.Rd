\name{cda_drc_subset}
\alias{cda_drc_subset}
\title{Observed total-space DRC for a subset}
\usage{
cda_drc_subset(fit, variables)
}
\arguments{
  \item{fit}{Native H/E fit.}
  \item{variables}{Distinct fitted variable names.}
}
\description{Observed total-space DRC for a subset.}
\details{Uses the observed total scatter (selected H plus E for a term). Parallel DRCs add within the subset; total DRC uses the joint component length, not the sum of individual lengths. See Thomas (1992), Appendix B and C.}
\value{Data frame with one row per retained dimension.}
\examples{
f <- cda(y=iris[,1:4], group=iris$Species)
r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
# Case cda_drc_subset-01: Singleton
cda_drc_subset(f, "Petal.Length")
# Case cda_drc_subset-02: Two-variable joint length
cda_drc_subset(f, c("Petal.Length", "Petal.Width"))
# Case cda_drc_subset-03: Full variable set
cda_drc_subset(r, names(iris)[1:4])
}
