\name{cda_importance_compare}
\alias{cda_importance_compare}
\title{Comparative point attribution table}
\usage{
cda_importance_compare(x, value = c("rank", "estimate"))
}
\arguments{
  \item{x}{Long attribution table for one fit.}
  \item{value}{Rank or estimate.}
}
\description{Comparative point attribution table.}
\details{No consensus rank is computed. Each column has its own estimand, metric, scope, unit, axis and weighting. Duplicate keys are rejected.}
\value{List of a wide table, column dictionary, selected value and optional pair dictionary.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_importance_compare-01: Loss rankings
cda_importance_compare(cda_importance(f,"loss"))

a <- cda_importance(f,"mahalanobis")
# Case cda_importance_compare-02: Pairwise estimates
cda_importance_compare(a,"estimate")

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_importance_compare-03: Singh ranking for ridge
cda_importance_compare(cda_importance(r,"singh"))
}
