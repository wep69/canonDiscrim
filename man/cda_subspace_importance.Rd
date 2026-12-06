\name{cda_subspace_importance}
\alias{cda_subspace_importance}
\title{Standardized coefficient subspace participation}
\usage{
cda_subspace_importance(fit, dims = NULL,
  metric = c("fitted_within", "within", "total"), tol = 1e-10)
}
\arguments{
  \item{fit}{Native H/E fit.}
  \item{dims}{Distinct retained dimensions, or NULL for all.}
  \item{metric}{Scatter used for marginal standardization.}
  \item{tol}{Relative rank tolerance.}
}
\description{Standardized coefficient subspace participation.}
\details{Diagonal of the Euclidean orthogonal projector in standardized original-variable coefficient coordinates, divided by its rank. Invariant to nonsingular changes of basis within the selected subspace. Not an attribution of between-group separation. Changing the selected subspace or metric changes the estimand.}
\value{Long table with participation, leverage, rank and selected dimensions.}
\examples{
f <- cda(y=iris[,1:4], group=iris$Species)
r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
# Case cda_subspace_importance-01: Full retained subspace
cda_subspace_importance(f)
# Case cda_subspace_importance-02: One direction only
cda_subspace_importance(f, dims=1)
# Case cda_subspace_importance-03: Total metric for ridge
cda_subspace_importance(r, metric="total")
}
