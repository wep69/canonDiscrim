\name{cda_mahalanobis}
\alias{cda_mahalanobis}
\title{Signed pairwise Mahalanobis contributions}
\usage{
cda_mahalanobis(fit, metric = c("observed", "fitted"), tol = 1e-10)
}
\arguments{
  \item{fit}{Native one-way H/E fit.}
  \item{metric}{Observed or fitted pooled residual covariance.}
  \item{tol}{Relative tolerance after diagonal equilibration.}
}
\description{Signed pairwise Mahalanobis contributions.}
\details{Fractions are undefined for identical centroids. Negative components are legitimate. No inference or generalized inverse. Regularized fitted metrics are descriptive. Pair weights are equal.}
\value{A data frame with pair IDs, group labels, variable, signed contribution, squared distance and fraction.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_mahalanobis-01: Classical pairwise decomposition
head(cda_mahalanobis(f))

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_mahalanobis-02: Fitted metric
head(cda_mahalanobis(r,"fitted"))

w <- cda(y=iris[,1:4],group=iris$Species,frequency=rep(2,nrow(iris)))
# Case cda_mahalanobis-03: Frequency representation
head(cda_mahalanobis(w))
}
