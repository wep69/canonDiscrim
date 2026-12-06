\name{cda_singh}
\alias{cda_singh}
\title{Signed Singh-style centroid divergence attribution}
\usage{
cda_singh(fit, metric = c("observed", "fitted"), tol = 1e-10)
}
\arguments{
  \item{fit}{Native one-way H/E fit.}
  \item{metric}{Observed or fitted pooled residual covariance.}
  \item{tol}{Relative tolerance.}
}
\description{Signed Singh-style centroid divergence attribution.}
\details{Uses the signed pairwise decomposition documented by biotools for Singh (1981), applied to group centroids. Equal pair weights; not a sum over all individual observations. Signed fractions need not be between zero and one. Also returns absolute_contribution and absolute_fraction, matching the absolute value of each summed contribution as in biotools source; this variant is not a conserved decomposition of squared distance. Direct R parity is pending.}
\value{A data frame of signed sums, fractions, rank and number of centroid pairs.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_singh-01: Classical criterion
cda_singh(f)

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_singh-02: Regularized metric
cda_singh(r,"fitted")

w <- cda(y=iris[,1:4],group=iris$Species,frequency=rep(2,nrow(iris)))
# Case cda_singh-03: Compressed frequency representation
cda_singh(w)
}
