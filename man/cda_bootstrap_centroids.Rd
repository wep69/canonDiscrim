\name{cda_bootstrap_centroids}
\alias{cda_bootstrap_centroids}
\title{Bootstrap centroid coordinates}
\usage{cda_bootstrap_centroids(bootstrap, dims=c(1L,2L),
  coordinates=c("fixed","refitted"), gap_tol=.05, min_cosine=.7, match_margin=.05)}
\arguments{
\item{bootstrap}{Output of cda_bootstrap.}
\item{dims}{Distinct available canonical dimension indices.}
\item{coordinates}{Fixed original axes and origin, or refitted and matched axes with replicate origin.}
\item{gap_tol}{Relative root-gap threshold if alignment is needed.}
\item{min_cosine}{Minimum matching cosine.}
\item{match_margin}{Minimum matching margin.}
}
\description{Collects joint centroid vectors in either fixed reference or matched refitted coordinates.}
\details{Fixed coordinates use resampling counts and case analytic weights; no refit is needed. Refitted coordinates require stored fits and jointly identifiable simple axes, and incorporate changing axis scale and origin. These are different estimands. Near-tied axes are not rotated into identifiable axes.}
\value{A cda_bootstrap_centroids object with draws, status matrix and metadata.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=20,seed=12)
# Case cda_bootstrap_centroids-01: Fixed reference axes
cda_bootstrap_centroids(b)
# Case cda_bootstrap_centroids-02: Refitted aligned axes
cda_bootstrap_centroids(b,coordinates="refitted")
# Case cda_bootstrap_centroids-03: One retained dimension
cda_bootstrap_centroids(b,dims=1L)
}
