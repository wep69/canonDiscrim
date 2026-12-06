\name{cda_centroid_regions}
\alias{cda_centroid_regions}
\title{Approximate bootstrap centroid regions}
\usage{cda_centroid_regions(x, level=.95, shape=c("ellipsoid","radial"),
  min_valid=100L, min_fraction=.8, min_tail=5L, npoints=61L, tol=1e-10)}
\arguments{
\item{x}{Output of cda_bootstrap_centroids with two or three dimensions.}
\item{level}{Nominal quantile level in (0,1).}
\item{shape}{Empirical covariance-shaped ellipsoid or Euclidean radial circle/sphere.}
\item{min_valid}{Minimum number of jointly usable replicates (at least two).}
\item{min_fraction}{Minimum usable fraction of all attempts.}
\item{min_tail}{Minimum expected draws above the nominal radius quantile.}
\item{npoints}{Number of angular vertices (5 to 361).}
\item{tol}{Relative positive-definiteness tolerance.}
}
\description{Constructs reference-centered empirical displacement regions per centroid.}
\details{Covariance is estimated across jointly usable bootstrap vectors. The radius is the empirical type-1 quantile of standardized or Euclidean displacement. Singular covariance is reported rather than silently regularized. These approximate pointwise regions are neither simultaneous confidence regions nor observation dispersion or prediction ellipsoids. Empirical inclusion is not evidence of frequentist coverage. Radius is standardized for ellipsoid shape. Ring and vertex indices specify paths/wireframes.}
\value{List with centroid centers, group summaries, shape matrices and 2D/3D boundary coordinates.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=20,seed=12)
z <- cda_bootstrap_centroids(b)
# Case cda_centroid_regions-01: Withheld region with too few draws
cda_centroid_regions(z) # withheld by default
# Case cda_centroid_regions-02: Illustrative elliptical region
cda_centroid_regions(z,level=.8,min_valid=10,min_tail=1)
# Case cda_centroid_regions-03: Illustrative radial region
cda_centroid_regions(z,shape="radial",level=.8,min_valid=10,min_tail=1)
# Three genuine canonical axes in a synthetic four-group example
set.seed(2026)
g <- factor(rep(LETTERS[1:4],each=20))
M <- rbind(c(0,0,0),c(4,0,0),c(0,3,0),c(0,0,2))
Y <- matrix(rnorm(240),80,3)+M[as.integer(g),]
colnames(Y) <- c("a","b","c")
f3 <- cda(y=Y,group=g)
z3 <- cda_bootstrap_centroids(cda_bootstrap(f3,R=30,seed=3),dims=1:3)
# Case cda_centroid_regions-04: Three-dimensional simulated region
cda_centroid_regions(z3,level=.8,min_valid=10,min_tail=1,npoints=11)$summary
}
