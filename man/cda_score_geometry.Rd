\name{cda_score_geometry}
\alias{cda_score_geometry}
\title{Prepare canonical score, centroid and structure-vector coordinates}
\usage{
cda_score_geometry(fit, dims = c(1L, 2L),
  metric = c("total", "within", "between", "fitted_within", "effect_total"),
  vector_scale = NULL, regions = NULL)
}
\arguments{
\item{fit}{Native one-way or term CDA fit.}
\item{dims}{Two or three distinct retained canonical dimensions.}
\item{metric}{Scatter metric for structure correlations.}
\item{vector_scale}{Positive display multiplier; NULL derives a common scalar.}
\item{regions}{Optional cda_centroid_regions output from the same reference fit and axes.}
}
\value{List of scores, observed centroids, correlations and display vectors, regions and labels.}
\description{Prepare actual canonical scores, observed centroids (one-way fits only) and structure vectors. All vectors share one display multiplier; correlation coefficients themselves are returned separately. Optional region geometry is checked against reference data, weights, coefficients, origin and centroids. Recompute older region objects.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_score_geometry-01: Default structural vectors
cda_score_geometry(f)$vectors
# Case cda_score_geometry-02: Within vectors with alternative scale
cda_score_geometry(f,metric="within",vector_scale=2)$vectors
# Case cda_score_geometry-03: Ridge centroid coordinates
cda_score_geometry(cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2))$centroids
}
