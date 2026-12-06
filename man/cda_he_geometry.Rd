\name{cda_he_geometry}
\alias{cda_he_geometry}
\title{Native projected hypothesis and error geometry}
\usage{
cda_he_geometry(fit, dims = c(1L, 2L), space = c("canonical", "response"),
  geometry = c("observed", "fitted"), whiten = FALSE, npoints = 73L, tol = 1e-10)
}
\arguments{
\item{fit}{Native classical, ridge, shrinkage or term/contrast CDA fit.}
\item{dims}{Two or three distinct indices in the chosen space.}
\item{space}{Canonical directions or original response coordinates.}
\item{geometry}{Observed or fitted scatter pair.}
\item{whiten}{Apply symmetric inverse square root of projected E/df to both matrices.}
\item{npoints}{Number of vertices per curve (17 to 181).}
\item{tol}{Relative spectral tolerance.}
}
\value{List with projection, projected SSCP, shape matrices, paths, ranks and labels.}
\description{Native descriptive HE geometry. Both matrices are divided by the nominal residual degrees of freedom. Observed uses empirical H/E; fitted uses the actual estimation metric. The optional whitening acts on the selected projected E, not the full response space. Shape boundaries are not calibrated tests. Rank-deficient matrices are allowed, except singular E cannot be whitened.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_he_geometry-01: Canonical H/E
cda_he_geometry(f)$ranks
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_he_geometry-02: Fitted whitened ridge
cda_he_geometry(r,geometry="fitted",whiten=TRUE)$shape
# Case cda_he_geometry-03: Three original response coordinates
cda_he_geometry(f,1:3,space="response")$ranks
}
