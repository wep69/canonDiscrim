\name{cda_potency}
\alias{cda_potency}
\title{Eigenvalue-weighted squared structural associations}
\usage{cda_potency(fit, metric = c("total", "within", "between", "fitted_within", "effect_total"), weighting = c("retained", "global"))}
\arguments{
\item{fit}{Native H/E fit.}
\item{metric}{Scatter metric for structural correlations.}
\item{weighting}{Retained roots renormalized to one, or global spectrum weights.}
}
\description{Calculates a descriptive potency index from squared structural correlations and eigenvalue proportions.}
\details{Global weighting is a partial sum if axes were omitted. Retained share is reported. Potency is not additive across variables and is not necessarily invariant to rotations of tied axes, especially for a regularized metric. An undefined component yields NA. No significance-based automatic axis selection.}
\value{Long data frame, one row per variable.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_potency-01: Default potency
cda_potency(f)
t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
# Case cda_potency-02: Global weights with truncation
cda_potency(t,weighting="global")
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_potency-03: Fitted within geometry
cda_potency(r,metric="fitted_within")
}
