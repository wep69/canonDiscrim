\name{cda_importance}
\alias{cda_importance}
\title{Integrated point attribution table}
\usage{
cda_importance(fit, methods = c("coefficients", "structure", "potency", "drc",
  "singh", "loss"), metric = c("fitted", "observed"),
  structure_metric = c("total", "within", "between"),
  potency_metric = "total", weighting = c("retained", "global"),
  fit_id = "fit", bootstrap = NULL, tol = 1e-10,
  coalition_criterion = c("pillai", "log_wilks", "hotelling_lawley", "roy"),
  max_exact = 12L)
}
\arguments{
  \item{fit}{Native H/E fit.}
  \item{methods}{One or more families; also supports mahalanobis, shapley, dominance (exact general dominance), commonality and subspace. Default omits Singh for term fits.}
  \item{metric}{Covariance or H/E metric for distances and deletion.}
  \item{structure_metric}{Scatter metrics for structural correlations.}
  \item{potency_metric}{Scatter metric for potency.}
  \item{weighting}{Retained or global root weights.}
  \item{fit_id}{Unique user-supplied identifier if combining fits.}
  \item{bootstrap}{Optional bootstrap object from exactly this reference fit. Returns a default pointwise percentile summary. Use \code{cda_bootstrap_importance} and \code{cda_bootstrap_intervals} for settings and replicate-level diagnostics.}
  \item{tol}{Relative tolerance.}
  \item{coalition_criterion}{Value function for exact coalition attribution.}
  \item{max_exact}{Maximum number of variables for exact enumeration.}
}
\description{Integrated point attribution table.}
\details{Does not pool incomparable estimates. Singh includes both signed conservation and absolute-sum normalization, with distinct metric identifiers. Total DRC follows the confirmed original definition with explicit scatter metrics; weighted parallel DRC is a separate extension. Explicitly requesting centroid methods for term fits errors. Without bootstrap, missing bootstrap fields are NA, not zero. With bootstrap, intervals are withheld for insufficient or unidentifiable replications.}
\value{Long data frame with common fields, ranks, metric IDs, units and scope. Pair dictionary in attributes when requested.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_importance-01: Default multimethod table
head(cda_importance(f))

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_importance-02: Singh and loss for ridge
head(cda_importance(r,c("singh","loss")))

m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_importance-03: Generalized effect table
head(cda_importance(cda_term(m,"Species",reference=FALSE)))
}
