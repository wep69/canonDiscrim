\name{cda_sscp}
\alias{cda_sscp}
\title{Extract observed and fitted SSCP matrices}
\usage{cda_sscp(fit)}
\arguments{\item{fit}{A one-way \code{cda_fit} or native \code{cda_term_fit} object.}}
\description{Separates weighted empirical hypothesis, error and total scatter from the geometry used by the estimator.}
\details{The observed total matrix is computed directly from globally centered observations. Geometry-specific H and E are unavailable for sparse directions. Resistant scatter is not empirical SSCP; pre-ridge scatter is available only when retained by the fit. Degrees of freedom are nominal divisors and do not authorize inference. Native term fits store selected H, full-model H_model, E, global T and effect-specific T_effect.}
\value{A list with schema version, method, observed and geometry matrices, nominal divisors, group masses, weight indicators and provenance notes.}
\examples{
f <- cda(y = iris[, 1:4], group = iris$Species, method = "classical")
# Case cda_sscp-01: Observed scatter
cda_sscp(f)$observed$H

r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge", lambda = .2)
# Case cda_sscp-02: Fitted ridge scatter
cda_sscp(r)$geometry$E

w <- cda(y = iris[, 1:4], group = iris$Species, frequency = rep(2, nrow(iris)))
# Case cda_sscp-03: Compressed frequencies
cda_sscp(w)$observed$group_mass
}
