\name{cda_spectral}
\alias{cda_spectral}
\title{Full fitted canonical spectrum and numerical diagnostics}
\usage{cda_spectral(fit)}
\arguments{\item{fit}{A one-way or native term/contrast CDA fit with full fitted spectrum.}}
\value{List containing the full numerical spectrum, rank, retained share, eigen residual, normalization error and conditioning.}
\description{Proportions use all numerically positive roots, not just retained axes. Relative gaps diagnose near ties, not significance. Sparse or legacy fits without a stored spectrum require a compatible refit.}
\examples{
f <- cda(y = iris[, 1:4], group = iris$Species)
# Case cda_spectral-01: Full retained spectrum
cda_spectral(f)$table
t <- cda(y = iris[, 1:4], group = iris$Species, n_dims = 1)
# Case cda_spectral-02: Truncated spectrum
cda_spectral(t)$retained_share
r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge", lambda = .2)
# Case cda_spectral-03: Regularized normalization
cda_spectral(r)$normalization_error
}
