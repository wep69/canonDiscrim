\name{cda_matrix_diagnostics}
\alias{cda_matrix_diagnostics}
\title{Diagnose observed and fitted SSCP matrices}
\usage{cda_matrix_diagnostics(fit, tol = 1e-10)}
\arguments{
\item{fit}{A one-way or native term/contrast CDA fit.}
\item{tol}{Relative spectral and symmetry tolerance in (0, 1).}
}
\description{Computes matrix rank, symmetry, definiteness, eigenvalue cutoff, condition number, independent SSCP closure and the hypothesis rank bound. Term fits check global closure against H_model rather than selected H.}
\details{The tolerance is relative to each matrix scale. Condition numbers are infinite for matrices that are not numerically positive definite. Matrix entries retain their original units. No inferential test or automatic estimator selection is supplied by this accessor.}
\value{A list with matrix-level diagnostics, relative closure error, closure flag, hypothesis rank bound and flag, tolerance, and geometry provenance.}
\examples{
f <- cda(y = iris[, 1:4], group = iris$Species)
# Case cda_matrix_diagnostics-01: Classical matrix diagnostics
cda_matrix_diagnostics(f)$matrices

r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge", lambda = .2)
# Case cda_matrix_diagnostics-02: Ridge closure
cda_matrix_diagnostics(r)$closure_error

s <- cda(y = cbind(iris[, 1:4], duplicate = iris$Petal.Length),
         group = iris$Species, method = "ridge", lambda = .2)
# Case cda_matrix_diagnostics-03: Exact collinearity with ridge
cda_matrix_diagnostics(s)$matrices
}
