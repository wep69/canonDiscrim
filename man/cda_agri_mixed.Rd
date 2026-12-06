\name{cda_agri_mixed}
\alias{cda_agri_mixed}
\title{Multivariate separable random-intercept model with REML or fixed variance ratio}
\usage{cda_agri_mixed(y, X, contrast, cluster, variance_ratio = NULL, upper = 1e4, tol = 1e-10)}
\arguments{
\item{y}{Finite numeric response matrix (rows are observations).}
\item{X}{Full-rank numeric fixed-effect design matrix, with explicit intercept if desired.}
\item{contrast}{Independent named contrast rows of fixed coefficients (columns named as X).}
\item{cluster}{Independent cluster identifiers, one per observation.}
\item{variance_ratio}{Known nonnegative random-intercept/residual covariance ratio; NULL estimates a common ratio by profile REML.}
\item{upper}{Upper bound for REML ratio search.}
\item{tol}{Numerical tolerance.}
}
\description{Multivariate separable random-intercept model with REML or fixed variance ratio.}
\details{Random intercept covariance is rho times the common residual response covariance, not an unrestricted multivariate random-effect covariance. Conditional exact null simulation is available only for a truly known ratio. Estimated ratios require the refitted parametric null bootstrap. No random slopes or nested/crossed random effects, heterogeneous residual covariance, or automatic missing-data handling.}
\value{cda_agri_strata object with one fixed-effect hypothesis and covariance diagnostics.}
\examples{
set.seed(708)
cl <- rep(1:16,each=3); X <- cbind(intercept=1,treatment=rep(rep(0:1,each=8),each=3))
Y <- cbind(y=X[,2]+rnorm(48),v=2*X[,2]+rnorm(48)) + matrix(rnorm(32),16,2)[cl,]
L <- c(intercept=0,treatment=1)
# Case cda_agri_mixed-01: Fixed variance ratio
m <- cda_agri_mixed(Y,X,L,cl,variance_ratio=.5)
m$variance_components
# Case cda_agri_mixed-02: Zero variance ratio
cda_agri_mixed(Y,X,L,cl,variance_ratio=0)$effects$contrast$H
# Case cda_agri_mixed-03: Estimated variance ratio
cda_agri_mixed(Y,X,L,cl)$variance_components
}
