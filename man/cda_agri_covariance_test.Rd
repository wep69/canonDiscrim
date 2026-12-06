\name{cda_agri_covariance_test}
\alias{cda_agri_covariance_test}
\title{Refitted null parametric bootstrap of the nonseparable Wald statistic}
\usage{cda_agri_covariance_test(x, B = 199L, seed = NULL)}
\arguments{
\item{x}{A cda_agri_covfit.}
\item{B}{Number of null refit attempts (maximum 4999).}
\item{seed}{Optional integer seed; caller state restored when supplied.}
}
\description{Refitted null parametric bootstrap of the nonseparable Wald statistic.}
\details{Fits the restricted null design and simulates Gaussian observations at its estimated covariance. Every simulated data set refits the full model. This is not a REML likelihood ratio or a classical MANOVA test. P-value withheld if any refit fails; worst-case completion bounds reported. Boundary fits are retained and flagged. Asymptotic chi-square p-value is uncalibrated.}
\value{Observed Wald statistic, null fit, Monte Carlo p-value and failure bounds, ledger and assumptions.}
\examples{
set.seed(73)
u <- rep(1:12, each=3); tt <- rep(c(-1,0,1),12)
X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
  matrix(rnorm(24),12,2)[u,]
L <- c(intercept=0,treatment=1,time=0)
\dontrun{
f <- cda_agri_covariance(Y,X,L)
# Case cda_agri_covariance_test-01: Residual-only null refits
cda_agri_covariance_test(f,B=9,seed=1)$ledger
m <- cda_agri_covariance(Y,X,L,list(intercept=outer(u,u,"==")*1))
# Case cda_agri_covariance_test-02: Random intercept null refits
cda_agri_covariance_test(m,B=19,seed=2)$p_bounds
r <- cda_agri_temporal(Y,X,L,u,tt,FALSE)
# Case cda_agri_covariance_test-03: Temporal null refits
cda_agri_covariance_test(r,B=9,seed=3)$p_value
}
}
