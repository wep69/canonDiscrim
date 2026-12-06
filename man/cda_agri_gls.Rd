\name{cda_agri_gls}
\alias{cda_agri_gls}
\title{Multivariate GLS with a known observation covariance shape}
\usage{cda_agri_gls(y, X, contrast, V, tol = 1e-10)}
\arguments{
\item{y}{Numeric response matrix.}
\item{X}{Full-rank fixed-design matrix with named columns.}
\item{contrast}{Named independent contrast rows of fixed coefficients.}
\item{V}{Known symmetric positive-definite observation covariance shape; covariance of vectorized responses is Sigma x V.}
\item{tol}{Numerical tolerance.}
}
\description{Multivariate GLS with a known observation covariance shape.}
\details{Allows unbalanced designs and known AR(1), block, nested or crossed covariance shapes through a supplied V. V must be known independently of the analyzed responses; plug-in estimation is not covered by the exact null. No covariance-parameter estimation or nonseparable model is performed here.}
\value{cda_agri_strata object with one GLS hypothesis.}
\examples{
set.seed(708)
cl <- rep(1:16,each=3); X <- cbind(intercept=1,treatment=rep(rep(0:1,each=8),each=3))
Y <- cbind(y=X[,2]+rnorm(48),v=2*X[,2]+rnorm(48)) + matrix(rnorm(32),16,2)[cl,]
L <- c(intercept=0,treatment=1)
V <- diag(48)+.5*outer(cl,cl,"==")
# Case cda_agri_gls-01: Known clustered covariance
g <- cda_agri_gls(Y,X,L,V)
cda_agri_stratum_test(g,"contrast")
# Case cda_agri_gls-02: Independent covariance
cda_agri_gls(Y,X,L,diag(48))$effects$contrast$E
# Case cda_agri_gls-03: Known autoregressive covariance
cda_agri_gls(Y,X,L,toeplitz(.4^(0:47)))$effects$contrast$H
}
