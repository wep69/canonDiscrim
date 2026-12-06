\name{cda_agri_temporal}
\alias{cda_agri_temporal}
\title{Irregular occasions with estimated continuous-time correlation}
\usage{cda_agri_temporal(y, X, contrast, unit, time, random_intercept = TRUE,
  kernels = list(), range_bounds = NULL, tol = 1e-10, maxit = 300L,
  starts = 3L)}
\arguments{
\item{y}{Finite numeric response matrix, 2-4 responses and at most 400 scalar observations. Rows are observed occasions, not imputed profiles.}
\item{X}{Full-rank finite numeric fixed-effect design matrix with unique column names. Include an intercept explicitly if needed.}
\item{contrast}{Independent named contrast rows or named vector with coefficient names matching X; null retains at least one design column.}
\item{kernels}{Named list of up to three nonzero positive-semidefinite row covariance kernels matching observation order (including optional automatic unit intercept).}
\item{tol}{Relative numerical tolerance.}
\item{maxit}{Maximum optimizer iterations (1-10000).}
\item{starts}{Number of deterministic optimization starts (1-3).}
\item{unit}{Independent profile identifiers (unique within-unit times required).}
\item{time}{Finite numeric evaluation times in explicitly chosen units.}
\item{random_intercept}{Include an independent unit-level random intercept.}
\item{range_bounds}{Two positive increasing bounds for the exponential correlation range, in time units. NULL uses observed within-unit positive lags.}
}
\description{Irregular occasions with estimated continuous-time correlation.}
\details{Gaussian model with column-major vectorization and covariance equal to a sum of Kronecker products. Each supplied row kernel has a separate unrestricted positive-definite response covariance approximating positive-semidefinite boundary solutions. The residual kernel is identity. REML uses orthonormal error contrasts, bounded Cholesky parameters, and response/kernel scaling. Convergence does not establish global optimality; inspect starts, component eigenvalues and boundary flags. Independent random intercept and slope kernels, nested or crossed terms are possible; arbitrary correlated coefficient blocks are not implemented. Dense small-problem reference implementation, no sparse solver, no general missing response cells. The temporal kernel is exp(-absolute time difference/range) within units and zero between them. Independent nugget and optional intercept. At least two distinct positive lags and locally independent projected kernel derivatives required. Unequal occasions are supported as absent rows; missing entire occasions must be ignorable conditional on the model. Missing individual response cells are rejected.}
\value{A cda_agri_covfit with estimated range and complete marginal covariance.}
\examples{
set.seed(73)
u <- rep(1:12, each=3); tt <- rep(c(0,1,4),12)
X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
  matrix(rnorm(24),12,2)[u,]
L <- c(intercept=0,treatment=1,time=0)
keep <- seq_len(nrow(Y)) != 3
\dontrun{
# Case cda_agri_temporal-01: Missing occasion
f <- cda_agri_temporal(Y[keep,],X[keep,],L,u[keep],tt[keep],FALSE)
f$fit$range
# Case cda_agri_temporal-02: Bounded temporal range
cda_agri_temporal(Y,X,L,u,tt,FALSE,range_bounds=c(.1,10))$fit$components
# Case cda_agri_temporal-03: Additional intercept component
cda_agri_temporal(Y,X,L,u,tt,TRUE)$fit$wald
}
}
