\name{cda_agri_covariance}
\alias{cda_agri_covariance}
\title{Nonseparable Gaussian covariance-component model}
\usage{cda_agri_covariance(y, X, contrast, kernels = list(), tol = 1e-10,
  maxit = 300L, starts = 3L)}
\arguments{
\item{y}{Finite numeric response matrix, 2-4 responses and at most 400 scalar observations. Rows are observed occasions, not imputed profiles.}
\item{X}{Full-rank finite numeric fixed-effect design matrix with unique column names. Include an intercept explicitly if needed.}
\item{contrast}{Independent named contrast rows or named vector with coefficient names matching X; null retains at least one design column.}
\item{kernels}{Named list of up to three nonzero positive-semidefinite row covariance kernels matching observation order (including optional automatic unit intercept).}
\item{tol}{Relative numerical tolerance.}
\item{maxit}{Maximum optimizer iterations (1-10000).}
\item{starts}{Number of deterministic optimization starts (1-3).}
}
\description{Nonseparable Gaussian covariance-component model.}
\details{Gaussian model with column-major vectorization and covariance equal to a sum of Kronecker products. Each supplied row kernel has a separate unrestricted positive-definite response covariance approximating positive-semidefinite boundary solutions. The residual kernel is identity. REML uses orthonormal error contrasts, bounded Cholesky parameters, and response/kernel scaling. Convergence does not establish global optimality; inspect starts, component eigenvalues and boundary flags. Independent random intercept and slope kernels, nested or crossed terms are possible; arbitrary correlated coefficient blocks are not implemented. Dense small-problem reference implementation, no sparse solver, no general missing response cells.}
\value{A cda_agri_covfit with estimated coefficients, full coefficient and contrast covariance, components, marginal covariance, REML diagnostics and plug-in Wald statistic.}
\examples{
set.seed(73)
u <- rep(1:12, each=3); tt <- rep(c(-1,0,1),12)
X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
  matrix(rnorm(24),12,2)[u,]
L <- c(intercept=0,treatment=1,time=0)
# Independent random intercept and random slope components
K <- outer(u,u,"==")*1
\dontrun{
# Case cda_agri_covariance-01: Independent intercept and slope kernels
f <- cda_agri_covariance(Y,X,L,list(intercept=K,slope=K*outer(tt,tt)))
f$fit$components
# Residual-only model
# Case cda_agri_covariance-02: Residual-only model
cda_agri_covariance(Y,X,L)$fit$coef
# A single random intercept kernel
# Case cda_agri_covariance-03: Random intercept kernel
cda_agri_covariance(Y,X,L,list(intercept=K))$fit$cov_contrast
}
}
