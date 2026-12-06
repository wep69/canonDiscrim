\name{cda_agri_covariance_cda}
\alias{cda_agri_covariance_cda}
\title{Descriptive canonical geometry of a covariance-component contrast}
\usage{cda_agri_covariance_cda(x, n_dims = NULL)}
\arguments{
\item{x}{A cda_agri_covfit.}
\item{n_dims}{Maximum retained canonical dimensions.}
}
\description{Descriptive canonical geometry of a covariance-component contrast.}
\details{Constructs H from estimated contrast means and the inverse reference design contrast Gram matrix; E is residual degrees of freedom times the independent nugget covariance. The resulting descriptive generalized eigenproblem is invariant to nonsingular fixed-design and contrast recoding. This is not an inferential SSCP decomposition, not a Wald decomposition, and is not the unique possible descriptive geometry. Global T is raw scatter, not selected H+E. Do not apply classical MANOVA or group-centroid inference.}
\value{A term-compatible descriptive CDA object, with explicit geometry provenance.}
\examples{
set.seed(73)
u <- rep(1:12, each=3); tt <- rep(c(-1,0,1),12)
X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
  matrix(rnorm(24),12,2)[u,]
L <- c(intercept=0,treatment=1,time=0)
\dontrun{
f <- cda_agri_covariance(Y,X,L)
# Case cda_agri_covariance_cda-01: Residual-only descriptive geometry
cda_drc(cda_agri_covariance_cda(f))
m <- cda_agri_covariance(Y,X,L,list(intercept=outer(u,u,"==")*1))
# Case cda_agri_covariance_cda-02: Intercept model Shapley
cda_importance(cda_agri_covariance_cda(m),methods="shapley")
r <- cda_agri_temporal(Y,X,L,u,tt,FALSE)
# Case cda_agri_covariance_cda-03: Temporal geometry
cda_sscp(cda_agri_covariance_cda(r))$geometry
}
}
