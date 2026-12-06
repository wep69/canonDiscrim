\name{cda_highdim}
\alias{cda_highdim}
\title{Low-rank regularized canonical discriminant directions}
\usage{cda_highdim(y,group,lambda=.1,scale=TRUE,screen=NULL,n_dims=NULL,tol=1e-10)}
\arguments{
\item{y}{Finite numeric matrix or data frame with unique variable names.}
\item{group}{Complete grouping vector.}
\item{lambda}{Strictly positive convex ridge intensity, at most one.}
\item{scale}{Standardize by total sample SD before fitting (TRUE) or retain original units.}
\item{screen}{Optional integer count of variables retained by marginal between/total scatter ratio; NULL retains all nonconstant variables.}
\item{n_dims}{Maximum positive dimensions to retain.}
\item{tol}{Relative root tolerance.}
}
\description{Low-rank regularized canonical discriminant directions.}
\details{Exact ridge on the retained, optionally standardized feature space. Uses thin residual SVD and a group-sized eigenproblem, not a p-by-p covariance. Screening is a supervised marginal heuristic, not sparse optimal scoring; all preprocessing must be refitted within training folds. No classical inference or bootstrap is implied.}
\value{cda_highdim_fit with original-unit coefficients, scores, centroids, selected variables and metric diagnostics. Not a cda_fit.}
\examples{
# Case cda_highdim-01: Fixed ridge
f <- cda_highdim(iris[,1:4],iris$Species,lambda=.2)
f$eigenvalues
# Case cda_highdim-02: Supervised screen
cda_highdim(iris[,1:4],iris$Species,screen=2)$selected
set.seed(3); z <- matrix(rnorm(30*120),30,120)
# Case cda_highdim-03: More features than observations
cda_highdim(z,rep(1:3,each=10),n_dims=2)$diagnostics
}
