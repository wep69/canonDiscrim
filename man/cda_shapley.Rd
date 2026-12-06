\name{cda_shapley}
\alias{cda_shapley}
\title{Shapley attribution of fixed H/E discrimination}
\usage{
cda_shapley(fit, criterion = c("pillai", "log_wilks", "hotelling_lawley", "roy"),
  metric = c("fitted", "observed"), algorithm = c("exact", "mc"),
  n_perm = 1999L, seed = NULL, max_exact = 12L, tol = 1e-10)
}
\arguments{
\item{fit}{Native classical, ridge, shrinkage or term H/E fit.}
\item{criterion}{Pillai trace, negative log Wilks lambda, Hotelling-Lawley trace or Roy maximum root.}
\item{metric}{Fitted or observed H/E geometry.}
\item{algorithm}{Exact subset enumeration or independent uniform permutations.}
\item{n_perm}{Number of permutations, at least two.}
\item{seed}{Optional nonnegative integer; explicit seed restores caller RNG state. NULL consumes caller RNG.}
\item{max_exact}{Exact enumeration limit, at most 16 variables. Default 12.}
\item{tol}{Relative conditioning tolerance.}
}
\description{Average marginal contribution to a specified discriminant value function across variable inclusion orders.}
\details{All subsets use fixed principal submatrices, without reselecting regularization. The empty set has value zero. The exact algorithm averages the conditional contributions across subset sizes. Monte Carlo uses independent uniform permutations and online variances; its normal approximation limits quantify only simulation error, not sampling uncertainty. Singular or numerically invalid metrics error rather than silently using a generalized inverse. The full spectrum is used, regardless of retained canonical axes. Tiny numerical negatives are retained to preserve additivity. These are descriptive, not causal or predictive importances. Computational cost of exact enumeration is exponential.}
\value{Data frame with estimates, fractions (undefined if full value is zero), ranks, full criterion, efficiency residual, Monte Carlo standard errors and limits (NA for exact), algorithm and evaluation counts. Exact conditional matrix is attached as an attribute. Evaluation count includes the two endpoints and repeated uncached evaluations.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_shapley-01: Exact default criterion
cda_shapley(f)

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_shapley-02: Monte Carlo log-Wilks for ridge
cda_shapley(r,"log_wilks",algorithm="mc",n_perm=200,seed=10)

m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_shapley-03: Roy for adjusted hypothesis
cda_shapley(cda_term(m,"Species",reference=FALSE),"roy")
}
