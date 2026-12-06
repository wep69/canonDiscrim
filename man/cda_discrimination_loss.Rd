\name{cda_discrimination_loss}
\alias{cda_discrimination_loss}
\title{Fixed-geometry variable deletion criteria}
\usage{
cda_discrimination_loss(fit, metric = c("fitted", "observed"), tol = 1e-10)
}
\arguments{
  \item{fit}{Native one-way or term H/E fit.}
  \item{metric}{Observed or fitted matrices.}
  \item{tol}{Relative tolerance.}
}
\description{Fixed-geometry variable deletion criteria.}
\details{Uses the complete spectrum for each principal submatrix, not only retained axes. The empty subset has value zero. Wilks loss uses negative log Lambda; other losses use Pillai, Hotelling-Lawley and Roy. Fixed regularization is not retuning. No p-values or predictive validation.}
\value{Long table of full, reduced and loss values, partial Wilks ratios and ranks.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
# Case cda_discrimination_loss-01: Full value despite truncation
head(cda_discrimination_loss(f))

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_discrimination_loss-02: Fixed regularized metric
head(cda_discrimination_loss(r))

m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_discrimination_loss-03: Conditional hypothesis
cda_discrimination_loss(cda_term(m,"Species",reference=FALSE))
}
