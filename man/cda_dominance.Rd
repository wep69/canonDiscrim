\name{cda_dominance}
\alias{cda_dominance}
\title{Discriminant dominance across fixed H/E subsets}
\usage{
cda_dominance(fit, criterion = c("pillai", "log_wilks", "hotelling_lawley", "roy"),
  metric = c("fitted", "observed"), max_exact = 12L, tol = 1e-10,
  dominance_tol = 1e-9)
}
\arguments{
\item{fit}{Native H/E fit.}
\item{criterion}{Discriminant coalition value.}
\item{metric}{Fitted or observed H/E geometry.}
\item{max_exact}{Exact enumeration limit, at most 16 variables.}
\item{tol}{Relative conditioning tolerance.}
\item{dominance_tol}{Nonnegative comparison tolerance relative to full criterion magnitude.}
}
\description{Complete, conditional and general dominance for the discriminant coalition game.}
\details{Complete dominance compares paired marginal gains on every subset excluding both variables. Conditional dominance compares mean gains at each subset size. General dominance compares the mean of these conditional gains, equal to exact Shapley for the same game. Strict comparisons require every difference to exceed the tolerance; all differences within tolerance are ties, other cases are undetermined. No significance tests are implied. This adapts Azen and Budescu (2003), doi:10.1037/1082-989X.8.2.129, to fixed H/E criteria; it is not a claim of methodological novelty or of external validation.}
\value{List containing general attribution, conditional long table, pairwise dominance classifications, comparison tolerance and geometry policy.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_dominance-01: Pairwise complete dominance
cda_dominance(f)$pairs

r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_dominance-02: Conditional log-Wilks dominance
cda_dominance(r,"log_wilks")$conditional

m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_dominance-03: General dominance for adjusted Roy
cda_dominance(cda_term(m,"Species",reference=FALSE),"roy")$general
}
