\name{cda_agri_bootstrap_importance}
\alias{cda_agri_bootstrap_importance}
\title{Aligned attribution and pointwise intervals for complex designs}
\usage{cda_agri_bootstrap_importance(bootstrap,
  methods = c("coefficients", "structure", "potency", "drc", "loss"),
  level = .95, interval = c("percentile", "basic", "normal"),
  min_valid = 100L, min_fraction = .8, min_tail = 5L, ...)}
\arguments{
\item{bootstrap}{Object returned by cda_agri_bootstrap.}
\item{methods}{Applicable attribution families; Singh and Mahalanobis centroid families are excluded.}
\item{level}{Pointwise confidence level.}
\item{interval}{Percentile, basic, or normal with bias correction.}
\item{min_valid}{Minimum number of usable replicates.}
\item{min_fraction}{Minimum fraction of usable replicates.}
\item{min_tail}{Minimum expected draws in each tail.}
\item{...}{Arguments to cda_bootstrap_importance, including alignment thresholds and coalition criterion.}
}
\description{Aligned attribution and pointwise intervals for complex designs.}
\details{Reuses fixed-reference metric matching and sign correction; near ties and rejected axes remain missing. Subspace diagnostics and rank ledger are retained. Recomputes each estimand using the same selected geometry. Pointwise intervals conditional on usable draws; no BCa, simultaneous coverage or formal false-discovery control. An independent rank-one block-resampling pilot in phase 07D.5 found percentile DRC coverage below nominal 95 percent (87 and 89 percent at 8 and 20 blocks, respectively); further calibration is required. For nonseparable models, attribution refers only to the explicit descriptive geometry.}
\value{List of aligned cda_bootstrap_importance object, interval table, scheme and geometry label.}
\examples{
set.seed(74)
d <- expand.grid(A=letters[1:3],B=1:2,block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+rnorm(nrow(d))
d$v <- d$B+rnorm(nrow(d))
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
b <- cda_agri_bootstrap(s,"A",B=9,seed=7,resample_blocks=TRUE)
# Case cda_agri_bootstrap_importance-01: DRC default validity gate
a <- cda_agri_bootstrap_importance(b,methods="drc")
a$intervals
# Case cda_agri_bootstrap_importance-02: Loss illustrative intervals
cda_agri_bootstrap_importance(b,methods="loss",level=.8,min_valid=3,min_tail=1)$intervals
# Case cda_agri_bootstrap_importance-03: Shapley ledger
cda_agri_bootstrap_importance(b,methods="shapley",min_valid=3,min_tail=1,level=.8)$importance$method_log
}
