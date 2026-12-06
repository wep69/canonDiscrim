\name{cda_rank_stability}
\alias{cda_rank_stability}
\title{Bootstrap rank stability}
\usage{cda_rank_stability(x, top_k=1L, level=.95, min_valid=100L, min_fraction=.8)}
\arguments{
\item{x}{Output of cda_bootstrap_importance.}
\item{top_k}{Inclusive competition rank cutoff.}
\item{min_valid}{Minimum number of jointly usable replicates (at least two).}
\item{min_fraction}{Minimum usable fraction of all attempts.}
\item{level}{Nominal quantile level in (0,1).}
}
\description{Summarizes the resampling distribution of ranks for each complete estimand block.}
\details{Native method ranks are preserved. Ties at the cutoff are all included. Missing variables invalidate the whole draw for that block; counts use all attempted draws. Rank quantiles are descriptive, not population-rank confidence intervals.}
\value{List with long table, estimand column dictionary and metadata.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=20,seed=12)
a <- cda_bootstrap_importance(b,c("loss","shapley"))
# Case cda_rank_stability-01: Default validity gate
cda_rank_stability(a) # withheld at default minimum
# Case cda_rank_stability-02: Top-two frequency
cda_rank_stability(a,top_k=2,min_valid=10)
# Case cda_rank_stability-03: Top-four frequency and alternative level
cda_rank_stability(a,top_k=4,min_valid=10,level=.8)
}
