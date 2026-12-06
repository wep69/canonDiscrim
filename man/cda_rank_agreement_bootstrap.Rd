\name{cda_rank_agreement_bootstrap}
\alias{cda_rank_agreement_bootstrap}
\title{Paired bootstrap rank agreement}
\usage{cda_rank_agreement_bootstrap(x, column_a, column_b,
  method=c("spearman","kendall"), level=.95, min_valid=100L, min_fraction=.8)}
\arguments{
\item{x}{Output of cda_bootstrap_importance.}
\item{column_a}{First estimand column ID from cda_rank_stability.}
\item{column_b}{Second estimand column ID.}
\item{method}{Spearman or Kendall correlation.}
\item{min_valid}{Minimum number of jointly usable replicates (at least two).}
\item{min_fraction}{Minimum usable fraction of all attempts.}
\item{level}{Nominal quantile level in (0,1).}
}
\description{Compares rank vectors on the same usable bootstrap draw.}
\details{All variables must be present in both estimands. Constant rankings are undefined. Quantiles are descriptive. Agreement is not independent corroboration, especially for algebraically equivalent measures.}
\value{List with summary, paired draws, column dictionary and metadata.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=20,seed=12)
a <- cda_bootstrap_importance(b,c("loss","shapley"))
# Case cda_rank_agreement_bootstrap-01: Paired Spearman agreement
cda_rank_agreement_bootstrap(a,1,2,min_valid=10)
# Case cda_rank_agreement_bootstrap-02: Paired Kendall agreement
cda_rank_agreement_bootstrap(a,1,2,method="kendall",min_valid=10)
# Case cda_rank_agreement_bootstrap-03: Self-agreement control
cda_rank_agreement_bootstrap(a,1,1,min_valid=10,level=.8)
}
