\name{cda_bootstrap_intervals}
\alias{cda_bootstrap_intervals}
\title{Pointwise bootstrap attribution intervals}
\usage{cda_bootstrap_intervals(x, level=.95,
  method=c("percentile","basic","normal"), min_valid=100L,
  min_fraction=.8, min_tail=5L)}
\arguments{
\item{x}{Output of \code{cda_bootstrap_importance}.}
\item{level}{Confidence level in (0,1).}
\item{method}{Percentile (type 7 quantiles), basic or bias-corrected normal approximation.}
\item{min_valid}{Minimum usable replications, at least two.}
\item{min_fraction}{Minimum proportion of all attempted replications that must be usable.}
\item{min_tail}{Minimum expected number of usable draws in each nominal tail, for all methods.}
}
\description{Reports point estimates, bootstrap means, medians, standard errors, bias, sign frequencies and pointwise intervals.}
\details{Intervals are not simultaneous or BCa. Failed and unidentifiable draws are not replaced or imputed; inference is conditional on usable draws and can be biased by missingness. Counts and status remain explicit. Bounds are not clipped. Sign frequencies are not p-values. Default 95 percent intervals require at least 200 valid replications (up to floating-point rounding). Small demonstration settings are not adequate for inference. Coverage requires design-specific empirical validation.}
\value{Long reference table with bootstrap statistics, counts, interval status and endpoints.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
a <- cda_bootstrap_importance(cda_bootstrap(f,R=20,seed=7),"loss")
# Case cda_bootstrap_intervals-01: Withheld at default minimum
head(cda_bootstrap_intervals(a)) # intervals withheld by default
# Case cda_bootstrap_intervals-02: Illustrative percentile interval
head(cda_bootstrap_intervals(a,level=.8,min_valid=10,min_tail=1))
# Case cda_bootstrap_intervals-03: Illustrative basic interval
head(cda_bootstrap_intervals(a,level=.8,method="basic",min_valid=10,min_tail=1))
}
