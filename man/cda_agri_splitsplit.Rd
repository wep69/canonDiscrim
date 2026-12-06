\name{cda_agri_splitsplit}
\alias{cda_agri_splitsplit}
\title{Balanced split-split-plot hypotheses with three error strata}
\usage{cda_agri_splitsplit(data, responses, whole, sub, subsub, unit, subunit,
  block = NULL, tol = 1e-10)}
\arguments{
\item{data}{Complete long-format data, one row per sub-subplot.}
\item{responses}{At least two numeric response column names.}
\item{whole,sub,subsub}{Treatment columns at the three randomization levels.}
\item{unit,subunit}{Globally unique whole-plot and subplot identifiers.}
\item{block}{Optional complete block factor.}
\item{tol}{Numerical tolerance.}
}
\description{Balanced split-split-plot hypotheses with three error strata.}
\details{Complete balanced profiles at both nested levels; additive fixed blocks,
independent Gaussian whole-plot and subplot random intercepts, and common independent
Gaussian sub-subplot errors. No systematic block-by-B or block-by-C effects. Covariance
moments can be indefinite; these are not constrained REML estimates.}
\value{A cda_agri_strata object with seven effects, three error strata and covariance moments.}
\examples{
set.seed(709)
d <- expand.grid(A=1:2,B=1:2,C=1:3,block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$subunit <- interaction(d$unit,d$B,drop=TRUE)
d$y <- d$A+d$B+d$C+rnorm(nrow(d)); d$v <- d$A*d$C+rnorm(nrow(d))
d$w <- d$C+rnorm(nrow(d))

# Case cda_agri_splitsplit-01: Three strata with fixed blocks
s <- cda_agri_splitsplit(d,c("y","v"),"A","B","C","unit","subunit","block")
vapply(s$effects,function(e)e$df,numeric(1))

# Case cda_agri_splitsplit-02: Completely randomized whole plots
cda_agri_splitsplit(d,c("y","v"),"A","B","C","unit","subunit")$variance_components

# Case cda_agri_splitsplit-03: Three response variables; sub-subplot interaction
s3 <- cda_agri_splitsplit(d,c("y","v","w"),"A","B","C","unit","subunit","block")
cda_agri_stratum_test(s3,"B:C")
}
