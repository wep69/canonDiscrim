\name{cda_agri_splitplot}
\alias{cda_agri_splitplot}
\title{Balanced split-plot hypotheses with two error strata}
\usage{cda_agri_splitplot(data, responses, whole, sub, unit, block = NULL, tol = 1e-10)}
\arguments{
\item{data}{Complete long-format data.}
\item{responses}{Numeric response names (at least two).}
\item{whole,sub}{Whole-plot and subplot treatment column names.}
\item{unit}{Globally unique whole-plot ID column.}
\item{block}{Optional complete block column; NULL for CRD whole plots.}
\item{tol}{Numerical tolerance.}
}
\description{Balanced split-plot hypotheses with two error strata.}
\details{Balanced whole-plot replication required. Independent whole plots conditional on additive blocks; Gaussian random intercepts and independent homoscedastic subplot errors with arbitrary common response covariance. No block-by-subplot systematic effects. Subplot error pools all block interactions. Split-plot A uses sqrt(b) times whole-plot means. Random effects covariance moments are unconstrained and may be indefinite; never silently truncated.}
\value{cda_agri_strata with A, B, A:B H/E matrices and degrees of freedom.}
\examples{
set.seed(707)
d <- expand.grid(A=letters[1:3],B=1:3,block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
d$w <- d$B+rnorm(nrow(d))

# Case cda_agri_splitplot-01: Two error strata in randomized complete blocks
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
s$effects$A$df

# Case cda_agri_splitplot-02: Completely randomized whole plots
cda_agri_splitplot(d,c("y","v"),"A","B","unit")$variance_components

# Case cda_agri_splitplot-03: Three correlated responses in the blocked design
cda_agri_splitplot(d,c("y","v","w"),"A","B","unit","block")$effects$B$E
}
