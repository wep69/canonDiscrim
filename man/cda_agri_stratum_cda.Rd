\name{cda_agri_stratum_cda}
\alias{cda_agri_stratum_cda}
\title{Canonical description of a selected experimental error stratum}
\usage{cda_agri_stratum_cda(x, effect, n_dims = NULL)}
\arguments{
\item{x}{cda_agri_strata object.}
\item{effect}{Exact effect ID from names(x$effects).}
\item{n_dims}{Maximum retained dimensions.}
}
\description{Canonical description of a selected experimental error stratum.}
\details{The H/E geometry is effect-specific. Global T is the raw descriptive scatter of the stored observations (sqrt(b)-scaled whole-unit means, subplot observations, transformed response profiles or raw mixed-model responses). It is not H+E. No adjusted centroids, row-wise bootstrap, or classical one-way root tests.}
\value{Native term-compatible CDA fit; use cda_agri_stratum_test for inference.}
\examples{
set.seed(707)
d <- expand.grid(A=letters[1:3], B=1:3, block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_stratum_cda-01: Whole-plot DRC
cda_drc(cda_agri_stratum_cda(s,"A"))
# Case cda_agri_stratum_cda-02: Subplot residual matrix
cda_sscp(cda_agri_stratum_cda(s,"B"))$observed$E
r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_stratum_cda-03: Repeated time contrast
cda_importance(cda_agri_stratum_cda(r,"time"),"drc")
}
