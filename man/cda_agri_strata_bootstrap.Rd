\name{cda_agri_strata_bootstrap}
\alias{cda_agri_strata_bootstrap}
\title{Design-preserving bootstrap for split plots and repeated profiles}
\usage{cda_agri_strata_bootstrap(x, effect, B = 999L, seed = NULL,
  statistic = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"), resample_blocks = FALSE)}
\arguments{
\item{x}{Split-plot, split-split-plot or repeated-profile cda_agri_strata object.}
\item{effect}{Selected effect ID.}
\item{B}{Number of attempts.}
\item{seed}{Optional integer seed.}
\item{statistic}{Discriminant criterion.}
\item{resample_blocks}{Confirm that complete blocks are independent sampling units from a target block population; required for a block bootstrap.}
}
\description{Design-preserving bootstrap for split plots and repeated profiles.}
\details{Resamples independent whole profiles stratified by between treatment in CRD, or entire blocks in RCBD. No observation-level resampling. Block bootstrap targets a population of blocks, not inference conditional on fixed blocks. No automatic axis-wise intervals or significance tests. Failures are retained.}
\value{Descriptive bootstrap draws, complete sampling indices and failure ledger.}
\examples{
set.seed(707)
d <- expand.grid(A=letters[1:3], B=1:3, block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_strata_bootstrap-01: Whole-plot block bootstrap
cda_agri_strata_bootstrap(s,"A",B=9,seed=1,resample_blocks=TRUE)$ledger
# Case cda_agri_strata_bootstrap-02: Subplot block bootstrap
cda_agri_strata_bootstrap(s,"B",B=9,seed=2,resample_blocks=TRUE)$draws
r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_strata_bootstrap-03: Repeated complete profiles
cda_agri_strata_bootstrap(r,"time",B=9,seed=3,resample_blocks=TRUE)$ledger
}
