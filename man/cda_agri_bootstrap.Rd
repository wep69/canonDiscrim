\name{cda_agri_bootstrap}
\alias{cda_agri_bootstrap}
\title{Full-model complex-design bootstrap for canonical attributions}
\usage{cda_agri_bootstrap(x, effect = "contrast", B = 199L, seed = NULL,
  n_dims = NULL, resample_blocks = FALSE)}
\arguments{
\item{x}{A supported cda_agri_strata or cda_agri_covfit object.}
\item{effect}{Exact effect identifier, or contrast for mixed/GLS/covariance models.}
\item{B}{Number of attempts, maximum 4999.}
\item{seed}{Optional reproducible seed.}
\item{n_dims}{Maximum retained dimensions in reference fit.}
\item{resample_blocks}{Explicit confirmation of independent sampled complete blocks, not fixed-block conditional inference.}
}
\description{Full-model complex-design bootstrap for canonical attributions.}
\details{Split and split-split plots and complete repeated profiles resample whole profiles stratified by between treatment, or complete sampled blocks. Mixed, GLS and nonseparable models simulate from the fitted full model and refit covariance when estimated. Never use null draws for estimation. Stores all attempts, retained axes and boundary flags. Reference geometry may be descriptive. No centroid-only bootstrap or coverage certification.}
\value{A cda_bootstrap compatible with alignment and attribution modules; complete refit ledger and sampling indices.}
\examples{
set.seed(74)
d <- expand.grid(A=letters[1:3],B=1:2,block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+rnorm(nrow(d))
d$v <- d$B+rnorm(nrow(d))
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_bootstrap-01: Whole-plot refits
b <- cda_agri_bootstrap(s,"A",B=5,seed=7,resample_blocks=TRUE)
b$replicate_log
# Case cda_agri_bootstrap-02: Subplot refits
cda_agri_bootstrap(s,"B",B=5,seed=9,resample_blocks=TRUE)$plan
r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_bootstrap-03: Complete repeated profiles
cda_agri_bootstrap(r,"time",B=5,seed=3,resample_blocks=TRUE)$replicate_log
}
