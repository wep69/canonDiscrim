\name{cda_agri_stratum_test}
\alias{cda_agri_stratum_test}
\title{Inference using the correct complex-design error stratum}
\usage{cda_agri_stratum_test(x, effect, method = c("classical", "gaussian", "randomization", "parametric"),
  statistic = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
  B = 999L, seed = NULL, randomized = FALSE)}
\arguments{
\item{x}{cda_agri_strata object.}
\item{effect}{Effect ID.}
\item{method}{Classical Pillai, covariance-free Gaussian null, split-plot randomization, or refitted parametric null bootstrap for a mixed model.}
\item{statistic}{Multivariate criterion.}
\item{B}{Number of draws.}
\item{seed}{Optional integer seed.}
\item{randomized}{Confirm actual two- or three-stage split-plot randomization.}
}
\description{Inference using the correct complex-design error stratum.}
\details{A randomization tests the sharp null of no A effect at any B; B randomization tests no B effect at any higher/lower treatment; C uses the analogous sharp null within subplots. Interaction-only randomization is not authorized. Time labels are never permuted. Mixed REML null bootstrap estimates ratio and response covariance under the restricted null and refits the full model for every draw; p-values are approximate, not exact. Failed draws stop rather than change the simulated null distribution.}
\value{Test, p-value, degrees of freedom, null draws and assumptions.}
\examples{
set.seed(707)
d <- expand.grid(A=letters[1:3], B=1:3, block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_stratum_test-01: Whole-plot classical test
cda_agri_stratum_test(s,"A")
# Case cda_agri_stratum_test-02: Subplot Gaussian Wilks
cda_agri_stratum_test(s,"B","gaussian","Wilks",B=19,seed=1)
r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
# Case cda_agri_stratum_test-03: Repeated time test
cda_agri_stratum_test(r,"time")
}
