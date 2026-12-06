\name{cda_agri_test}
\alias{cda_agri_test}
\title{Classical or simulated multivariate inference for agricultural hypotheses}
\usage{cda_agri_test(x, method = c("classical", "gaussian", "randomization"),
  statistic = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
  B = 999L, seed = NULL, tol = 1e-10, randomized = FALSE)}
\arguments{
\item{x}{Agricultural design (global treatment hypothesis) or agricultural term/contrast fit.}
\item{method}{Classical Pillai F approximation, Gaussian null simulation, or design randomization.}
\item{statistic}{Discriminant statistic; classical route currently Pillai only.}
\item{B}{Number of null draws for simulation or randomization.}
\item{seed}{Optional integer seed; preserves caller RNG when specified.}
\item{tol}{Numerical tolerance.}
\item{randomized}{Confirm that the original experimental randomization matches the declared design.}
}
\description{Classical or simulated multivariate inference for agricultural hypotheses.}
\details{Gaussian null draws independent Wishart H and E under independent
homoscedastic normal errors. Randomization requires actual complete randomization
(CRD) or independent within-block randomization (RCBD) and tests ONLY the global
sharp null of no treatment effect on any unit. No term-wise permutations or complex-design inference in this entry point;
use \code{cda_agri_stratum_test()} for supported complex designs. Failed draws stop
rather than silently changing the null distribution. Wilks is reported as Lambda
but tested using minus log Lambda. Monte Carlo p uses (1 + exceedances)/(B+1).}
\value{Test statistic, p-value, hypothesis/residual df, null draws and audit.}
\examples{
a <- cda_agri_design(iris,names(iris)[1:4],"Species")
# Case cda_agri_test-01: Classical overall test
cda_agri_test(a)
# Case cda_agri_test-02: Gaussian calibration of a term
cda_agri_test(cda_agri_term(a,1),"gaussian",B=49,seed=1)
set.seed(2); z <- data.frame(tr=sample(rep(letters[1:3],each=8)),
                            y=rnorm(24),v=rnorm(24))
# Case cda_agri_test-03: Randomization under global null
cda_agri_test(cda_agri_design(z,c("y","v"),"tr"),
              "randomization",B=49,seed=1,randomized=TRUE)$p_value
}
