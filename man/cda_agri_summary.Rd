\name{cda_agri_summary}
\alias{cda_agri_summary}
\title{Consolidate agricultural effect tables without mixing error strata}
\usage{cda_agri_summary(x,effects=NULL,type=c("II","III"),methods=c("coefficients","structure","drc","loss"),inference=c("none","classical","parametric"),B=199L,seed=NULL,adjust=c("none","holm"))}
\arguments{
\item{x}{Agricultural design, stratum or covariance-component fit.}
\item{effects}{Exact effect labels; NULL uses all available effects.}
\item{type}{Type II or III for fixed-design effects only.}
\item{methods}{Attribution families accepted by cda_importance.}
\item{inference}{None, or route-appropriate classical/parametric inference.}
\item{B}{Number of null simulation attempts for parametric inference.}
\item{seed}{Optional seed; each test uses the same reproducible stream.}
\item{adjust}{None or Holm across the requested family, only when all p-values exist.}
}
\description{Consolidate agricultural effect tables without mixing error strata.}
\details{No pooled ranking across effects, no automatic test on a descriptive covariance geometry. Failures and unavailable p-values are explicit. Projected means are not unconditional canonical intervals.}
\value{List of effect ledger, long attribution table, adjusted means (fixed designs), and fitted objects.}
\examples{
set.seed(41)
d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
d$yield <- 5+3*(d$P=="high")+2*(d$N=="high" & d$P=="high")+rnorm(nrow(d))
a <- cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block")

# Case cda_agri_summary-01: Effect table for simulated factorial blocks
cda_agri_summary(a)$effects

# Case cda_agri_summary-02: DRC plus classical inference for each effect
cda_agri_summary(a,methods="drc",inference="classical")$importance

# Case cda_agri_summary-03: Different design: independent one-factor simulated units
b <- cda_agri_design(d,c("height","yield"),"N")
cda_agri_summary(b,methods="loss")$means
}
