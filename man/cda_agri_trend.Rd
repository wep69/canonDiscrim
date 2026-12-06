\name{cda_agri_trend}
\alias{cda_agri_trend}
\title{Polynomial contrasts at actual quantitative treatment levels}
\usage{cda_agri_trend(x, factor, scores, degree = 1L, n_dims = NULL)}
\arguments{
\item{x}{Agricultural design fit.}
\item{factor}{Name of a treatment factor.}
\item{scores}{Named finite distinct numeric doses, named by factor levels.}
\item{degree}{One or more distinct polynomial degrees (1 to number of levels minus one).}
\item{n_dims}{Maximum retained canonical dimensions.}
}
\description{Polynomial contrasts at actual quantitative treatment levels.}
\details{Orthogonal polynomials are defined over the supplied dose values with
equal level weights, not the observed sample frequencies; tests of multiple rows
are joint. These are marginal contrasts, not tests of interaction-specific slopes.}
\value{Native term fit for equal-cell marginal polynomial contrasts.}
\examples{
set.seed(13)
d <- expand.grid(dose=c(0,20,60),rep=1:12)
d$height <- 10+.2*d$dose+rnorm(nrow(d))
d$biomass <- 2+.12*d$dose-.001*d$dose^2+rnorm(nrow(d))
a <- cda_agri_design(d,c("height","biomass"),"dose")
scores <- c("0"=0,"20"=20,"60"=60)

# Case cda_agri_trend-01: Linear contrast using actual simulated dose spacing
cda_agri_trend(a,"dose",scores,1)$hypothesis

# Case cda_agri_trend-02: Quadratic contrast
cda_agri_trend(a,"dose",scores,2)$hypothesis

# Case cda_agri_trend-03: Joint linear and quadratic hypothesis
cda_agri_trend(a,"dose",scores,1:2)$hypothesis
}
