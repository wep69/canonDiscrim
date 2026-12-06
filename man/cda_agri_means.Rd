\name{cda_agri_means}
\alias{cda_agri_means}
\title{Adjusted treatment means and projected centroids}
\usage{cda_agri_means(x, fit = NULL, level = 0.95, by = NULL)}
\arguments{
\item{x}{Agricultural design fit.}
\item{fit}{Optional native term or contrast fit from the identical model.}
\item{level}{Pointwise confidence level for response means.}
\item{by}{NULL for all cells, or treatment names retained in equal-cell marginal means.}
}
\description{Adjusted treatment means and projected centroids.}
\details{Equal block weights and equal-cell marginal means when by is supplied; model-based pointwise t intervals for responses only.
Projected centroids use the same grand-mean origin as native term scores;
fitted canonical directions are treated as fixed for descriptive projection.
No simultaneous or unconditional canonical intervals are produced.}
\value{Grid, adjusted response means, covariance multiplier and optional projected centroids.}
\examples{
set.seed(41)
d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
d$yield <- 5+3*(d$P=="high")+2*(d$N=="high" & d$P=="high")+rnorm(nrow(d))
a <- cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block")

# Case cda_agri_means-01: Adjusted means for all treatment cells
cda_agri_means(a)$means

# Case cda_agri_means-02: Marginal nitrogen means with equal cell weights
cda_agri_means(a,by="N")$means

# Case cda_agri_means-03: Adjusted centroids projected on the interaction axes
cda_agri_means(a,fit=cda_agri_term(a,"N : P"))$centroids
}
