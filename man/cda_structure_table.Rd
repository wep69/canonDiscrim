\name{cda_structure_table}
\alias{cda_structure_table}
\title{Structural correlations in explicit scatter metrics}
\usage{cda_structure_table(fit, metric = c("total", "within", "between", "fitted_within", "effect_total"))}
\arguments{
\item{fit}{Native classical, ridge, shrinkage or term/contrast H/E fit.}
\item{metric}{One or more of the displayed scatter metrics.}
}
\description{Returns long-form signed correlations, squared correlations and normalized squared correlations for each retained direction.}
\details{Total is global observed T, within is observed E, between is selected H, fitted_within is the fitted residual metric, and effect_total is fitted H plus fitted E. For term fits, between is an adjusted hypothesis metric, not a correlation of group means. Undefined correlations are NA; an axis with any undefined correlation is not normalized. Squared correlations need not sum to one. Normalized squares are relative association shares, not unique discrimination shares. Tied roots make individual directions non-identifiable. No inference is provided.}
\value{A data frame with variable, dimension, method, metric, estimate, rank, status and reason.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_structure_table-01: Total correlations
head(cda_structure_table(f,"total"))
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_structure_table-02: Observed and fitted within correlations
head(cda_structure_table(r,c("within","fitted_within")))
m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_structure_table-03: Selected hypothesis correlations
cda_structure_table(cda_term(m,"Species",reference=FALSE),"between")
}
