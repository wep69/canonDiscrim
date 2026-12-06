\name{cda_coefficients}
\alias{cda_coefficients}
\title{Signed coefficients in explicit canonical scales}
\usage{cda_coefficients(fit, type = c("raw", "pooled_observed", "pooled_fitted", "total"))}
\arguments{
\item{fit}{Classical, ridge, shrinkage or native term/contrast fit.}
\item{type}{One or more coefficient scales.}
}
\description{Signed coefficients in explicit canonical scales.}
\details{Long table with signed estimates, absolute magnitudes, within-axis ranks, scales, metric provenance and zero-variance flags. Coefficients are not additive importance percentages. Observed E differs from fitted E under regularization. Analytic weights use the nominal frequency divisor for descriptive scaling. Near ties make individual axes unstable.}
\value{A data frame.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_coefficients-01: Classical coefficients
head(cda_coefficients(f))
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_coefficients-02: Observed versus fitted residual scaling
cda_coefficients(r,c("pooled_observed","pooled_fitted"))
m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_coefficients-03: Conditional effect total scaling
cda_coefficients(cda_term(m,"Species",reference=FALSE),"total")
}
