\name{cda_drc}
\alias{cda_drc}
\title{Parallel and total discriminant ratio coefficients}
\usage{cda_drc(fit, weighting = c("retained", "global"))}
\arguments{
\item{fit}{Native H/E fit.}
\item{weighting}{Retained or global root weighting for aggregated parallel ratios.}
}
\description{Computes signed parallel ratios, separately for fitted error and hypothesis scatter, and observed parallel and total DRCs.}
\details{For observed total scatter M, parallel DRC equals a_j (M a)_j / (a' M a); total DRC equals abs(a_j) sqrt(M_jj / (a' M a)). The former sums to one, the latter need not. In classical CDA the H, E and total parallel ratios agree for positive-root eigenvectors. For stabilized directions the observed ratios need not agree with fitted H/E ratios (Thomas 1992, Appendix C). For term fits the selected hypothesis plus observed error is used, not global T. Fitted regularized magnitudes are explicitly marked as extensions. A small parallel DRC with large total DRC suggests suppression; it is not a formal test. Negative parallel values are retained. The former total_drc_candidate identifier is retired from current outputs; select total_drc and the desired metric_id. Weighted parallel ratios are a separate descriptive summary. No bootstrap or p-values.}
\value{Long data frame with estimates, metric, scope, status, ranking and interpretation.}
\references{Thomas, D. R. (1992). Interpreting discriminant functions: A data analytic approach. \doi{10.1207/s15327906mbr2703_3}. Thomas and Zumbo (1996). Using a measure of variable importance to investigate the standardization of discriminant coefficients. \doi{10.3102/10769986021002110}.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_drc-01: Classical signed and total DRC
head(cda_drc(f))
t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
# Case cda_drc-02: Global root weighting
cda_drc(t,weighting="global")
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_drc-03: Observed DRC for ridge directions
head(cda_drc(r))
}
