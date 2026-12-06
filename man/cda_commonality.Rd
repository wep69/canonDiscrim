\name{cda_commonality}
\alias{cda_commonality}
\title{Signed discriminant commonality partition}
\usage{
cda_commonality(fit, criterion = c("pillai", "log_wilks", "hotelling_lawley", "roy"),
  metric = c("fitted", "observed"), max_exact = 12L, tol = 1e-10)
}
\arguments{
  \item{fit}{Native H/E fit.}
  \item{criterion}{Fixed H/E subset value.}
  \item{metric}{Fitted or observed scatter.}
  \item{max_exact}{Maximum number of variables, at most 16.}
  \item{tol}{Relative numerical tolerance.}
}
\description{Signed discriminant commonality partition.}
\details{Computes the Mobius transform of the complement game. Negative shared components may indicate complex dependence; not a formal suppression test. Shared contributions involving a variable overlap; do not sum across variables. Equal allocation of components reproduces exact Shapley. This is a descriptive extension requiring empirical validation.}
\value{List containing all subset components, variable summary, membership and conservation errors.}
\examples{
f <- cda(y=iris[,1:4], group=iris$Species)
r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
# Case cda_commonality-01: Classical commonality
cda_commonality(f)$variables
# Case cda_commonality-02: Log-Wilks components
cda_commonality(f, "log_wilks")$components
# Case cda_commonality-03: Fitted ridge commonality
cda_commonality(r, metric="fitted")$variables
}
