\name{cda_bootstrap_align}
\alias{cda_bootstrap_align}
\title{Canonical bootstrap axis and subspace alignment diagnostics}
\usage{cda_bootstrap_align(bootstrap, gap_tol = .05, min_cosine = .7, match_margin = .05)}
\arguments{
\item{bootstrap}{Bootstrap object retaining fitted replicates.}
\item{gap_tol}{Adjacent relative positive-root gap at or below which axes form a near-tie block.}
\item{min_cosine}{Minimum absolute cosine in the fixed reference fitted residual metric.}
\item{match_margin}{Minimum difference from competing row and column matches.}
}
\description{Matches isolated axes by mutual best absolute cosine and records signs.}
\details{No eigenvectors are rotated or relabeled in stored fits. Near-tie blocks do not provide individually identified eigenvectors. Procrustes compares orthonormal bases of complete ordered near-tie blocks in the reference metric, for diagnostics only. The first omitted positive root is checked for truncation ambiguity. Full subspace angles compare retained spans of equal dimension. Thresholds are exploratory and not tests.}
\value{The bootstrap object augmented with alignment metadata, axis diagnostics, block and full-subspace diagnostics and boundary flags.}
\examples{
f <- cda(y=iris[,1:4], group=iris$Species)
b <- cda_bootstrap(f,R=5,seed=12)
# Case cda_bootstrap_align-01: Classical axis correspondence
head(cda_bootstrap_align(b)$alignment$axes)
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_bootstrap_align-02: Ridge boundary diagnostic
cda_bootstrap_align(cda_bootstrap(r,R=5,seed=13))$alignment$boundary_ok
s <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
# Case cda_bootstrap_align-03: Truncated fit with stricter gap rule
cda_bootstrap_align(cda_bootstrap(s,R=5,seed=14),gap_tol=.1)$alignment$axes
}
