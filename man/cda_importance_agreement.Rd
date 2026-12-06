\name{cda_importance_agreement}
\alias{cda_importance_agreement}
\title{Descriptive agreement among importance rankings}
\usage{
cda_importance_agreement(x, columns = NULL,
  method = c("spearman", "kendall"))
}
\arguments{
  \item{x}{Long table from cda_importance for one fit.}
  \item{columns}{At least two column IDs from cda_importance_compare, or NULL for all.}
  \item{method}{Rank correlation method.}
}
\description{Descriptive agreement among importance rankings.}
\details{Uses pairwise complete rankings and reports the number of common variables. Correlations with fewer than three observations or constant ranks are undefined. Agreement is not independent evidence, especially for equivalent estimands. No automatic pooled rank.}
\value{List with correlation matrix, pairwise counts and column dictionary.}
\examples{
f <- cda(y=iris[,1:4], group=iris$Species)
r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
# Case cda_importance_agreement-01: Loss ranks
cda_importance_agreement(cda_importance(f,"loss"))
# Case cda_importance_agreement-02: Kendall agreement of Shapley and dominance
cda_importance_agreement(cda_importance(f,c("shapley","dominance")), method="kendall")
# Case cda_importance_agreement-03: Signed and absolute Singh ranking
cda_importance_agreement(cda_importance(r,"singh"), columns=c("m1","m2"))
}
