\name{cda_stable_selection}
\alias{cda_stable_selection}
\title{Bootstrap selection frequencies}
\usage{cda_stable_selection(x, column_id, rule=c("top_k","threshold","cumulative"),
  top_k=1L, threshold=NULL, target=.8, direction=c("positive","absolute"),
  probability=.8, min_valid=100L, min_fraction=.8)}
\arguments{
\item{x}{Output of cda_bootstrap_importance.}
\item{column_id}{One estimand ID from cda_rank_stability.}
\item{rule}{Selection rule.}
\item{top_k}{Inclusive native rank cutoff.}
\item{threshold}{Nonnegative threshold in the original units of the chosen estimand.}
\item{target}{Cumulative fraction in (0,1].}
\item{direction}{Use signed positive threshold or absolute magnitude; only for threshold.}
\item{probability}{Minimum empirical frequency for selection.}
\item{min_valid}{Minimum number of jointly usable replicates (at least two).}
\item{min_fraction}{Minimum usable fraction of all attempts.}
}
\description{Reports descriptive selection frequency for a predeclared estimand and rule.}
\details{Cumulative rules are restricted to documented additive allocations and exclude draws with materially negative components; tiny negative numerical roundoff is set to zero. All cutoff ties are included. No stability-selection error control or minimal subset guarantee is claimed.}
\value{List with selection table, draw indicators, dictionary and settings.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=20,seed=12)
a <- cda_bootstrap_importance(b,"shapley")
# Case cda_stable_selection-01: Top-k selection
cda_stable_selection(a,1,top_k=2,min_valid=10)
# Case cda_stable_selection-02: Threshold selection
cda_stable_selection(a,1,"threshold",threshold=.1,min_valid=10)
# Case cda_stable_selection-03: Cumulative additive contribution
cda_stable_selection(a,1,"cumulative",target=.8,min_valid=10)
}
