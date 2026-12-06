\name{cda_plot_rank_stability}
\alias{cda_plot_rank_stability}
\title{Plot rank and selection stability}
\usage{cda_plot_rank_stability(x, type=c("top_k","rank","selection"),
  columns=NULL, base_size=11)}
\arguments{
\item{x}{Output of cda_rank_stability or cda_stable_selection.}
\item{type}{Top-k probability, rank quantiles, or selection frequency.}
\item{columns}{Up to 12 column IDs from the returned dictionary.}
\item{base_size}{Base font size in points.}
}
\description{Plot rank and selection stability using explicit scientific estimands.}
\details{Preserves complete-block denominators, inclusive ties and withheld values. Rank quantiles are descriptive. Selection thresholds are shown only for selection frequencies; no error-control guarantee.}
\value{ggplot object with data and dictionary.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=30,seed=11)
a <- cda_bootstrap_importance(b,"loss")
r <- cda_rank_stability(a,top_k=2,min_valid=15)
# Case cda_plot_rank_stability-01: Top-k probability
cda_plot_rank_stability(r,columns=1)
# Case cda_plot_rank_stability-02: Rank distribution
cda_plot_rank_stability(r,"rank",columns=1:2)
s <- cda_stable_selection(a,1,"top_k",top_k=2,min_valid=15)
# Case cda_plot_rank_stability-03: Selection frequency
cda_plot_rank_stability(s,"selection")
}
