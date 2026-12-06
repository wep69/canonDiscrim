\name{cda_plot_bootstrap_importance}
\alias{cda_plot_bootstrap_importance}
\title{Plot bootstrap variable attribution}
\usage{cda_plot_bootstrap_importance(x, type=c("forest","distribution"),
  columns=NULL, level=.95, method=c("percentile","basic","normal"),
  min_valid=100L, min_fraction=.8, min_tail=5L, base_size=11)}
\arguments{
\item{x}{Output of cda_bootstrap_importance.}
\item{type}{Forest plot or empirical boxplots with reference estimates.}
\item{columns}{Up to 12 IDs from cda_graphics_catalog.}
\item{level}{Nominal pointwise interval level.}
\item{method}{Interval construction.}
\item{min_valid}{Minimum usable draws.}
\item{min_fraction}{Minimum usable fraction.}
\item{min_tail}{Minimum expected draws in each tail.}
\item{base_size}{Base font size in points.}
}
\description{Plot bootstrap variable attribution using explicit scientific estimands.}
\details{Reference estimates are plotted separately from intervals. Open points indicate withheld intervals/distributions. All intervals and distributions are conditional on usable refits; coverage is not certified. Boxes show empirical distributions, not confidence intervals. No clipping. Distribution display uses the same availability gate as intervals.}
\value{ggplot object with dictionary and interval summary as plot data.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=40,seed=11)
a <- cda_bootstrap_importance(b,"loss")
# Case cda_plot_bootstrap_importance-01: Forest plot
cda_plot_bootstrap_importance(a,level=.8,min_valid=20,min_tail=2)
# Case cda_plot_bootstrap_importance-02: Bootstrap distribution
cda_plot_bootstrap_importance(a,"distribution",columns=1,level=.8,min_valid=20,min_tail=2)
# Case cda_plot_bootstrap_importance-03: Insufficient-draw display
cda_plot_bootstrap_importance(a,columns=2) # interval withheld at defaults
}
