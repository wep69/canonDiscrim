\name{cda_plot_interactive_importance}
\alias{cda_plot_interactive_importance}
\title{Inspect variable attribution interactively}
\usage{cda_plot_interactive_importance(x, columns = NULL, variables = NULL, source = "importance")}
\arguments{
\item{x}{Long importance table for one fit, optionally with bootstrap intervals.}
\item{columns}{Up to 24 distinct estimand IDs from \code{cda_graphics_catalog()}.}
\item{variables}{Optional exact variable names; filtering does not recompute ranks.}
\item{source}{Plotly source identifier.}
}
\description{An interactive dropdown switches between estimands without mixing their scales. Hover shows native estimates, ranks, interval endpoints when supplied, and replicate counts. Undefined estimates have an x marker at zero and explicit text; these are not zero estimates. Intervals are displayed in hover only, not as error bars.}
\value{A Plotly widget with an estimand dictionary attribute.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
a <- cda_importance(f,"drc")
if(requireNamespace("plotly",quietly=TRUE)) {
  # Case cda_plot_interactive_importance-01: One estimand
  cda_plot_interactive_importance(a,columns=1)
  # Case cda_plot_interactive_importance-02: Two estimands
  cda_plot_interactive_importance(a,columns=1:2)
  # Case cda_plot_interactive_importance-03: Selected response
  cda_plot_interactive_importance(a,columns=1,variables="Petal.Length")
}
}
