\name{cda_plot_importance}
\alias{cda_plot_importance}
\title{Plot point attribution}
\usage{cda_plot_importance(x, type=c("points","rank_heatmap","rank_profile"),
  columns=NULL, base_size=11)}
\arguments{
\item{x}{Single-fit long attribution table.}
\item{type}{Point panels, native rank heatmap, or rank profile.}
\item{columns}{Distinct integer IDs from cda_graphics_catalog; default all if within panel limit.}
\item{base_size}{Base font size in points.}
}
\description{Plot point attribution using explicit scientific estimands.}
\details{Estimates retain their signs and native units. Point panels have independent horizontal scales; rank displays use original method-specific ranks, not pooled importance. Use the catalog to choose panels. NA means undefined. No confidence intervals. Limits: 12 point panels or 24 rank columns.}
\value{ggplot object with data and cda_graphics_dictionary attribute.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_plot_importance-01: Loss point estimates
cda_plot_importance(cda_importance(f,"loss"))
# Case cda_plot_importance-02: DRC rank heatmap
cda_plot_importance(cda_importance(f,"drc"),"rank_heatmap",columns=1:4)
# Case cda_plot_importance-03: Shapley rank profile
cda_plot_importance(cda_importance(f,"shapley"),"rank_profile")
}
