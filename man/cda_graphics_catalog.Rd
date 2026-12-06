\name{cda_graphics_catalog}
\alias{cda_graphics_catalog}
\title{List graphics estimands}
\usage{cda_graphics_catalog(x)}
\arguments{
\item{x}{Point attribution table or bootstrap importance object.}
}
\description{List graphics estimands using explicit scientific estimands.}
\details{Return the ordered column IDs, units, metric, scope, dimension, contrast and weighting, before choosing panels. The pair dictionary is retained as an attribute when available.}
\value{data.frame}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_graphics_catalog-01: Discrimination loss metadata
cda_graphics_catalog(cda_importance(f,"loss"))
# Case cda_graphics_catalog-02: DRC estimands
cda_graphics_catalog(cda_importance(f,"drc"))
# Case cda_graphics_catalog-03: Shapley metadata
cda_graphics_catalog(cda_importance(f,"shapley"))
}
