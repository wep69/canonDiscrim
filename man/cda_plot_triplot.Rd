\name{cda_plot_triplot}
\alias{cda_plot_triplot}
\title{Canonical score biplot or triplot with structure vectors and centroids}
\usage{
cda_plot_triplot(x, show_scores = TRUE, show_centroids = TRUE,
  show_vectors = TRUE, base_size = 11)
}
\arguments{
\item{x}{Output of cda_score_geometry (2D or 3D).}
\item{show_scores, show_centroids, show_vectors}{Logical layer switches.}
\item{base_size}{Font size for the two-dimensional plot.}
}
\value{ggplot (2D) or plotly widget (3D).}
\description{Render score geometry as a static two-dimensional plot or a three-dimensional plotly widget. In this descriptive display, score and correlation vector scales differ by the declared multiplier. Bootstrap regions are approximate pointwise confidence geometry, not data ellipses.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_plot_triplot-01: Two-dimensional scores and vectors
cda_plot_triplot(cda_score_geometry(f))
# Case cda_plot_triplot-02: Centroids without scores
cda_plot_triplot(cda_score_geometry(f,metric="within"),show_scores=FALSE)
set.seed(42)
X <- matrix(rnorm(240),60,4); g <- factor(rep(1:4,each=15))
X[,1:3] <- X[,1:3]+diag(4)[as.integer(g),1:3]*4
if(requireNamespace("plotly",quietly=TRUE)) {
# Case cda_plot_triplot-03: Three-dimensional synthetic groups
cda_plot_triplot(cda_score_geometry(cda(y=X,group=g),1:3))
}
}
