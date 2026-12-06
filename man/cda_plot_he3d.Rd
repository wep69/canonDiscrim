\name{cda_plot_he3d}
\alias{cda_plot_he3d}
\title{Plot native three-dimensional HE geometry}
\usage{
cda_plot_he3d(x)
}
\arguments{
\item{x}{Output of cda_he_geometry with three dimensions.}
}
\value{Plotly widget with separate H and E wireframes; requires plotly.}
\description{Plot native descriptive three-dimensional H/E wireframes with independent rings and data aspect ratio. No significance inference from intersection.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
if(requireNamespace("plotly",quietly=TRUE)) {
# Case cda_plot_he3d-01: Original response coordinates
cda_plot_he3d(cda_he_geometry(f,1:3,space="response"))
# Case cda_plot_he3d-02: Whitened alternative coordinates
cda_plot_he3d(cda_he_geometry(f,2:4,space="response",whiten=TRUE))
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_plot_he3d-03: Fitted ridge geometry
cda_plot_he3d(cda_he_geometry(r,1:3,space="response",geometry="fitted"))
}
}
