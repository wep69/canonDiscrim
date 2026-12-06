\name{cda_plot_he}
\alias{cda_plot_he}
\title{Plot native two-dimensional HE geometry}
\usage{
cda_plot_he(x, base_size = 11)
}
\arguments{
\item{x}{Output of cda_he_geometry with two dimensions.}
\item{base_size}{Base font size.}
}
\value{ggplot object with native equal-aspect coordinates.}
\description{Plot native descriptive H/E shapes in equal-aspect coordinates. No significance inference from intersection.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_plot_he-01: Canonical plot
cda_plot_he(cda_he_geometry(f))
# Case cda_plot_he-02: Original response coordinates
cda_plot_he(cda_he_geometry(f,c(1,3),space="response"))
# Case cda_plot_he-03: Whitened geometry
cda_plot_he(cda_he_geometry(f,whiten=TRUE))
}
