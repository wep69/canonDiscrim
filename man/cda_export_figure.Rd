\name{cda_export_figure}
\alias{cda_export_figure}
\title{Export a scientific figure}
\usage{cda_export_figure(plot, file, width = 7, height = 5, dpi = 300, background = "white")}
\arguments{
\item{plot}{A ggplot object for static output or Plotly widget for HTML.}
\item{file}{New filename in an existing directory; PDF, SVG, PNG, TIFF, TIF or HTML extension.}
\item{width,height}{Static dimensions in inches.}
\item{dpi}{Raster dots per inch.}
\item{background}{Static device background colour.}
}
\description{Uses explicit graphics devices for static publication figures and htmlwidgets with Pandoc for self-contained HTML. Existing files are not overwritten. Static conversion of Plotly widgets is not supported. SVG requires Cairo; device availability depends on the R installation. The manifest records requested dimensions, not independently measured output properties.}
\value{Invisible one-row manifest containing path, size, format and settings.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
p <- cda_plot_importance(cda_importance(f,"drc"),columns=1)
\donttest{
# Case cda_export_figure-01: Vector PDF
cda_export_figure(p,tempfile(fileext=".pdf"))
# Case cda_export_figure-02: Raster PNG at 300 dpi
if(capabilities("png")) cda_export_figure(p,tempfile(fileext=".png"),dpi=300)
# Case cda_export_figure-03: Vector SVG
if(capabilities("cairo")) cda_export_figure(p,tempfile(fileext=".svg"))
}
}
