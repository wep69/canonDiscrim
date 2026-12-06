\name{cda_matrix_plot}
\alias{cda_matrix_plot}
\title{Visualize hypothesis, error and total matrices}
\usage{cda_matrix_plot(fit, geometry=c("observed","fitted"),
  scale=c("total_diagonal","raw","correlation"), matrices=NULL,
  annotate=FALSE, base_size=11)}
\arguments{
\item{fit}{Native CDA group or term fit.}
\item{geometry}{Observed SSCP or fitted geometry.}
\item{scale}{Common observed-total diagonal scaling, raw SSCP, or each matrix correlation scaling.}
\item{matrices}{Names in the selected geometry; defaults to all available.}
\item{annotate}{Show cell values (up to 15 variables).}
\item{base_size}{Base font size in points.}
}
\description{Visualize hypothesis, error and total matrices using explicit scientific estimands.}
\details{Uses the same symmetric color limits for all selected panels. Common diagonal scaling divides each matrix entry by the geometric mean of the corresponding observed total diagonal entries, preserving additive identities. Matrix-wise correlation scaling compares structure, not magnitude. Nonpositive diagonals yield NA. For term fits global T is H_model plus E, not selected H plus E. Fitted H_plus_E is not observed T unless equal in the fitted model. Raw entries can have different units. No significance interpretation.}
\value{ggplot object with raw and displayed entries and cda_matrix_metadata attribute.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_matrix_plot-01: Annotated classical scatter
cda_matrix_plot(f,annotate=TRUE)
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_matrix_plot-02: Fitted correlations
cda_matrix_plot(r,"fitted","correlation")
m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_matrix_plot-03: Effect-specific and global total scatter
cda_matrix_plot(cda_term(m,"Species",reference=FALSE),matrices=c("H","E","T","T_effect"))
}
