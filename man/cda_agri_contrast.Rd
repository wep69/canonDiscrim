\name{cda_agri_contrast}
\alias{cda_agri_contrast}
\title{Canonical analysis of contrasts among adjusted treatment cells}
\usage{cda_agri_contrast(x, weights, n_dims = NULL)}
\arguments{
\item{x}{Agricultural design fit.}
\item{weights}{Named numeric vector or matrix of independent contrast rows;
columns must match all cell IDs from cda_agri_means(x)$grid.}
\item{n_dims}{Maximum retained canonical dimensions.}
}
\description{Canonical analysis of contrasts among adjusted treatment cells.}
\details{Rows must sum to zero; the tested hypothesis is C G B = 0.}
\value{Native term fit with contrast weights and adjusted-cell audit.}
\examples{
a <- cda_agri_design(iris,names(iris)[1:4],"Species")
# Case cda_agri_contrast-01: First pair
cda_agri_contrast(a,setNames(c(1,-1,0),paste0("cell_",1:3)))$hypothesis
# Case cda_agri_contrast-02: Second pair
cda_agri_contrast(a,setNames(c(1,0,-1),paste0("cell_",1:3)))$canonical$dimensions
C <- rbind(c(1,-1,0),c(0,1,-1)); colnames(C) <- paste0("cell_",1:3)
# Case cda_agri_contrast-03: Joint contrasts
cda_agri_contrast(a,C)$hypothesis$df
}
