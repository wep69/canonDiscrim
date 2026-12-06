\name{cda_regularization}
\alias{cda_regularization}
\title{Inspect covariance regularization and precision}
\usage{cda_regularization(fit, precision = FALSE)}
\arguments{
\item{fit}{Native ridge or shrinkage fit from phase 02D or later.}
\item{precision}{Logical; compute precision matrix and inverse residual.}
}
\description{Inspect covariance regularization and precision.}
\details{Ridge uses a scaled identity target; shrinkage uses the observed covariance diagonal. Explicit lambda is respected. Automatic tuning targets numerical conditioning, with a heuristic floor, not risk-optimal estimation. Shrinkage conditions are assessed in target-whitened units.}
\value{A named list or cda_term_fit object, as described.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_regularization-01: Fixed ridge intensity
cda_regularization(f)$lambda
s <- cda(y=iris[,1:4],group=iris$Species,method="shrinkage")
# Case cda_regularization-02: Adaptive diagonal shrinkage
cda_regularization(s)$target_type
x <- cbind(iris[,1:4],duplicate=iris$Petal.Length)
a <- cda(y=x,group=iris$Species,method="ridge")
# Case cda_regularization-03: Precision under collinearity
cda_regularization(a,precision=TRUE)$inverse_residual
}
