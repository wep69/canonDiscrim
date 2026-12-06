\name{cda_predictive_fit}
\alias{cda_predictive_fit}
\title{Train a native prediction-only discriminant classifier}
\usage{cda_predictive_fit(y, group, method=c("ridge","qda","sparse_centroid","resistant_centroid","kernel"), lambda=.1, screen=NULL, threshold=.25, bandwidth=1, prior=c("sample","equal"))}
\arguments{
\item{y}{Finite named numeric matrix or data frame.}
\item{group}{Complete class labels, at least two training rows per class.}
\item{method}{Ridge pooled Gaussian, regularized QDA, thresholded diagonal centroid, resistant median/MAD diagonal centroid, or Gaussian kernel density classifier.}
\item{lambda}{Positive convex covariance shrinkage intensity, at most one.}
\item{screen}{Optional training-only marginal feature count; disabled for resistant centroid.}
\item{threshold}{Nonnegative soft threshold in pooled residual SD units for sparse centroid.}
\item{bandwidth}{Positive Gaussian kernel bandwidth in standardized units.}
\item{prior}{Training class proportions or equal priors.}
}
\description{Train a native prediction-only discriminant classifier.}
\details{Prediction-only object; no canonical roots or MANOVA inference. Standardization, constant filtering and optional screening are learned on training rows only. Ridge uses thin SVD. QDA uses class covariance shrunk toward a common positive spherical target (maximum 300 features). Sparse centroid is a thresholded diagonal rule, not the exact PAM algorithm or sparse optimal scoring. Resistant centroid uses medians and MADs and drops zero-MAD variables; no formal breakdown-point guarantee. Centroid score probabilities are working probabilities, not calibrated. Kernel uses class-conditional Gaussian density estimates. All methods require complete inputs.}
\value{A cda_predictive_fit object.}
\examples{
# Case cda_predictive_fit-01: Ridge classifier
f <- cda_predictive_fit(iris[,1:4],iris$Species,lambda=.2)
# Case cda_predictive_fit-02: Soft-threshold centroid
s <- cda_predictive_fit(iris[,1:4],iris$Species,method="sparse_centroid",threshold=.5)
# Case cda_predictive_fit-03: Kernel classifier
k <- cda_predictive_fit(iris[,1:4],iris$Species,method="kernel",bandwidth=.6)
}
