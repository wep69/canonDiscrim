\name{cda_predictive_predict}
\alias{cda_predictive_predict}
\title{Predict from a native discriminant classifier}
\usage{cda_predictive_predict(fit,newdata)}
\arguments{
\item{fit}{Native prediction-only fit.}
\item{newdata}{Named finite numeric observations containing selected variables.}
}
\description{Predict from a native discriminant classifier.}
\details{Uses only stored training parameters; variable order is matched by name. Posterior columns are class levels; ties use the first class in level order. No calibration guarantee.}
\value{List with class, posterior matrix and probability note.}
\examples{
f <- cda_predictive_fit(iris[,1:4],iris$Species)
# Case cda_predictive_predict-01: Ridge prediction
cda_predictive_predict(f,iris[1:3,1:4])
q <- cda_predictive_fit(iris[,1:4],iris$Species,method="qda")
# Case cda_predictive_predict-02: QDA with reordered columns
cda_predictive_predict(q,iris[51:53,4:1])
k <- cda_predictive_fit(iris[,1:4],iris$Species,method="kernel")
# Case cda_predictive_predict-03: Kernel prediction
cda_predictive_predict(k,iris[101:103,1:4])
}
