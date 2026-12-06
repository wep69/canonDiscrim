\name{cda_contrast}
\alias{cda_contrast}
\title{Canonical analysis of an explicit model coefficient contrast}
\usage{cda_contrast(model, contrast, n_dims = NULL, tol = 1e-10)}
\arguments{
\item{model}{Full-rank unweighted multivariate lm with intercept and without offset.}
\item{contrast}{Named numeric vector or matrix; columns match model coefficient names and rows are independent. Tests L B = 0.}
\item{n_dims}{Maximum retained dimensions.}
\item{tol}{Relative numerical tolerance.}
}
\description{Canonical analysis of an explicit model coefficient contrast.}
\details{Returns native cda_term_fit with selected hypothesis SSCP and full-model residual SSCP. No group-specific inference or automatic adjusted means.}
\value{A named list or cda_term_fit object, as described.}
\examples{
m <- lm(cbind(Sepal.Length,Sepal.Width)~Species,data=iris)
L <- setNames(c(0,1,0),rownames(coef(m)))

# Case cda_contrast-01: Single coefficient contrast
cda_contrast(m,L)$canonical$eigenvalues

# Case cda_contrast-02: Joint two-row contrast
C <- diag(3)[2:3,,drop=FALSE]; colnames(C) <- names(L)
cda_contrast(m,C)$hypothesis$df

# Case cda_contrast-03: Compare the two nonreference groups
L2 <- setNames(c(0,1,-1),names(L))
cda_sscp(cda_contrast(m,L2))$observed$H
}
