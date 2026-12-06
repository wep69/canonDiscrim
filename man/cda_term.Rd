\name{cda_term}
\alias{cda_term}
\title{Generalized post-MANOVA canonical analysis}
\usage{cda_term(model, term, type = c("II", "III", "2", "3"), n_dims = NULL, ...,
  reference = TRUE, tol = 1e-10)}
\arguments{
\item{model}{Full-rank unweighted multivariate lm with intercept, no offset.}
\item{term}{Exact model term label.}
\item{type}{Type II hierarchical adjustment or type III conditional on all other model columns.}
\item{n_dims}{Maximum retained dimensions.}
\item{...}{Additional arguments for optional candisc reference only.}
\item{reference}{Attach optional candisc reference if installed.}
\item{tol}{Relative numerical tolerance.}
}
\description{Generalized post-MANOVA canonical analysis.}
\details{Native selected H is computed from nested model projections; E is from the full model. Type II excludes strict higher-order terms containing the target. Type III depends on model contrast coding. Global T equals H_model + E, not necessarily selected H + E. Native scores are centered observed responses, not adjusted means. Optional candisc reference is separate; its axes may differ. Legacy backend means and structures remain in the candisc component rather than being mixed with native axes.}
\value{A named list or cda_term_fit object, as described.}
\examples{
m <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Length,Petal.Width)~Species,data=iris)
# Case cda_term-01: One-way hypothesis
cda_term(m,"Species",reference=FALSE)$canonical$eigenvalues
m2 <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
# Case cda_term-02: Adjusted group effect
cda_sscp(cda_term(m2,"Species",reference=FALSE))$observed$H
# Case cda_term-03: Conditional covariate effect
cda_term(m2,"Petal.Length",type="III",reference=FALSE)$canonical$dimensions
}
