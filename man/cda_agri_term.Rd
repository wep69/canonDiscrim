\name{cda_agri_term}
\alias{cda_agri_term}
\title{Canonical analysis of an agricultural treatment hypothesis}
\usage{cda_agri_term(x, term, type = c("II", "III"), n_dims = NULL)}
\arguments{
\item{x}{Object from \code{cda_agri_design()}.}
\item{term}{Integer term ID or exact displayed treatment term.}
\item{type}{Type II or III hypothesis; Type III uses sum contrasts.}
\item{n_dims}{Maximum retained dimensions.}
}
\description{Uses the full-model residual scatter and the selected treatment hypothesis. Type II omits strict higher-order terms containing the target from the hypothesis comparison, while Type III adjusts for all other model terms. Adjusted treatment centroids are not created. Block is a fixed nuisance effect, not a selectable treatment.}
\value{Native cda_term_fit with attached agricultural design audit.}
\examples{
set.seed(41)
d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
d$yield <- 5+3*(d$P=="high")+2*(d$N=="high" & d$P=="high")+rnorm(nrow(d))
a <- cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block")

# Case cda_agri_term-01: Nitrogen main effect
cda_agri_term(a,"N",type="II")$canonical$dimensions

# Case cda_agri_term-02: Phosphorus conditional effect
cda_agri_term(a,"P",type="III")$canonical$dimensions

# Case cda_agri_term-03: Nitrogen by phosphorus interaction
cda_importance(cda_agri_term(a,"N : P"),"drc")
}
