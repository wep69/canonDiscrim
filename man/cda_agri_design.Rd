\name{cda_agri_design}
\alias{cda_agri_design}
\title{Fit an agricultural multivariate fixed-effect design}
\usage{cda_agri_design(data, responses, treatments,
 design = c("CRD", "RCBD", "DIC", "DBC"), block = NULL, unit = NULL,
 interaction = TRUE, tol = 1e-10)}
\arguments{
\item{data}{Data frame, one row per independent experimental unit.}
\item{responses}{Two or more numeric response names.}
\item{treatments}{One to five categorical factor names. Codes are converted to factors.}
\item{design}{Completely randomized or randomized complete block design; DIC and DBC aliases.}
\item{block}{Block column for RCBD only.}
\item{unit}{Optional unique experimental-unit column.}
\item{interaction}{Include all treatment interactions; otherwise additive.}
\item{tol}{Rank tolerance.}
}
\description{Constructs a fixed-effect multivariate linear model with explicit sum contrasts and a treatment term dictionary. All treatment combinations must occur. RCBD requires exactly one unit for every block-by-treatment combination. CRD permits unequal cell counts. No automatic deletion, split plots, repeated measures, random effects or incomplete blocks. Independence and randomization are design assumptions, not established by the checks.}
\value{A cda_agri_fit object with model, cell counts, term mapping, unit IDs and design audit.}
\examples{
set.seed(41)
d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
d$unit <- seq_len(nrow(d))
d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
d$yield <- 5+3*(d$P=="high")+rnorm(nrow(d))

# Case cda_agri_design-01: One-factor completely randomized example
cda_agri_design(d,c("height","yield"),"N",unit="unit")$audit

# Case cda_agri_design-02: Complete factorial randomized blocks
cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block",unit="unit")$terms

# Case cda_agri_design-03: Additive factorial model in simulated CRD
cda_agri_design(d,c("height","yield"),c("N","P"),interaction=FALSE)$terms
}
