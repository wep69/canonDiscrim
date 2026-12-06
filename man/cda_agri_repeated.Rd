\name{cda_agri_repeated}
\alias{cda_agri_repeated}
\title{Complete-profile multivariate repeated measures}
\usage{cda_agri_repeated(data, responses, between, time, unit, block = NULL, tol = 1e-10)}
\arguments{
\item{data}{Complete long-format data.}
\item{responses}{Numeric response names.}
\item{between}{Between-unit treatment column.}
\item{time}{Within-unit occasion column.}
\item{unit}{Globally unique subject/experimental-unit ID column.}
\item{block}{Optional complete block column.}
\item{tol}{Numerical tolerance.}
}
\description{Complete-profile multivariate repeated measures.}
\details{Orthogonal time contrasts are stacked as response columns (not rows). No sphericity assumption; independent complete profiles with common arbitrary covariance and Gaussian errors conditional on fixed block effects. Within-time block interactions are included as nuisance effects when blocks are supplied. Time effect is an equal-treatment marginal hypothesis; time is categorical.}
\value{cda_agri_strata with between, time and between:time hypotheses.}
\examples{
set.seed(707)
d <- expand.grid(A=letters[1:3],B=1:3,block=1:8)
d$unit <- interaction(d$block,d$A,drop=TRUE)
d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
d$w <- d$B+rnorm(nrow(d))

# Case cda_agri_repeated-01: Complete blocked profiles; time contrast
cda_agri_repeated(d,c("y","v"),"A","B","unit","block")$effects$time$hdf

# Case cda_agri_repeated-02: Independent profiles without blocks
cda_agri_repeated(d,c("y","v"),"A","B","unit")$effects$between$df

# Case cda_agri_repeated-03: Two occasions retained for every unit
dd <- subset(d,B == 1 | B == 3)
cda_agri_repeated(dd,c("y","v"),"A","B","unit","block")$effects[["between:time"]]$E
}
