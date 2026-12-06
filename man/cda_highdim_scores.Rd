\name{cda_highdim_scores}
\alias{cda_highdim_scores}
\title{Project new observations into fitted low-rank directions}
\usage{cda_highdim_scores(fit,newdata)}
\arguments{
\item{fit}{cda_highdim_fit object.}
\item{newdata}{Numeric named matrix or data frame containing selected variables.}
}
\description{Project new observations into fitted low-rank directions.}
\details{}
\value{Matrix of scores using training centers and original-unit directions.}
\examples{
f <- cda_highdim(iris[,1:4],iris$Species)
# Case cda_highdim_scores-01: Full feature set
cda_highdim_scores(f,iris[1:3,1:4])
s <- cda_highdim(iris[,1:4],iris$Species,screen=2)
# Case cda_highdim_scores-02: Reordered columns
cda_highdim_scores(s,iris[1:3,rev(1:4)])
# Case cda_highdim_scores-03: Selected columns only
cda_highdim_scores(s,iris[1,s$selected,drop=FALSE])
}
