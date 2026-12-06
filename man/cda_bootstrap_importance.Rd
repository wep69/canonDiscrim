\name{cda_bootstrap_importance}
\alias{cda_bootstrap_importance}
\title{Shared-bootstrap variable attribution}
\usage{
cda_bootstrap_importance(bootstrap, methods=c("coefficients","structure",
  "potency","drc","singh","loss"), metric=c("fitted","observed"),
  structure_metric=c("total","within","between"), potency_metric="total",
  weighting=c("retained","global"), fit_id="fit", tol=1e-10,
  coalition_criterion=c("pillai","log_wilks","hotelling_lawley","roy"),
  max_exact=12L, bootstrap_id="bootstrap", gap_tol=.05, min_cosine=.7,
  match_margin=.05)
}
\arguments{
\item{bootstrap}{Bootstrap object with retained fits. Existing alignment settings are reused if already aligned.}
\item{methods}{Families accepted by \code{cda_importance}, including exact Shapley, dominance, commonality and subspace.}
\item{metric,structure_metric,potency_metric,weighting,fit_id,tol,coalition_criterion,max_exact}{Point attribution settings as in \code{cda_importance}.}
\item{bootstrap_id}{Nonempty identifier for joining summaries.}
\item{gap_tol,min_cosine,match_margin}{Alignment settings used for a previously unaligned object.}
}
\description{Recomputes attribution estimands using the same set of bootstrap refits for every selected family.}
\details{Reference rows are keyed by variable, method, metric, scope, unit, dimension, pair and weighting. Signed linear measures are transformed by the accepted axis sign; all other measures are sign invariant. No rotation of correlations or DRCs. Ambiguous axes and truncated near-tie subspace aggregates are withheld. Global H/E criteria remain separate. Missing or failed estimates are NA with method-level diagnostics. Ranks are native point ranks, not yet a rank-stability inference. Exact coalition calculations can be expensive. A 20-million-cell cap limits matrix storage.}
\value{An object of class \code{cda_bootstrap_importance}, including reference table, replicate estimates and ranks, alignment, logs and pair dictionary.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
b <- cda_bootstrap(f,R=5,seed=25)
# Case cda_bootstrap_importance-01: DRCs per draw
a <- cda_bootstrap_importance(b,"drc")
head(a$estimates)
# Case cda_bootstrap_importance-02: Singh and loss families
cda_bootstrap_importance(b,c("singh","loss"))$method_log
r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
# Case cda_bootstrap_importance-03: Ridge Shapley
cda_bootstrap_importance(cda_bootstrap(r,R=5,seed=25),"shapley")$point
}
