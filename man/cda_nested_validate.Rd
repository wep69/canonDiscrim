\name{cda_nested_validate}
\alias{cda_nested_validate}
\title{Nested validation of complete predictive pipelines}
\usage{cda_nested_validate(y,group,candidates=list(list(method="ridge",lambda=.1),
  list(method="ridge",lambda=.5),
  list(method="qda",lambda=.2),
  list(method="sparse_centroid"),
  list(method="resistant_centroid"),
  list(method="kernel")),outer=5L,inner=3L,units=NULL,seed=1234,criterion=c("balanced_accuracy","log_loss"))}
\arguments{
\item{y}{Complete named numeric matrix or data frame, before feature selection.}
\item{group}{Class labels.}
\item{candidates}{List of named classifier argument lists, at most 100.}
\item{outer}{Number of outer folds.}
\item{inner}{Number of inner folds.}
\item{units}{Optional independent unit IDs, kept intact in every partition.}
\item{seed}{Nonnegative integer or NULL.}
\item{criterion}{Inner selection by maximum balanced accuracy or minimum log loss.}
}
\description{Nested validation of complete predictive pipelines.}
\details{All data preprocessing and parameter selection are performed inside the relevant training fold. Partitions require all classes in each assessment and at least two rows per class in training. Candidate failure in any inner fold excludes that candidate for that outer fold. Ties use candidate order. Both per-method tuning and the overall selected pipeline are assessed on held-out outer folds. Metrics are pooled across outer rows, not averaged fold scores; incomplete predictions withhold all metrics for that track. Grouped folds estimate performance on new units, with row-weighted metrics. No confidence intervals from dependent folds. Do not select a winning method using the outer metrics and report that same score as unbiased. See Varma and Simon (2006), doi:10.1186/1471-2105-7-91.}
\value{List with summary, posterior matrices, truth, partition plan, candidate diagnostics, outer selections and feature audit.}
\examples{
g <- list(list(method="ridge",lambda=.1),list(method="ridge",lambda=.5))
# Case cda_nested_validate-01: Tune ridge inside folds
cda_nested_validate(iris[,1:4],iris$Species,g,outer=3,inner=2)$summary
# Case cda_nested_validate-02: Kernel with log-loss selection
cda_nested_validate(iris[,1:4],iris$Species,list(list(method="kernel")),outer=3,inner=2,criterion="log_loss")$summary
u <- rep(seq_len(75),each=2)
# Case cda_nested_validate-03: Group independent units in folds
cda_nested_validate(iris[,1:4],iris$Species,g,outer=3,inner=2,units=u)$summary
}
