\name{cda_bootstrap}
\alias{cda_bootstrap}
\title{Reusable bootstrap plan and unaligned CDA refits}
\usage{
cda_bootstrap(fit, R = 999L,
  scheme = c("stratified", "ordinary", "cluster", "stratified_cluster"),
  cluster = NULL, seed = NULL,
  tuning = c("original_policy", "fixed"),
  analytic_weights = c("reject", "fixed_case"),
  keep_fits = TRUE, parallel = FALSE)
}
\arguments{
\item{fit}{Current native one-way CDA fit (classical, ridge or shrinkage).}
\item{R}{Positive integer number of attempted replications.}
\item{scheme}{Stratified within groups, ordinary across all rows, whole clusters, or clusters nested within groups.}
\item{cluster}{Cluster IDs in the order of eligible rows in \code{fit$X}, not original input rows.}
\item{seed}{Optional integer seed. Explicit seeds restore the caller's RNG state; NULL advances it.}
\item{tuning}{Repeat the original numerical tuning policy or hold the reference lambda fixed.}
\item{analytic_weights}{Reject analytic weights by default; fixed_case explicitly carries fixed weights along with sampled units. Not suitable for survey weights or estimated weights without a design-specific method.}
\item{keep_fits}{Retain fitted objects for downstream alignment and attribution. FALSE retains only the plan, logs and spectra.}
\item{parallel}{Use future.apply with the user's existing future plan. Resampling counts are drawn before dispatch.}
}
\description{Generates one reusable resampling plan, refits the reference effective method without silent fallback, and records all attempted replicates.}
\details{Frequency counts represent independent identical observations, not repeated measurements. The multinomial representation is equivalent in distribution to sampling expanded observations. Fixed analytic weights are carried into refits, not used as selection probabilities. Cluster sampling resamples whole independent exchangeable units; non-unit frequencies in cluster designs are rejected. Stratified clusters must be nested within a group. Cross-treatment blocks use cluster sampling, which does not adjust for block effects in the CDA fit. Missing groups, numerical failures and rank loss are recorded. The prior vector, eligible model matrix and retained dimension cap are held fixed. The optional candisc comparison is not rerun. No alignment or confidence intervals are produced at this stage. Unaligned axes must not be pooled for coefficient or centroid inference. The plan is limited to 20 million cells; retaining many full fits may use substantial memory.}
\value{An object of class \code{cda_bootstrap} containing reference, fit specification, count matrix, row mapping, spectra, fits (optional), replicate log, counts of successful and full-axis refits, and RNG metadata.}
\examples{
# Stratified independent rows
f <- cda(y = iris[, 1:4], group = iris$Species, method = "classical")
# Case cda_bootstrap-01: Independent stratified rows
b <- cda_bootstrap(f, R = 10, seed = 42)
print(b)
# Compressed frequencies, fixed regularization
r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge",
         lambda = .2, frequency = rep(2, nrow(iris)))
# Case cda_bootstrap-02: Compressed frequency with fixed tuning
br <- cda_bootstrap(r, R = 10, seed = 42, tuning = "fixed")
head(br$replicate_log)
# Illustrative paired clusters across treatment groups
# Each cluster ID spans one observation from each species.
# Case cda_bootstrap-03: Cluster resampling of illustrative paired units
bc <- cda_bootstrap(f, R = 10, scheme = "cluster",
                    cluster = rep(seq_len(50), 3), seed = 42)
head(bc$replicate_log)
}
