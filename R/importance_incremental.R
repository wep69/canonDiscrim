# Solve on a diagonal-equilibrated metric; no generalized inverse is silently used.
.importance_equilibrate <- function(E,tol=1e-10) {
  .sscp_tol(tol)
  d <- sqrt(diag(E))
  if (any(!is.finite(d)) || any(d<=0)) stop("Positive metric variances required.",call.=FALSE)
  C <- E/outer(d,d)
  if (!.sscp_matrix_diagnostic(C,tol)$positive_definite)
    stop("Metric is not numerically positive definite after equilibration.",call.=FALSE)
  list(scale=d,U=chol(.sym(C)))
}

#' Signed contributions to pairwise squared Mahalanobis distances
#' @param fit Native one-way classical or regularized fit.
#' @param metric Observed or fitted pooled residual covariance.
#' @param tol Relative conditioning tolerance.
#' @return One row per pair and variable; contributions sum to squared distance.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_mahalanobis-01: Classical pairwise decomposition
#' head(cda_mahalanobis(f))
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_mahalanobis-02: Fitted metric
#' head(cda_mahalanobis(r,"fitted"))
#'
#' w <- cda(y=iris[,1:4],group=iris$Species,frequency=rep(2,nrow(iris)))
#' # Case cda_mahalanobis-03: Frequency representation
#' head(cda_mahalanobis(w))
cda_mahalanobis <- function(fit,metric=c("observed","fitted"),tol=1e-10) {
  g <- .importance_geometry(fit); metric <- match.arg(metric)
  if (g$term) stop("Group centroid distances require a one-way fit.",call.=FALSE)
  s <- cda_sscp(fit); M <- fit$means$groups
  E <- if(metric=="observed") s$observed$E else s$geometry$E
  S <- E/s$geometry$nominal_df_within
  if (!is.matrix(M) || nrow(M)<2L || !identical(colnames(M),rownames(S)) ||
      is.null(rownames(M)) || any(!is.finite(M))) stop("Invalid group means.",call.=FALSE)
  q <- .importance_equilibrate(S,tol)
  ids <- utils::combn(seq_len(nrow(M)),2L)
  out <- lapply(seq_len(ncol(ids)),function(k) {
    i <- ids[1,k]; j <- ids[2,k]; z <- (M[i,]-M[j,])/q$scale
    v <- z*backsolve(q$U,forwardsolve(t(q$U),z)); D <- sum(v)
    if (any(!is.finite(v)) || !is.finite(D) || D<0) stop("Invalid distance decomposition.",call.=FALSE)
    data.frame(pair_id=paste0("pair_",k),group1=rownames(M)[i],group2=rownames(M)[j],
               variable=colnames(M),contribution=as.numeric(v),distance_squared=D,
               fraction=if(D>0) as.numeric(v/D) else NA_real_,metric=metric,
               stringsAsFactors=FALSE)
  })
  ans <- do.call(rbind,out); rownames(ans)<-NULL; ans
}

#' Singh-style contribution across equally weighted centroid pairs
#' @param fit Native one-way fit.
#' @param metric Observed or fitted pooled covariance.
#' @param tol Relative conditioning tolerance.
#' @return Table of signed sums and fractions across all distinct group pairs.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_singh-01: Classical criterion
#' cda_singh(f)
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_singh-02: Regularized metric
#' cda_singh(r,"fitted")
#'
#' w <- cda(y=iris[,1:4],group=iris$Species,frequency=rep(2,nrow(iris)))
#' # Case cda_singh-03: Compressed frequency representation
#' cda_singh(w)
cda_singh <- function(fit,metric=c("observed","fitted"),tol=1e-10) {
  metric <- match.arg(metric); a <- cda_mahalanobis(fit,metric,tol)
  v <- colnames(fit$means$groups)
  z <- vapply(v,function(j) sum(a$contribution[a$variable==j]),numeric(1))
  D <- sum(a$distance_squared[!duplicated(a$pair_id)])
  if (!is.finite(D) || abs(sum(z)-D)>1e-8*max(abs(D),.Machine$double.xmin))
    stop("Pairwise decomposition failed conservation.",call.=FALSE)
  abs_total <- sum(abs(z))
  data.frame(variable=v,contribution=unname(z),total_distance_squared=D,
             fraction=if(D>0) unname(z/D) else NA_real_,rank=rank(-z,ties.method="min"),
             absolute_contribution=unname(abs(z)),absolute_total=abs_total,
             absolute_fraction=if(abs_total>0) unname(abs(z)/abs_total) else NA_real_,
             absolute_rank=rank(-abs(z),ties.method="min"),
             metric=metric,n_pairs=length(unique(a$pair_id)),stringsAsFactors=FALSE)
}

.importance_criteria <- function(H,E,tol) {
  if (!nrow(E)) return(c(wilks_partial=0,pillai_loss=0,hotelling_lawley_loss=0,roy_loss=0))
  q <- .importance_equilibrate(E,tol)
  H <- H/outer(q$scale,q$scale)
  W <- backsolve(q$U,diag(nrow(E)))
  r <- eigen(.sym(crossprod(W,H %*% W)),symmetric=TRUE,only.values=TRUE)$values
  if(any(!is.finite(r)) || min(r)< -tol*max(abs(r))) stop("Invalid hypothesis spectrum.",call.=FALSE)
  r <- pmax(r,0)
  c(wilks_partial=sum(log1p(r)),pillai_loss=sum(r/(1+r)),hotelling_lawley_loss=sum(r),roy_loss=max(r))
}

#' Loss of multivariate discrimination when each variable is omitted
#' @param fit Native one-way or term/contrast H/E fit.
#' @param metric Observed or fitted H/E pair.
#' @param tol Relative conditioning tolerance.
#' @return Long table of full, reduced and lost criterion values, including
#' the partial Wilks ratio for the log criterion. No p-values or predictive claim.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' # Case cda_discrimination_loss-01: Full value despite truncation
#' head(cda_discrimination_loss(f))
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_discrimination_loss-02: Fixed regularized metric
#' head(cda_discrimination_loss(r))
#'
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_discrimination_loss-03: Conditional hypothesis
#' cda_discrimination_loss(cda_term(m,"Species",reference=FALSE))
cda_discrimination_loss <- function(fit,metric=c("fitted","observed"),tol=1e-10) {
  g <- .importance_geometry(fit); metric <- match.arg(metric); s <- cda_sscp(fit)
  H <- s[[if(metric=="fitted") "geometry" else "observed"]]$H
  E <- s[[if(metric=="fitted") "geometry" else "observed"]]$E
  full <- .importance_criteria(H,E,tol)
  out <- lapply(seq_len(nrow(E)),function(j) {
    r <- .importance_criteria(H[-j,-j,drop=FALSE],E[-j,-j,drop=FALSE],tol)
    loss <- full-r
    if(any(loss < -100*tol*pmax(abs(full),abs(r),.Machine$double.eps)))
      stop("Unexpected negative loss in fixed H/E geometry.",call.=FALSE)
    # Remove only tiny floating-point negative differences.
    loss <- pmax(loss,0)
    data.frame(variable=rownames(E)[j],method_id=names(full),full=unname(full),
               reduced=unname(r),estimate=unname(loss),
               partial_lambda=ifelse(names(full)=="wilks_partial",exp(-loss),NA_real_),
               metric=metric,geometry_policy="fixed principal submatrices; no tuning refit",
               stringsAsFactors=FALSE)
  })
  ans <- do.call(rbind,out); ans$rank <- stats::ave(ans$estimate,ans$method_id,FUN=function(x) rank(-x,ties.method="min")); rownames(ans)<-NULL; ans
}
