# Exact commonality partition of a fixed H/E coalition game.
# Mobius transform of the complement game w(S)=v(P)-v(P\S).
#' Signed discriminant commonality partition
#'
#' @description Signed discriminant commonality partition.
#' @details Computes the Mobius transform of the complement game. Negative shared components may indicate complex dependence; not a formal suppression test. Shared contributions involving a variable overlap; do not sum across variables. Equal allocation of components reproduces exact Shapley. This is a descriptive extension requiring empirical validation.
#' @param fit Native H/E fit.
#' @param criterion Fixed H/E subset value.
#' @param metric Fitted or observed scatter.
#' @param max_exact Maximum number of variables, at most 16.
#' @param tol Relative numerical tolerance.
#' @return List containing all subset components, variable summary, membership and conservation errors.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4], group=iris$Species)
#' r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
#' # Case cda_commonality-01: Classical commonality
#' cda_commonality(f)$variables
#' # Case cda_commonality-02: Log-Wilks components
#' cda_commonality(f, "log_wilks")$components
#' # Case cda_commonality-03: Fitted ridge commonality
#' cda_commonality(r, metric="fitted")$variables
cda_commonality <- function(fit, criterion=c("pillai","log_wilks","hotelling_lawley","roy"),
                             metric=c("fitted","observed"),max_exact=12L,tol=1e-10) {
  g <- .coalition_game(fit,match.arg(metric),match.arg(criterion),tol)
  e <- .coalition_exact(g,max_exact); p <- g$p; full <- max(e$masks)
  z <- g$full-e$values[full-e$masks+1L]
  for (b in e$bits) {
    m <- e$masks[bitwAnd(e$masks,b)!=0L]
    z[m+1L] <- z[m+1L]-z[m-b+1L]
  }
  masks <- e$masks[-1L]
  members <- lapply(masks,function(m) which(bitwAnd(m,e$bits)!=0L))
  sizes <- lengths(members); cval <- z[-1L]
  components <- data.frame(subset_id=masks,variables=vapply(members,function(j) paste(g$variables[j],collapse=" + "),character(1)),
    order=sizes,estimate=cval,fraction=if(g$full>0) cval/g$full else NA_real_,
    criterion=g$criterion,metric=g$metric,stringsAsFactors=FALSE)
  unique <- z[e$bits+1L]
  shared <- vapply(seq_len(p),function(j) sum(cval[sizes>1L & bitwAnd(masks,e$bits[j])!=0L]),numeric(1))
  allocated <- vapply(seq_len(p),function(j) sum(cval[bitwAnd(masks,e$bits[j])!=0L]/sizes[bitwAnd(masks,e$bits[j])!=0L]),numeric(1))
  err <- sum(cval)-g$full
  scale <- max(abs(g$full),sum(abs(cval)),.Machine$double.eps)
  if(abs(err)>100*tol*scale || max(abs(allocated-e$phi))>100*tol*scale) stop("Commonality conservation failed.",call.=FALSE)
  variables <- data.frame(variable=g$variables,unique=unique,shared_involving=shared,
    singleton=unique+shared,allocated=allocated,criterion=g$criterion,metric=g$metric,
    full_value=g$full,stringsAsFactors=FALSE)
  list(components=components,variables=variables,members=lapply(members,function(j) g$variables[j]),
       full_value=g$full,efficiency_error=err,shapley_error=max(abs(allocated-e$phi)),
       interpretation="Signed commonality for fixed H/E; shared_involving overlaps across variables; negative components are not proof of suppression.")
}

# Euclidean projector in standardized original-variable coefficient coordinates.
#' Standardized coefficient subspace participation
#'
#' @description Standardized coefficient subspace participation.
#' @details Diagonal of the Euclidean orthogonal projector in standardized original-variable coefficient coordinates, divided by its rank. Invariant to nonsingular changes of basis within the selected subspace. Not an attribution of between-group separation. Changing the selected subspace or metric changes the estimand.
#' @param fit Native H/E fit.
#' @param dims Distinct retained dimensions, or NULL for all.
#' @param metric Scatter used for marginal standardization.
#' @param tol Relative rank tolerance.
#' @return Long table with participation, leverage, rank and selected dimensions.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4], group=iris$Species)
#' r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
#' # Case cda_subspace_importance-01: Full retained subspace
#' cda_subspace_importance(f)
#' # Case cda_subspace_importance-02: One direction only
#' cda_subspace_importance(f, dims=1)
#' # Case cda_subspace_importance-03: Total metric for ridge
#' cda_subspace_importance(r, metric="total")
cda_subspace_importance <- function(fit, dims=NULL, metric=c("fitted_within","within","total"),tol=1e-10) {
  g <- .importance_geometry(fit); metric <- match.arg(metric); .sscp_tol(tol)
  A <- g$A; if(is.null(dims)) dims <- seq_len(ncol(A))
  if(!is.numeric(dims) || !length(dims) || any(!is.finite(dims)) || any(dims!=floor(dims)) ||
     any(dims<1L | dims>ncol(A)) || anyDuplicated(dims)) stop("Invalid retained dimensions.",call.=FALSE)
  d <- diag(g$mats[[metric]])
  if(any(!is.finite(d)) || any(d<=0)) stop("Positive standardizing variances required.",call.=FALSE)
  B <- sweep(A[,dims,drop=FALSE],1,sqrt(d/max(d)),"*")
  B <- sweep(B,2,sqrt(colSums(B^2)),"/")
  u <- svd(B,nu=ncol(B),nv=0); r <- sum(u$d>tol*max(u$d))
  if(r!=length(dims)) stop("Selected standardized coefficient subspace is numerically rank deficient.",call.=FALSE)
  lev <- rowSums(u$u[,seq_len(r),drop=FALSE]^2)
  ans <- .importance_rows(A,lev/r,"subspace_participation",paste0(metric,"_standardized_coef_projector"),"fraction",scope="subspace")
  ans$leverage <- lev; ans$subspace_rank <- r; ans$dimensions <- paste(dims,collapse=",")
  attr(ans,"interpretation") <- "Coordinate participation, not a decomposition of between-group separation; invariant to full-rank changes of basis within the selected subspace."
  ans
}

# Original total-space DRC for a subset, without refitting or summing magnitudes.
#' Observed total-space DRC for a subset
#'
#' @description Observed total-space DRC for a subset.
#' @details Uses the observed total scatter (selected H plus E for a term). Parallel DRCs add within the subset; total DRC uses the joint component length, not the sum of individual lengths. See Thomas (1992), Appendix B and C.
#' @param fit Native H/E fit.
#' @param variables Distinct fitted variable names.
#' @return Data frame with one row per retained dimension.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4], group=iris$Species)
#' r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
#' # Case cda_drc_subset-01: Singleton
#' cda_drc_subset(f, "Petal.Length")
#' # Case cda_drc_subset-02: Two-variable joint length
#' cda_drc_subset(f, c("Petal.Length", "Petal.Width"))
#' # Case cda_drc_subset-03: Full variable set
#' cda_drc_subset(r, names(iris)[1:4])
cda_drc_subset <- function(fit, variables) {
  g <- .importance_geometry(fit); A <- g$A
  if(!is.character(variables) || !length(variables) || anyNA(variables) || anyDuplicated(variables) ||
      !all(variables %in% rownames(A))) stop("Specify distinct fitted variable names.",call.=FALSE)
  M <- if(g$term) g$mats$between+g$mats$within else g$mats$total
  B <- sweep(A,2,apply(abs(A),2,max),"/"); M <- M/max(abs(M))
  idx <- match(variables,rownames(A)); C <- B[idx,,drop=FALSE]
  den <- colSums(B*(M%*%B)); num <- colSums(C*(M[idx,idx,drop=FALSE]%*%C))
  if(any(!is.finite(den)) || any(den<=0) || any(num < -1e-10*pmax(den,.Machine$double.eps))) stop("Invalid subset geometry.",call.=FALSE)
  d <- .importance_components(M,B)$ratio
  data.frame(dimension=seq_len(ncol(A)),subset=paste(variables,collapse=" + "),parallel_drc=colSums(d[idx,,drop=FALSE]),
    total_drc=sqrt(pmax(num,0)/den),metric=if(g$term) "observed_effect_total" else "total",stringsAsFactors=FALSE)
}

# Exploratory suppression and coefficient-conditioning flags, not formal tests.
#' Exploratory DRC suppression and conditioning diagnostics
#'
#' @description Exploratory DRC suppression and conditioning diagnostics.
#' @details Thresholds are exploratory and configurable; .25 is a package convention, not a published significance criterion. Small parallel and large total DRC suggest possible suppression. Negative parallel ratios and small residual eigenvalues merit sensitivity analysis. Not formal tests.
#' @param fit Native H/E fit.
#' @param parallel_max Maximum absolute parallel ratio for a possible suppressor; NULL uses 1/(2p).
#' @param total_min Minimum total DRC magnitude.
#' @param small_root_share Residual correlation eigenvalue share threshold.
#' @return Table with flags and residual eigenvalue shares as an attribute.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4], group=iris$Species)
#' r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
#' # Case cda_suppression-01: Default exploratory flags
#' cda_suppression(f)
#' # Case cda_suppression-02: Alternative screening thresholds
#' cda_suppression(f, parallel_max=.05, total_min=.4)
#' # Case cda_suppression-03: Ridge directions
#' cda_suppression(r)
cda_suppression <- function(fit, parallel_max=NULL,total_min=.25,small_root_share=.02) {
  g <- .importance_geometry(fit); p <- nrow(g$A)
  if(is.null(parallel_max)) parallel_max <- 1/(2*p)
  for(v in list(parallel_max,total_min,small_root_share)) if(!is.numeric(v)||length(v)!=1L||!is.finite(v)||v<0) stop("Thresholds must be finite nonnegative scalars.",call.=FALSE)
  if(small_root_share>1) stop("small_root_share must not exceed one.",call.=FALSE)
  d <- diag(g$mats$within)
  if(any(d<=0)) { shares <- NA_real_; flagged <- NA } else {
    R <- g$mats$within/outer(sqrt(d),sqrt(d)); roots <- eigen(.sym(R),symmetric=TRUE,only.values=TRUE)$values
    shares <- roots/sum(roots); flagged <- any(shares<small_root_share)
  }
  metric <- if(g$term) "observed_effect_total" else "total"
  a <- cda_drc(fit); a <- a[a$metric_id==metric & a$method_id=="parallel_drc",]
  b <- cda_drc(fit); b <- b[b$metric_id==metric & b$method_id=="total_drc",]
  j <- match(paste(a$dimension,a$variable,sep="\r"),paste(b$dimension,b$variable,sep="\r"))
  out <- data.frame(variable=a$variable,dimension=a$dimension,parallel_drc=a$estimate,total_drc=b$estimate[j],
    possible_suppressor=abs(a$estimate)<=parallel_max & b$estimate[j]>=total_min,
    negative_parallel=a$estimate< -parallel_max,small_residual_root=flagged,metric=metric,
    parallel_max=parallel_max,total_min=total_min,stringsAsFactors=FALSE)
  attr(out,"residual_root_shares") <- shares
  attr(out,"interpretation") <- "Exploratory thresholds, not tests or evidence of causal suppression; inspect conditioning and sensitivity."
  out
}

# Compare rankings only, with pair-specific complete cases and explicit selection.
#' Descriptive agreement among importance rankings
#'
#' @description Descriptive agreement among importance rankings.
#' @details Uses pairwise complete rankings and reports the number of common variables. Correlations with fewer than three observations or constant ranks are undefined. Agreement is not independent evidence, especially for equivalent estimands. No automatic pooled rank.
#' @param x Long table from cda_importance for one fit.
#' @param columns At least two column IDs from cda_importance_compare, or NULL for all.
#' @param method Rank correlation method.
#' @return List with correlation matrix, pairwise counts and column dictionary.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4], group=iris$Species)
#' r <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
#' # Case cda_importance_agreement-01: Loss ranks
#' cda_importance_agreement(cda_importance(f,"loss"))
#' # Case cda_importance_agreement-02: Kendall agreement of Shapley and dominance
#' cda_importance_agreement(cda_importance(f,c("shapley","dominance")), method="kendall")
#' # Case cda_importance_agreement-03: Signed and absolute Singh ranking
#' cda_importance_agreement(cda_importance(r,"singh"), columns=c("m1","m2"))
cda_importance_agreement <- function(x, columns=NULL, method=c("spearman","kendall")) {
  method <- match.arg(method); w <- cda_importance_compare(x,"rank")
  if(is.null(columns)) columns <- w$columns$column
  if(!is.character(columns)||length(columns)<2L||anyNA(columns)||anyDuplicated(columns)||!all(columns %in% w$columns$column)) stop("Select at least two distinct comparison columns.",call.=FALSE)
  P <- as.matrix(w$table[,columns,drop=FALSE]); k <- ncol(P)
  C <- matrix(NA_real_,k,k,dimnames=list(columns,columns)); N <- C
  for(i in seq_len(k)) for(j in seq_len(k)) {
    ok <- is.finite(P[,i]) & is.finite(P[,j]); N[i,j] <- sum(ok)
    if(sum(ok)>=3L && length(unique(P[ok,i]))>1L && length(unique(P[ok,j]))>1L)
      C[i,j] <- stats::cor(P[ok,i],P[ok,j],method=method)
  }
  list(correlation=C,n_complete=N,columns=w$columns[match(columns,w$columns$column),,drop=FALSE],
       method=method,interpretation="Descriptive rank agreement; columns can target different estimands or axes; no voting or pooled importance.")
}
