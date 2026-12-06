# Relative gaps use the adjacent roots rather than the leading root. Include
# the first omitted positive root when testing a retained-subspace boundary.
.boot_root_blocks <- function(fit, gap_tol) {
  s <- cda_spectral(fit); r <- s$rank; k <- ncol(fit$canonical$coefficients)
  z <- s$table$eigenvalue[seq_len(r)]
  gap <- if (r > 1L) (z[-r]-z[-1L])/z[-r] else numeric()
  ids <- cumsum(c(1L, as.integer(gap > gap_tol)))
  list(id=ids[seq_len(k)], size=tabulate(ids)[ids[seq_len(k)]],
       boundary= k < r && ids[k]==ids[k+1L], roots=z, gaps=gap)
}
.boot_unit_columns <- function(A) {
  scale <- apply(abs(A),2,max)
  if(any(!is.finite(scale) | scale<=0)) stop("Degenerate coefficient direction.",call.=FALSE)
  B <- sweep(A,2,scale,"/")
  sweep(B,2,sqrt(colSums(B^2)),"/")
}
.boot_subspace <- function(A,B,tol=1e-10) {
  if(ncol(A)!=ncol(B)) stop("Subspace dimensions differ.",call.=FALSE)
  basis <- function(X) {
    X <- .boot_unit_columns(X); u <- svd(X,nu=ncol(X),nv=0)
    if(min(u$d)<=tol*max(u$d)) stop("Numerically deficient comparison subspace.",call.=FALSE)
    u$u
  }
  Q <- basis(A); P <- basis(B); z <- svd(crossprod(P,Q))
  rot <- z$u %*% t(z$v)
  angles <- acos(pmin(1,pmax(0,z$d)))*180/pi
  list(angles_deg=angles, max_angle_deg=max(angles),
       projector_distance=sqrt(sum((tcrossprod(Q)-tcrossprod(P))^2)),
       procrustes_basis=P%*%rot, reference_basis=Q)
}

#' Align bootstrap axes without changing eigenvectors or spectra
#' @export
#' @examples
#' f <- cda(y=iris[,1:4], group=iris$Species)
#' b <- cda_bootstrap(f,R=5,seed=12)
#' # Case cda_bootstrap_align-01: Classical axis correspondence
#' head(cda_bootstrap_align(b)$alignment$axes)
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_bootstrap_align-02: Ridge boundary diagnostic
#' cda_bootstrap_align(cda_bootstrap(r,R=5,seed=13))$alignment$boundary_ok
#' s <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' # Case cda_bootstrap_align-03: Truncated fit with stricter gap rule
#' cda_bootstrap_align(cda_bootstrap(s,R=5,seed=14),gap_tol=.1)$alignment$axes
cda_bootstrap_align <- function(bootstrap, gap_tol=.05, min_cosine=.7, match_margin=.05) {
  if (!inherits(bootstrap,"cda_bootstrap") || is.null(bootstrap$fits))
    stop("Use cda_bootstrap(..., keep_fits=TRUE).",call.=FALSE)
  for(v in list(gap_tol,min_cosine,match_margin))
    if(!is.numeric(v)||length(v)!=1L||!is.finite(v)||v<0||v>1) stop("Alignment thresholds must be in [0,1].",call.=FALSE)
  if(gap_tol>=1 || min_cosine<=0) stop("gap_tol must be <1 and min_cosine >0.",call.=FALSE)
  f <- bootstrap$reference; A <- f$canonical$coefficients; k <- ncol(A)
  # Use a fixed reference residual metric, scaled only by a global constant.
  E <- cda_sscp(f)$geometry$E; L <- chol(E/max(abs(E)))
  U <- .boot_unit_columns(L %*% A); ref <- .boot_root_blocks(f,gap_tol)
  blocks <- split(seq_len(k),ref$id)
  ids <- bootstrap$replicate_log$replicate_id
  one <- function(b) {
    fb <- bootstrap$fits[[b]]
    a <- data.frame(replicate_id=ids[b],dimension=seq_len(k), matched_dimension=NA_integer_,
      sign=NA_real_,cosine=NA_real_,margin=NA_real_,reference_block=ref$id,
      identifiable=FALSE,status=if(is.null(fb)) "fit_failed" else "reduced_rank",stringsAsFactors=FALSE)
    if(is.null(fb)||ncol(fb$canonical$coefficients)!=k) return(list(axes=a,blocks=NULL,full=NULL,boundary_ok=FALSE))
    B <- fb$canonical$coefficients
    if(!identical(rownames(A),rownames(B))) stop("Bootstrap variable order mismatch.",call.=FALSE)
    z <- .boot_root_blocks(fb,gap_tol); V <- .boot_unit_columns(L %*% B)
    C <- crossprod(U,V); D <- abs(C)
    # Match simple roots by mutual best absolute metric cosine, with an
    # ambiguity margin. Never rotate a simple eigenvector into another.
    best <- max.col(D,ties.method="first"); inverse <- max.col(t(D),ties.method="first")
    for(i in seq_len(k)) {
      j <- best[i]; a$matched_dimension[i] <- j; a$cosine[i] <- D[i,j]
      other <- if(k==1L) 0 else max(D[i,-j],D[-i,j])
      a$margin[i] <- D[i,j]-other
      a$status[i] <- if(ref$size[i]>1L || z$size[j]>1L) "near_tie" else if(inverse[j]!=i) "nonmutual" else if(D[i,j]<min_cosine) "low_similarity" else if(a$margin[i]<match_margin) "ambiguous" else "ok"
      a$identifiable[i] <- a$status[i]=="ok"
      if(a$identifiable[i]) a$sign[i] <- if(C[i,j]<0) -1 else 1
    }
    # Blocks are ordered spectral spans, not individually identified axes.
    # Procrustes is performed only for complete reference near-tie blocks;
    # these whitened orthonormal coordinates are diagnostics, not eigenvectors.
    bd <- lapply(blocks,function(i) {
      if(length(i)<2L || ref$size[i[1L]]!=length(i) ||
         any(vapply(unique(z$id[i]),function(j) any(!(which(z$id==j) %in% i)),logical(1))) ||
         (z$boundary && k%in%i)) return(NULL)
      .boot_subspace(U[,i,drop=FALSE],V[,i,drop=FALSE])
    })
    full <- .boot_subspace(U,V); boundary_ok <- !ref$boundary && !z$boundary
    list(axes=a,blocks=bd,full=full,boundary_ok=boundary_ok)
  }
  res <- lapply(seq_along(ids),function(b) tryCatch(one(b),error=function(e) list(
    axes=data.frame(replicate_id=ids[b],dimension=seq_len(k),matched_dimension=NA_integer_,sign=NA_real_,cosine=NA_real_,margin=NA_real_,reference_block=ref$id,identifiable=FALSE,status=paste0("alignment_error: ",conditionMessage(e)),stringsAsFactors=FALSE),blocks=NULL,full=NULL,boundary_ok=FALSE)))
  axes <- do.call(rbind,lapply(res,`[[`,"axes")); rownames(axes)<-NULL
  bootstrap$alignment <- list(metric="fixed reference fitted residual scatter",gap_tol=gap_tol,min_cosine=min_cosine,match_margin=match_margin,
    reference_blocks=ref,axes=axes,block_diagnostics=stats::setNames(lapply(res,`[[`,"blocks"),ids),
    subspace_diagnostics=stats::setNames(lapply(res,`[[`,"full"),ids),
    boundary_ok=stats::setNames(vapply(res,`[[`,logical(1),"boundary_ok"),ids),
    interpretation="Mutual simple-axis matching and sign correction; near ties excluded from axis inference. Procrustes bases are diagnostic only.")
  bootstrap$aligned <- TRUE; if(!identical(bootstrap$schema_version,"07D.4")) bootstrap$schema_version <- "05B.1"
  bootstrap
}
