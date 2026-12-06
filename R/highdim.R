# 08A: low-rank exact ridge geometry with optional marginal screening.
# Separate object: no dense SSCP, no classical roots inference or legacy routing.
#' Low-rank regularized canonical discriminant directions
#' @param y Finite numeric matrix or data frame with unique variable names.
#' @param group Complete grouping vector.
#' @param lambda Strictly positive convex ridge intensity, at most one.
#' @param scale Standardize by total sample SD before fitting (TRUE) or retain original units.
#' @param screen Optional integer count of variables retained by marginal between/total scatter ratio; NULL retains all nonconstant variables.
#' @param n_dims Maximum positive dimensions to retain.
#' @param tol Relative root tolerance.
#' @return cda_highdim_fit with original-unit coefficients, scores, centroids, selected variables and metric diagnostics. Not a cda_fit.
#' @details Exact ridge on the retained, optionally standardized feature space. Uses thin residual SVD and a group-sized eigenproblem, not a p-by-p covariance. Screening is a supervised marginal heuristic, not sparse optimal scoring; all preprocessing must be refitted within training folds. No classical inference or bootstrap is implied.
#' @export
#' @examples
#' # Case cda_highdim-01: Fixed ridge
#' f <- cda_highdim(iris[,1:4],iris$Species,lambda=.2)
#' f$eigenvalues
#' # Case cda_highdim-02: Supervised screen
#' cda_highdim(iris[,1:4],iris$Species,screen=2)$selected
#' set.seed(3); z <- matrix(rnorm(30*120),30,120)
#' # Case cda_highdim-03: More features than observations
#' cda_highdim(z,rep(1:3,each=10),n_dims=2)$diagnostics
cda_highdim <- function(y,group,lambda=.1,scale=TRUE,screen=NULL,n_dims=NULL,tol=1e-10) {
  .sscp_tol(tol); .validate_n_dims(n_dims)
  X<-as.matrix(y); if(!is.numeric(X)||nrow(X)<3L||ncol(X)<1L||any(!is.finite(X))) stop("Use finite numeric data.",call.=FALSE)
  if(is.null(colnames(X))) colnames(X)<-paste0("V",seq_len(ncol(X)))
  if(anyNA(colnames(X))||any(!nzchar(colnames(X)))||anyDuplicated(colnames(X))) stop("Unique variable names required.",call.=FALSE)
  if(length(group)!=nrow(X)||anyNA(group)||(is.numeric(group)&&any(!is.finite(group)))||!is.atomic(group)||!is.null(dim(group))) stop("Complete grouping vector required.",call.=FALSE)
  g<-factor(group); counts<-as.numeric(table(g)); n<-nrow(X); G<-nlevels(g); df<-n-G
  if(G<2L||df<1L||any(counts<2L)) stop("At least two groups with at least two rows each required.",call.=FALSE)
  if(!is.numeric(lambda)||length(lambda)!=1L||!is.finite(lambda)||lambda<=0||lambda>1) stop("lambda must be in (0,1].",call.=FALSE)
  if(!is.logical(scale)||length(scale)!=1L||is.na(scale)) stop("scale must be TRUE or FALSE.",call.=FALSE)
  mu<-colMeans(X); Z<-sweep(X,2,mu,"-"); sd<-sqrt(colSums(Z^2)/(n-1)); good<-is.finite(sd)&sd>0
  if(!any(good)) stop("No nonconstant variables.",call.=FALSE)
  if(any(!is.finite(sd))) stop("Nonrepresentable variance; rescale input.",call.=FALSE)
  idx<-which(good); Z<-Z[,idx,drop=FALSE]; divisor<-if(scale) sd[idx] else rep(1,length(idx)); Z<-sweep(Z,2,divisor,"/")
  M<-rowsum(Z,as.integer(g),reorder=TRUE)/counts; gi<-as.integer(g); W<-Z-M[gi,,drop=FALSE]; h<-sweep(M,1,sqrt(counts),"*")
  marginal<-colSums(h^2)/colSums(Z^2); names(marginal)<-colnames(Z)
  if(!is.null(screen)) {
    if(!is.numeric(screen)||length(screen)!=1L||!is.finite(screen)||screen!=floor(screen)||screen<1L||screen>length(idx)) stop("screen must be an integer within the nonconstant feature count.",call.=FALSE)
    j<-order(-marginal,colnames(Z),method="radix")[seq_len(screen)]; idx<-idx[j]; divisor<-divisor[j]; Z<-Z[,j,drop=FALSE]; W<-W[,j,drop=FALSE]; h<-h[,j,drop=FALSE]
  }
  p<-ncol(Z); target<-sum(W^2)/(df*p); ridge<-lambda*target
  if(!is.finite(ridge)||ridge<=0) stop("Positive representable pooled residual scale required.",call.=FALSE)
  # S = (1-lambda) W'W/df + ridge I; apply inverse through residual singular vectors.
  sv<-svd(W,nu=0,nv=min(n,p)); V<-sv$v; delta<-(1-lambda)*sv$d^2/df; B<-t(h)/sqrt(df)
  proj<-crossprod(V,B); U<-V%*%sweep(proj,1,delta+ridge,"/")+(B-V%*%proj)/ridge
  K<-.sym(crossprod(B,U)); eg<-eigen(K,symmetric=TRUE); peak<-max(abs(eg$values)); if(!is.finite(peak)||peak<=0||any(eg$values< -tol*peak)) stop("Invalid or zero canonical spectrum.",call.=FALSE)
  keep<-which(eg$values>tol*peak); if(!length(keep)) stop("No positive canonical roots.",call.=FALSE)
  if(!is.null(n_dims)) keep<-utils::head(keep,n_dims)
  A<-sweep(U%*%eg$vectors[,keep,drop=FALSE],2,sqrt(eg$values[keep]),"/")
  raw<-sweep(A,1,divisor,"/"); sg<-vapply(seq_len(ncol(raw)),function(j) if(raw[which.max(abs(raw[,j])),j]<0) -1 else 1,numeric(1)); A<-sweep(A,2,sg,"*"); raw<-sweep(raw,2,sg,"*")
  names_sel<-colnames(X)[idx]; dimnames(raw)<-list(names_sel,paste0("Can",seq_len(ncol(raw)))); scores<-Z%*%A; colnames(scores)<-colnames(raw)
  SA<-(1-lambda)*crossprod(W,W%*%A)/df+ridge*A; HA<-crossprod(h,h%*%A)/df
  if(max(abs(crossprod(A,SA)-diag(ncol(A))))>sqrt(tol)||max(abs(HA-sweep(SA,2,eg$values[keep],"*")))/max(abs(HA))>sqrt(tol)) stop("Numerical residual too large; increase lambda or rescale.",call.=FALSE)
  centers<-rowsum(scores,as.integer(g),reorder=TRUE)/counts; rownames(centers)<-levels(g)
  structure(list(coefficients=raw,center=stats::setNames(mu[idx],names_sel),selected=names_sel,excluded=setdiff(colnames(X),names_sel),marginal=marginal,lambda=lambda,scale=scale,screen=screen,eigenvalues=eg$values[keep],positive_spectrum=eg$values[eg$values>tol*peak],scores=scores,centroids=centers,group=g,diagnostics=list(n=n,p_original=ncol(X),p_retained=p,residual_df=df,ridge=ridge,normalization_error=max(abs(crossprod(A,SA)-diag(ncol(A)))),relative_eigen_residual=max(abs(HA-sweep(SA,2,eg$values[keep],"*")))/max(abs(HA)),condition_bound=(max(delta)+ridge)/ridge),interpretation="Exact low-rank ridge on retained features; optional marginal screening; descriptive, not classical inference."),class="cda_highdim_fit")
}
#' Project new observations into fitted low-rank directions
#' @param fit cda_highdim_fit object.
#' @param newdata Numeric named matrix or data frame containing selected variables.
#' @return Matrix of scores using training centers and original-unit directions.
#' @export
#' @examples
#' f <- cda_highdim(iris[,1:4],iris$Species)
#' # Case cda_highdim_scores-01: Full feature set
#' cda_highdim_scores(f,iris[1:3,1:4])
#' s <- cda_highdim(iris[,1:4],iris$Species,screen=2)
#' # Case cda_highdim_scores-02: Reordered columns
#' cda_highdim_scores(s,iris[1:3,rev(1:4)])
#' # Case cda_highdim_scores-03: Selected columns only
#' cda_highdim_scores(s,iris[1,s$selected,drop=FALSE])
cda_highdim_scores <- function(fit,newdata) {
  if(!inherits(fit,"cda_highdim_fit")) stop("Use cda_highdim first.",call.=FALSE)
  X<-as.matrix(newdata); if(!is.numeric(X)||is.null(colnames(X))||anyDuplicated(colnames(X))||!all(fit$selected%in%colnames(X))) stop("Provide named numeric selected variables.",call.=FALSE)
  X<-X[,fit$selected,drop=FALSE]; if(any(!is.finite(X))) stop("Nonfinite selected values.",call.=FALSE)
  sweep(X,2,fit$center,"-")%*%fit$coefficients
}
