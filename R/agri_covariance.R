# 07D.2/3: Gaussian marginal model, column-major vec(Y), independent
# covariance components G_j %x% K_j. REML in orthonormal error contrasts.
# Dense reference implementation: small problems only; no silent PSD repair.
.cov07_inputs <- function(y,X,contrast,tol) {
  .sscp_tol(tol); Y<-as.matrix(y); X<-as.matrix(X)
  if(!is.numeric(Y)||!is.numeric(X)||ncol(Y)<2L||ncol(Y)>4L||nrow(Y)!=nrow(X)||any(!is.finite(Y))||any(!is.finite(X))||nrow(Y)*ncol(Y)>400L) stop("Complete numeric rows, 2-4 responses and at most 400 scalar observations required.",call.=FALSE)
  if(is.null(colnames(Y))) colnames(Y)<-paste0("Y",seq_len(ncol(Y)))
  if(anyNA(colnames(Y))||anyDuplicated(colnames(Y))||any(!nzchar(colnames(Y)))||is.null(colnames(X))||anyNA(colnames(X))||anyDuplicated(colnames(X))||any(!nzchar(colnames(X)))) stop("Unique nonempty response and design names required.",call.=FALSE)
  q<-.strata_q(X,tol); if(nrow(X)-q$rank<=ncol(Y)) stop("Insufficient residual degrees of freedom.",call.=FALSE)
  if(is.numeric(contrast)&&is.null(dim(contrast))) contrast<-matrix(contrast,1L,dimnames=list(NULL,names(contrast)))
  if(!is.matrix(contrast)||!is.numeric(contrast)||any(!is.finite(contrast))||!nrow(contrast)||nrow(contrast)>=ncol(X)||anyDuplicated(colnames(contrast))||!setequal(colnames(contrast),colnames(X))) stop("Named independent contrasts with a nonempty null design required.",call.=FALSE)
  L<-contrast[,colnames(X),drop=FALSE]; if(qr(t(L),tol=tol)$rank!=nrow(L)) stop("Contrast is rank deficient.",call.=FALSE)
  list(Y=Y,X=X,L=L)
}
.cov07_kernels <- function(kernels,n,tol) {
  if(!is.list(kernels)||length(kernels)>3L) stop("Supply up to three named positive-semidefinite random-effect kernels.",call.=FALSE)
  if(length(kernels)&&(is.null(names(kernels))||anyNA(names(kernels))||any(!nzchar(names(kernels)))||anyDuplicated(names(kernels))||any(names(kernels)%in%c("residual","temporal")))) stop("Unique kernel names; residual and temporal are reserved.",call.=FALSE)
  lapply(kernels,function(K) {
    if(!is.matrix(K)||!is.numeric(K)||!identical(dim(K),c(n,n))||any(!is.finite(K))||max(abs(K))==0||max(abs(K-t(K)))>tol*max(abs(K))) stop("Each kernel must be finite symmetric nonzero and match observation order.",call.=FALSE)
    v<-eigen(.sym(K),symmetric=TRUE,only.values=TRUE)$values
    if(min(v)< -tol*max(abs(v))) stop("Kernel is not positive semidefinite.",call.=FALSE)
    .sym(K)
  })
}
.cov07_temporal_kernel <- function(temporal,range) exp(-temporal$distance/range)*temporal$same
.cov07_fit <- function(Y,X,L,kernels,temporal,tol,maxit,starts) {
  n<-nrow(Y); p<-ncol(Y); q<-ncol(X); df<-n-q
  Q<-qr.Q(qr(X,tol=tol),complete=TRUE)[,seq.int(q+1L,n),drop=FALSE]
  scale<-apply(Y,2,stats::sd); if(any(!is.finite(scale)|scale<=0)) stop("Zero response scale.",call.=FALSE)
  Ys<-sweep(Y,2,scale,"/"); z<-as.vector(crossprod(Q,Ys)); D<-kronecker(diag(p),X)
  base<-c(list(residual=diag(n)),kernels); k<-length(base)+as.integer(!is.null(temporal))
  # Scale kernels to unit largest diagonal to improve numerical conditioning.
  ks<-vapply(base,function(K) max(diag(K)),numeric(1)); base<-Map(function(K,s)K/s,base,ks)
  if(!is.null(temporal)) ks<-c(ks,temporal=1)
  makeK<-function(r) if(is.null(temporal)) base else c(base,list(temporal=.cov07_temporal_kernel(temporal,r)))
  r0<-if(is.null(temporal)) 1 else sqrt(prod(temporal$bounds))
  project<-function(K) crossprod(Q,K%*%Q)
  projected_base<-lapply(base,project)
  projected<-function(r) if(is.null(temporal)) projected_base else c(projected_base,list(temporal=project(.cov07_temporal_kernel(temporal,r))))
  # Identifiability of covariance components after eliminating the fixed effects;
  # for the temporal range also check a local derivative direction.
  ident<-projected(r0)
  if(!is.null(temporal)) ident<-c(ident,list(project(.cov07_temporal_kernel(temporal,r0)*temporal$distance/r0)))
  M<-do.call(cbind,lapply(ident,as.vector)); norms<-sqrt(colSums(M^2))
  if(any(norms<=tol)||qr(sweep(M,2,norms,"/"),tol=max(tol,1e-7))$rank!=ncol(M)) stop("Covariance kernels/range are confounded after fixed-effect projection.",call.=FALSE)
  ix<-lower.tri(matrix(0,p,p),diag=TRUE); di<-row(matrix(0,p,p))[ix]==col(matrix(0,p,p))[ix]; m<-sum(ix)
  unpack<-function(theta) {
    G<-lapply(seq_len(k),function(j) { v<-theta[(j-1L)*m+seq_len(m)]; v[di]<-exp(v[di]); A<-matrix(0,p,p); A[ix]<-v; tcrossprod(A) })
    names(G)<-names(makeK(r0)); G
  }
  combine<-function(G,K) Reduce(`+`,Map(kronecker,G,K))
  f<-function(theta) {
    tryCatch({r<-if(is.null(temporal)) 1 else exp(utils::tail(theta,1)); V<-combine(unpack(theta),projected(r)); U<-chol(.sym(V)); w<-forwardsolve(t(U),z); ans<-sum(log(diag(U)))+sum(w^2)/2; if(is.finite(ans)) ans else 1e100},error=function(e) 1e100)
  }
  lo<-rep(ifelse(di,-9,-12),k); hi<-rep(ifelse(di,4,12),k)
  if(!is.null(temporal)) {lo<-c(lo,log(temporal$bounds[1])); hi<-c(hi,log(temporal$bounds[2]))}
  # Deterministic multistart, no selection on p-value. Bounds approximate zero;
  # boundary diagnostics are retained, not advertised as unconstrained REML.
  run<-lapply(seq_len(starts),function(i) {
    ini<-unlist(lapply(seq_len(k),function(j) ifelse(di,log(if(j==1L) .8 else c(.25,.65,1.1)[i]),0)))
    if(!is.null(temporal)) ini<-c(ini,log(temporal$bounds[1])+i/(starts+1)*(diff(log(temporal$bounds))))
    tryCatch(stats::optim(ini,f,method="L-BFGS-B",lower=lo,upper=hi,control=list(maxit=maxit,factr=1e7,pgtol=1e-6)),error=function(e) NULL)
  })
  good<-vapply(run,function(a) !is.null(a)&&a$convergence==0L&&is.finite(a$value)&&a$value<1e90,logical(1))
  if(!any(good)) stop("No converged REML optimization; inspect design, bounds and maxit.",call.=FALSE)
  opt<-run[good][[which.min(vapply(run[good],`[[`,numeric(1),"value"))]]
  theta<-opt$par; r<-if(is.null(temporal)) NULL else exp(utils::tail(theta,1)); G<-unpack(theta); K<-makeK(r)
  V<-combine(G,K); U<-chol(.sym(V)); Dw<-forwardsolve(t(U),D); yw<-forwardsolve(t(U),as.vector(Ys)); J<-crossprod(Dw); Ju<-chol(J)
  b<-backsolve(Ju,forwardsolve(t(Ju),crossprod(Dw,yw))); Cb<-chol2inv(Ju)
  # Back-transform to the original response scale. G is per original kernel.
  gs<-Map(function(g,s) g*outer(scale,scale)/s,G,ks); gs<-lapply(gs,function(g) {dimnames(g)<-list(colnames(Y),colnames(Y));g})
  Korig<-c(list(residual=diag(n)),kernels); if(!is.null(temporal)) Korig<-c(Korig,list(temporal=.cov07_temporal_kernel(temporal,r)))
  bs<-rep(scale,each=q); coef<-matrix(as.vector(b)*bs,q,p,dimnames=list(colnames(X),colnames(Y))); covb<-Cb*outer(bs,bs)
  Jc<-kronecker(diag(p),L); delta<-as.vector(L%*%coef); vc<-.sym(Jc%*%covb%*%t(Jc)); w<-forwardsolve(t(chol(vc)),delta)
  boundary<-which(abs(theta-lo)<1e-4|abs(theta-hi)<1e-4)
  eig<-vapply(G,function(g) min(eigen(g,symmetric=TRUE,only.values=TRUE)$values),numeric(1))
  list(coef=coef,cov_coef=covb,contrast=L%*%coef,cov_contrast=vc,wald=sum(w^2),wald_df=length(delta),
    covariance=combine(gs,Korig),components=gs,range=r,objective=opt$value,parameters=theta,boundary=boundary,
    min_scaled_component_eigenvalue=eig,starts=data.frame(start=seq_along(run),converged=good,objective=vapply(run,function(a)if(is.null(a))NA_real_ else a$value,numeric(1))),
    n=n,p=p,q=q,df=df,scale=scale)
}
.cov07_model <- function(y,X,contrast,kernels,temporal,tol,maxit,starts) {
  a<-.cov07_inputs(y,X,contrast,tol); k<-.cov07_kernels(kernels,nrow(a$Y),tol)
  if(!is.numeric(maxit)||length(maxit)!=1L||!is.finite(maxit)||maxit<1||maxit!=floor(maxit)||maxit>10000||!is.numeric(starts)||length(starts)!=1L||!is.finite(starts)||!starts%in%1:3) stop("maxit must be 1-10000; starts 1-3.",call.=FALSE)
  f<-.cov07_fit(a$Y,a$X,a$L,k,temporal,tol,maxit,starts)
  structure(c(a,list(kernels=k,temporal=temporal,tol=tol,maxit=maxit,starts=starts,fit=f,
    assumptions="Gaussian fixed design; independent random components with supplied PSD row kernels and separate response covariance matrices; dense bounded REML; plug-in Wald is descriptive until calibrated.")),class="cda_agri_covfit")
}
#' Nonseparable Gaussian covariance-component model
#' @param y Finite numeric response matrix, 2-4 responses and at most 400 scalar observations. Rows are observed occasions, not imputed profiles.
#' @param X Full-rank finite numeric fixed-effect design matrix with unique column names. Include an intercept explicitly if needed.
#' @param contrast Independent named contrast rows or named vector with coefficient names matching X; null retains at least one design column.
#' @param kernels Named list of up to three nonzero positive-semidefinite row covariance kernels matching observation order (including optional automatic unit intercept).
#' @param tol Relative numerical tolerance.
#' @param maxit Maximum optimizer iterations (1-10000).
#' @param starts Number of deterministic optimization starts (1-3).
#' @details Gaussian model with column-major vectorization and covariance equal to a sum of Kronecker products. Each supplied row kernel has a separate unrestricted positive-definite response covariance approximating positive-semidefinite boundary solutions. The residual kernel is identity. REML uses orthonormal error contrasts, bounded Cholesky parameters, and response/kernel scaling. Convergence does not establish global optimality; inspect starts, component eigenvalues and boundary flags. Independent random intercept and slope kernels, nested or crossed terms are possible; arbitrary correlated coefficient blocks are not implemented. Dense small-problem reference implementation, no sparse solver, no general missing response cells.
#' @return A cda_agri_covfit with estimated coefficients, full coefficient and contrast covariance, components, marginal covariance, REML diagnostics and plug-in Wald statistic.
#' @export
#' @examples
#' set.seed(73)
#' u <- rep(1:12, each=3); tt <- rep(c(-1,0,1),12)
#' X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
#' Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
#'   matrix(rnorm(24),12,2)[u,]
#' L <- c(intercept=0,treatment=1,time=0)
#' # Independent random intercept and random slope components
#' K <- outer(u,u,"==")*1
#' \dontrun{
#' # Case cda_agri_covariance-01: Independent intercept and slope kernels
#' f <- cda_agri_covariance(Y,X,L,list(intercept=K,slope=K*outer(tt,tt)))
#' f$fit$components
#' # Residual-only model
#' # Case cda_agri_covariance-02: Residual-only model
#' cda_agri_covariance(Y,X,L)$fit$coef
#' # A single random intercept kernel
#' # Case cda_agri_covariance-03: Random intercept kernel
#' cda_agri_covariance(Y,X,L,list(intercept=K))$fit$cov_contrast
#' }
cda_agri_covariance <- function(y,X,contrast,kernels=list(),tol=1e-10,maxit=300L,starts=3L) {
  .cov07_model(y,X,contrast,kernels,NULL,tol,maxit,starts)
}
#' Irregular repeated occasions with estimated continuous-time correlation
#' @param y Finite numeric response matrix, 2-4 responses and at most 400 scalar observations. Rows are observed occasions, not imputed profiles.
#' @param X Full-rank finite numeric fixed-effect design matrix with unique column names. Include an intercept explicitly if needed.
#' @param contrast Independent named contrast rows or named vector with coefficient names matching X; null retains at least one design column.
#' @param kernels Named list of up to three nonzero positive-semidefinite row covariance kernels matching observation order (including optional automatic unit intercept).
#' @param tol Relative numerical tolerance.
#' @param maxit Maximum optimizer iterations (1-10000).
#' @param starts Number of deterministic optimization starts (1-3).
#' @param unit Independent profile identifiers (unique within-unit times required).
#' @param time Finite numeric evaluation times in explicitly chosen units.
#' @param random_intercept Include an independent unit-level random intercept.
#' @param range_bounds Two positive increasing bounds for the exponential correlation range, in time units. NULL uses observed within-unit positive lags.
#' @details Gaussian model with column-major vectorization and covariance equal to a sum of Kronecker products. Each supplied row kernel has a separate unrestricted positive-definite response covariance approximating positive-semidefinite boundary solutions. The residual kernel is identity. REML uses orthonormal error contrasts, bounded Cholesky parameters, and response/kernel scaling. Convergence does not establish global optimality; inspect starts, component eigenvalues and boundary flags. Independent random intercept and slope kernels, nested or crossed terms are possible; arbitrary correlated coefficient blocks are not implemented. Dense small-problem reference implementation, no sparse solver, no general missing response cells. The temporal kernel is exp(-absolute time difference/range) within units and zero between them. Independent nugget and optional intercept. At least two distinct positive lags and locally independent projected kernel derivatives required. Unequal occasions are supported as absent rows; missing entire occasions must be ignorable conditional on the model. Missing individual response cells are rejected.
#' @return A cda_agri_covfit with estimated range and complete marginal covariance.
#' @export
#' @examples
#' set.seed(73)
#' u <- rep(1:12, each=3); tt <- rep(c(0,1,4),12)
#' X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
#' Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
#'   matrix(rnorm(24),12,2)[u,]
#' L <- c(intercept=0,treatment=1,time=0)
#' keep <- seq_len(nrow(Y)) != 3
#' \dontrun{
#' # Case cda_agri_temporal-01: Missing occasion
#' f <- cda_agri_temporal(Y[keep,],X[keep,],L,u[keep],tt[keep],FALSE)
#' f$fit$range
#' # Case cda_agri_temporal-02: Bounded temporal range
#' cda_agri_temporal(Y,X,L,u,tt,FALSE,range_bounds=c(.1,10))$fit$components
#' # Case cda_agri_temporal-03: Additional intercept component
#' cda_agri_temporal(Y,X,L,u,tt,TRUE)$fit$wald
#' }
cda_agri_temporal <- function(y,X,contrast,unit,time,random_intercept=TRUE,kernels=list(),range_bounds=NULL,tol=1e-10,maxit=300L,starts=3L) {
  n<-nrow(as.matrix(y)); if(!is.atomic(unit)||!is.null(dim(unit))||length(unit)!=n||anyNA(unit)||is.numeric(unit)&&any(!is.finite(unit))||!is.numeric(time)||length(time)!=n||any(!is.finite(time))||!is.logical(random_intercept)||length(random_intercept)!=1L||is.na(random_intercept)) stop("Complete unit IDs, numeric times and a logical random_intercept required.",call.=FALSE)
  u<-factor(unit); if(nlevels(u)<2L||anyDuplicated(data.frame(unit=u,time=time))) stop("Require independent units and unique observed times within each unit.",call.=FALSE)
  same<-outer(as.integer(u),as.integer(u),"=="); d<-abs(outer(time,time,"-")); d[!same]<-0
  lags<-sort(unique(d[d>0])); if(length(lags)<2L) stop("At least two distinct within-unit positive lags required to estimate temporal range.",call.=FALSE)
  if(is.null(range_bounds)) range_bounds<-c(min(lags)/5,max(lags)*5)
  if(!is.numeric(range_bounds)||length(range_bounds)!=2L||any(!is.finite(range_bounds))||any(range_bounds<=0)||range_bounds[1]>=range_bounds[2]) stop("Positive increasing range_bounds required.",call.=FALSE)
  if(!is.list(kernels)) stop("kernels must be a named list.",call.=FALSE)
  if(random_intercept) kernels<-c(kernels,list(unit_intercept=1*same))
  out<-.cov07_model(y,X,contrast,kernels,list(distance=d,same=same,bounds=range_bounds,unit=u,time=time),tol,maxit,starts)
  out$assumptions<-paste(out$assumptions,"Continuous exponential process plus independent nugget and optional independent random intercept; observed occasions only; missing occasions must be ignorable conditional on the model. No response-cell imputation.")
  out
}
.cov07_refit <- function(x,Y,X=x$X,L=x$L) .cov07_fit(Y,X,L,x$kernels,x$temporal,x$tol,x$maxit,x$starts)
.cov07_draw <- function(mean,V,Y) {out<-matrix(as.vector(mean)+as.vector(t(chol(.sym(V)))%*%stats::rnorm(length(Y))),nrow(Y),ncol(Y),dimnames=dimnames(Y)); out}
#' Refitted null parametric bootstrap of a nonseparable Wald statistic
#' @param x A cda_agri_covfit.
#' @param B Number of null refit attempts (maximum 4999).
#' @param seed Optional integer seed; caller state restored when supplied.
#' @details Fits the restricted null design and simulates Gaussian observations at its estimated covariance. Every simulated data set refits the full model. This is not a REML likelihood ratio or a classical MANOVA test. P-value withheld if any refit fails; worst-case completion bounds reported. Boundary fits are retained and flagged. Asymptotic chi-square p-value is uncalibrated.
#' @return Observed Wald statistic, null fit, Monte Carlo p-value and failure bounds, ledger and assumptions.
#' @export
#' @examples
#' set.seed(73)
#' u <- rep(1:12, each=3); tt <- rep(c(-1,0,1),12)
#' X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
#' Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
#'   matrix(rnorm(24),12,2)[u,]
#' L <- c(intercept=0,treatment=1,time=0)
#' \dontrun{
#' f <- cda_agri_covariance(Y,X,L)
#' # Case cda_agri_covariance_test-01: Residual-only null refits
#' cda_agri_covariance_test(f,B=9,seed=1)$ledger
#' m <- cda_agri_covariance(Y,X,L,list(intercept=outer(u,u,"==")*1))
#' # Case cda_agri_covariance_test-02: Random intercept null refits
#' cda_agri_covariance_test(m,B=19,seed=2)$p_bounds
#' r <- cda_agri_temporal(Y,X,L,u,tt,FALSE)
#' # Case cda_agri_covariance_test-03: Temporal null refits
#' cda_agri_covariance_test(r,B=9,seed=3)$p_value
#' }
cda_agri_covariance_test <- function(x,B=199L,seed=NULL) {
  if(!inherits(x,"cda_agri_covfit")) stop("Use cda_agri_covariance or cda_agri_temporal.",call.=FALSE)
  .strata_control(B,seed); if(B>4999L) stop("Dense bootstrap limited to 4999 attempts.",call.=FALSE)
  K<-qr.Q(qr(t(x$L),tol=x$tol),complete=TRUE)[,seq.int(nrow(x$L)+1L,ncol(x$X)),drop=FALSE]; X0<-x$X%*%K
  # Internal contrast is only a placeholder to extract fitted null covariance;
  # no test of that contrast is performed. REML is refit under the null.
  f0<-.cov07_refit(x,x$Y,X0,diag(ncol(X0))[1L,,drop=FALSE]); mu<-X0%*%f0$coef
  run<-function() lapply(seq_len(B),function(i) tryCatch({f<-.cov07_refit(x,.cov07_draw(mu,f0$covariance,x$Y)); list(value=f$wald,boundary=length(f$boundary)>0||any(f$min_scaled_component_eigenvalue<1e-7),range=f$range %||% NA_real_,reason=NA_character_)},error=function(e) list(value=NA_real_,boundary=NA,range=NA_real_,reason=conditionMessage(e))))
  a<-if(is.null(seed)) run() else .com_semente(run(),seed=seed); v<-vapply(a,`[[`,numeric(1),"value"); ok<-is.finite(v); hits<-sum(v[ok]>=x$fit$wald)
  list(statistic="Wald with full contrast covariance",observed=x$fit$wald,df=x$fit$wald_df,asymptotic_p=stats::pchisq(x$fit$wald,x$fit$wald_df,lower.tail=FALSE),
    p_value=if(all(ok))(1+hits)/(B+1) else NA_real_,p_bounds=c((1+hits)/(B+1),(1+hits+sum(!ok))/(B+1)),
    ledger=data.frame(replicate=seq_len(B),value=v,valid=ok,boundary=vapply(a,`[[`,logical(1),"boundary"),range=vapply(a,`[[`,numeric(1),"range"),reason=vapply(a,`[[`,character(1),"reason")),
    null_fit=f0,B=B,seed=seed,interpretation="Approximate restricted-null Gaussian parametric bootstrap, not REML likelihood ratio. Failed fits counted; p withheld when any fail. Bounds are worst-case completion bounds, not confidence limits.")
}
#' Descriptive canonical geometry for a nonseparable covariance fit
#' @param x A cda_agri_covfit.
#' @param n_dims Maximum retained canonical dimensions.
#' @details Constructs H from estimated contrast means and the inverse reference design contrast Gram matrix; E is residual degrees of freedom times the independent nugget covariance. The resulting descriptive generalized eigenproblem is invariant to nonsingular fixed-design and contrast recoding. This is not an inferential SSCP decomposition, not a Wald decomposition, and is not the unique possible descriptive geometry. Global T is raw scatter, not selected H+E. Do not apply classical MANOVA or group-centroid inference.
#' @return A term-compatible descriptive CDA object, with explicit geometry provenance.
#' @export
#' @examples
#' set.seed(73)
#' u <- rep(1:12, each=3); tt <- rep(c(-1,0,1),12)
#' X <- cbind(intercept=1, treatment=as.integer(u>6), time=tt)
#' Y <- cbind(y=X[,2]+rnorm(36), v=-X[,2]+rnorm(36)) +
#'   matrix(rnorm(24),12,2)[u,]
#' L <- c(intercept=0,treatment=1,time=0)
#' \dontrun{
#' f <- cda_agri_covariance(Y,X,L)
#' # Case cda_agri_covariance_cda-01: Residual-only descriptive geometry
#' cda_drc(cda_agri_covariance_cda(f))
#' m <- cda_agri_covariance(Y,X,L,list(intercept=outer(u,u,"==")*1))
#' # Case cda_agri_covariance_cda-02: Intercept model Shapley
#' cda_importance(cda_agri_covariance_cda(m),methods="shapley")
#' r <- cda_agri_temporal(Y,X,L,u,tt,FALSE)
#' # Case cda_agri_covariance_cda-03: Temporal geometry
#' cda_sscp(cda_agri_covariance_cda(r))$geometry
#' }
cda_agri_covariance_cda <- function(x,n_dims=NULL) {
  if(!inherits(x,"cda_agri_covfit")) stop("Use cda_agri_covariance or cda_agri_temporal.",call.=FALSE)
  # Explicit reference design metric (not the covariance of the estimated
  # contrast). Invariant to nonsingular recoding of X and contrast rows.
  q<-qr(x$X,tol=x$tol); Z<-forwardsolve(t(qr.R(q)),t(x$L[,q$pivot,drop=FALSE])); U<-chol(crossprod(Z))
  H<-crossprod(forwardsolve(t(U),x$fit$contrast)); E<-x$fit$df*x$fit$components$residual
  h<-.strata_result(H,E,nrow(x$L),x$fit$df,"contrast","descriptive_nugget_metric",x$Y)
  a<-structure(list(route="nonseparable_descriptive",effects=list(contrast=h),tol=x$tol,assumptions="Descriptive design-normalized contrast H and nugget covariance E. Not a Wald or MANOVA decomposition; no classical inference."),class="cda_agri_strata")
  out<-cda_agri_stratum_cda(a,"contrast",n_dims); out$algorithm_version<-"cda-covariance-descriptive-07D.2"
  out$sscp$observed$source<-"H and E are constructed descriptive matrices, not empirical SSCP; T is raw scatter"
  out$sscp$geometry$source<-"design-normalized contrast / independent nugget metric; not Wald"
  out$sscp$notes<-c(out$sscp$notes,"No inferential SSCP decomposition. Covariance components estimated by bounded REML.")
  out
}

# 07D.4: full-model sampling for attribution, never reuse null draws.
.cov07_profile_draw <- function(x,resample_blocks) {
  pr<-x$profiles; z<-pr
  if(is.null(pr$block)) {
    idx<-unlist(lapply(split(seq_along(pr$ids),pr$A),function(i)i[sample.int(length(i),length(i),replace=TRUE)]),use.names=FALSE)
  } else {
    if(!identical(resample_blocks,TRUE)) stop("Explicit population-of-blocks confirmation required.",call.=FALSE)
    g<-split(seq_along(pr$ids),pr$block); s<-sample.int(length(g),length(g),replace=TRUE)
    idx<-unlist(g[s],use.names=FALSE); z$block<-factor(rep(seq_along(s),lengths(g[s])))
  }
  z$Y<-if(x$route=="splitsplit") pr$Y[idx,,,,drop=FALSE] else pr$Y[idx,,,drop=FALSE]
  z$A<-factor(pr$A[idx],levels=levels(pr$A)); z$ids<-paste0("boot_",seq_along(idx)); dimnames(z$Y)[[1L]]<-z$ids
  list(profiles=z,index=idx)
}
.cov07_strata_refit <- function(x,effect,resample_blocks) {
  if(x$route%in%c("splitplot","splitsplit","repeated")) {
    a<-.cov07_profile_draw(x,resample_blocks); z<-x; z$profiles<-a$profiles
    z$effects<-switch(x$route,splitplot=.split_calculate(z$profiles,x$tol),splitsplit=.splitsplit_calculate(z$profiles,x$tol),repeated=.repeated_calculate(z$profiles,x$tol))
    return(list(model=z,index=a$index,boundary=NA))
  }
  if(x$route=="mixed") {
    f<-x$fit; V<-kronecker(f$S,diag(nrow(x$Y))+f$rho*outer(as.integer(x$cluster),as.integer(x$cluster),"==")); Y<-.cov07_draw(x$X%*%f$coef,V,x$Y)
    z<-cda_agri_mixed(Y,x$X,x$L,x$cluster,x$fixed_ratio,x$upper,x$tol)
    return(list(model=z,index=NULL,boundary=!is.null(z$fit$boundary)&&z$fit$boundary!="interior"))
  }
  if(x$route=="gls") {
    U<-chol(x$V); q<-qr(forwardsolve(t(U),x$X),tol=x$tol); co<-qr.coef(q,forwardsolve(t(U),x$Y)); h<-.strata_get(x,effect)
    Y<-.cov07_draw(x$X%*%co,kronecker(h$E/h$df,x$V),x$Y)
    return(list(model=cda_agri_gls(Y,x$X,x$L,x$V,x$tol),index=NULL,boundary=NA))
  }
  stop("Unsupported complex-design bootstrap route.",call.=FALSE)
}
#' Full-model complex-design bootstrap for canonical attributions
#' @param x A supported cda_agri_strata or cda_agri_covfit object.
#' @param effect Exact effect identifier, or contrast for mixed/GLS/covariance models.
#' @param B Number of attempts, maximum 4999.
#' @param seed Optional reproducible seed.
#' @param n_dims Maximum retained dimensions in reference fit.
#' @param resample_blocks Explicit confirmation of independent sampled complete blocks, not fixed-block conditional inference.
#' @details Split and split-split plots and complete repeated profiles resample whole profiles stratified by between treatment, or complete sampled blocks. Mixed, GLS and nonseparable models simulate from the fitted full model and refit covariance when estimated. Never use null draws for estimation. Stores all attempts, retained axes and boundary flags. Reference geometry may be descriptive. No centroid-only bootstrap or coverage certification.
#' @return A cda_bootstrap compatible with alignment and attribution modules; complete refit ledger and sampling indices.
#' @export
#' @examples
#' set.seed(74)
#' d <- expand.grid(A=letters[1:3],B=1:2,block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+rnorm(nrow(d))
#' d$v <- d$B+rnorm(nrow(d))
#' s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_bootstrap-01: Whole-plot refits
#' b <- cda_agri_bootstrap(s,"A",B=5,seed=7,resample_blocks=TRUE)
#' b$replicate_log
#' # Case cda_agri_bootstrap-02: Subplot refits
#' cda_agri_bootstrap(s,"B",B=5,seed=9,resample_blocks=TRUE)$plan
#' r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_bootstrap-03: Complete repeated profiles
#' cda_agri_bootstrap(r,"time",B=5,seed=3,resample_blocks=TRUE)$replicate_log
cda_agri_bootstrap <- function(x,effect="contrast",B=199L,seed=NULL,n_dims=NULL,resample_blocks=FALSE) {
  .strata_control(B,seed); if(B>4999L) stop("At most 4999 attempts; dense refits may be costly.",call.=FALSE)
  covariance<-inherits(x,"cda_agri_covfit")
  if(covariance) {
    if(!identical(effect,"contrast")) stop("Nonseparable models expose the explicit contrast only.",call.=FALSE)
    ref<-cda_agri_covariance_cda(x,n_dims); scheme<-"full_parametric_nonseparable"
  } else {
    if(!inherits(x,"cda_agri_strata")||!x$route%in%c("splitplot","splitsplit","repeated","mixed","gls")) stop("Unsupported complex design.",call.=FALSE)
    if(x$route%in%c("splitplot","splitsplit","repeated")&&!is.null(x$profiles$block)&&!identical(resample_blocks,TRUE)) stop("Confirm population-of-blocks bootstrap explicitly.",call.=FALSE)
    ref<-cda_agri_stratum_cda(x,effect,n_dims); scheme<-if(x$route%in%c("splitplot","splitsplit","repeated")) if(is.null(x$profiles$block)) "whole_profiles_within_treatment" else "complete_blocks" else paste0("full_parametric_",x$route)
  }
  k<-ncol(ref$canonical$coefficients); if(as.double(B)*length(ref$X)>5e6) stop("Bootstrap storage limit exceeded; reduce B.",call.=FALSE)
  run<-function() lapply(seq_len(B),function(i) {
    idx<-NULL; bd<-NA
    a<-tryCatch({
      if(covariance) {Y<-.cov07_draw(x$X%*%x$fit$coef,x$fit$covariance,x$Y); z<-x; z$Y<-Y; z$fit<-.cov07_refit(x,Y); bd<-length(z$fit$boundary)>0||any(z$fit$min_scaled_component_eigenvalue<1e-7); fb<-cda_agri_covariance_cda(z,k)} else {
        v<-.cov07_strata_refit(x,effect,resample_blocks); idx<-v$index; bd<-v$boundary; fb<-cda_agri_stratum_cda(v$model,effect,k)
      }
      list(fit=fb,reason=NA_character_)
    },error=function(e) list(fit=NULL,reason=conditionMessage(e)))
    a$index<-idx; a$boundary<-bd; a
  })
  a<-if(is.null(seed))run() else .com_semente(run(),seed=seed); ids<-paste0("complex_",seq_len(B)); fits<-stats::setNames(lapply(a,`[[`,"fit"),ids)
  ok<-!vapply(fits,is.null,logical(1)); axes<-vapply(fits,function(f)if(is.null(f))0L else ncol(f$canonical$coefficients),integer(1)); full<-ok&axes==k
  ledger<-data.frame(replicate_id=ids,success=ok,full_axes=full,retained_axes=axes,status=ifelse(!ok,"fit_failed",ifelse(full,"ok","reduced_rank")),reason=vapply(a,`[[`,character(1),"reason"),boundary=vapply(a,`[[`,logical(1),"boundary"),stringsAsFactors=FALSE)
  out<-structure(list(schema_version="07D.4",call=match.call(),reference=ref,fit_spec=list(route=if(covariance)"nonseparable" else x$route,effect=effect,assumptions=x$assumptions,scope="complex attribution only"),scheme=scheme,seed=seed,rng_kind=RNGkind(),
    plan=list(index=stats::setNames(lapply(a,`[[`,"index"),ids),sampling_unit=scheme),requested_R=B,successful_R=sum(ok),full_axes_R=sum(full),failures_R=sum(!ok),replicate_log=ledger,fits=fits,
    spectra=stats::setNames(lapply(fits,function(f)if(is.null(f))NULL else cda_spectral(f)$table),ids),aligned=FALSE,keep_fits=TRUE,parallel=FALSE),class="cda_bootstrap")
  if(any(!full)) warning("Some complex refits failed or lost dimensions; inspect ledger.",call.=FALSE)
  out
}
#' Aligned attribution and pointwise intervals for complex designs
#' @param bootstrap Object returned by cda_agri_bootstrap.
#' @param methods Applicable attribution families; Singh and Mahalanobis centroid families are excluded.
#' @param level Pointwise confidence level.
#' @param interval Percentile, basic, or normal with bias correction.
#' @param min_valid Minimum number of usable replicates.
#' @param min_fraction Minimum fraction of usable replicates.
#' @param min_tail Minimum expected draws in each tail.
#' @param ... Arguments to cda_bootstrap_importance, including alignment thresholds and coalition criterion.
#' @details Reuses fixed-reference metric matching and sign correction; near ties and rejected axes remain missing. Subspace diagnostics and rank ledger are retained. Recomputes each estimand using the same selected geometry. Pointwise intervals conditional on usable draws; no BCa, simultaneous coverage or formal false-discovery control. For nonseparable models, attribution refers only to the explicit descriptive geometry.
#' @return List of aligned cda_bootstrap_importance object, interval table, scheme and geometry label.
#' @export
#' @examples
#' set.seed(74)
#' d <- expand.grid(A=letters[1:3],B=1:2,block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+rnorm(nrow(d))
#' d$v <- d$B+rnorm(nrow(d))
#' s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
#' b <- cda_agri_bootstrap(s,"A",B=9,seed=7,resample_blocks=TRUE)
#' # Case cda_agri_bootstrap_importance-01: DRC default validity gate
#' a <- cda_agri_bootstrap_importance(b,methods="drc")
#' a$intervals
#' # Case cda_agri_bootstrap_importance-02: Loss illustrative intervals
#' cda_agri_bootstrap_importance(b,methods="loss",level=.8,min_valid=3,min_tail=1)$intervals
#' # Case cda_agri_bootstrap_importance-03: Shapley ledger
#' cda_agri_bootstrap_importance(b,methods="shapley",min_valid=3,min_tail=1,level=.8)$importance$method_log
cda_agri_bootstrap_importance <- function(bootstrap,methods=c("coefficients","structure","potency","drc","loss"),level=.95,interval=c("percentile","basic","normal"),min_valid=100L,min_fraction=.8,min_tail=5L,...) {
  if(!inherits(bootstrap,"cda_bootstrap")||!identical(bootstrap$schema_version,"07D.4")) stop("Use cda_agri_bootstrap first.",call.=FALSE)
  if(any(methods%in%c("singh","mahalanobis"))) stop("Centroid-only methods are not defined for these effect geometries.",call.=FALSE)
  z<-cda_bootstrap_importance(bootstrap,methods=methods,...); ci<-cda_bootstrap_intervals(z,level,match.arg(interval),min_valid,min_fraction,min_tail)
  label<-if(identical(bootstrap$fit_spec$route,"nonseparable")) "descriptive design-normalized contrast / nugget metric, not Wald decomposition" else "selected experimental H/E stratum"
  if(!identical(bootstrap$fit_spec$route,"nonseparable")) {ci$estimand<-paste(ci$estimand,label,sep="; "); z$point$estimand<-paste(z$point$estimand,label,sep="; ")}
  list(importance=z,intervals=ci,geometry=label,scheme=bootstrap$scheme,interpretation="Full-model resampling; pointwise conditional intervals. No coverage certification or multiplicity adjustment.")
}
