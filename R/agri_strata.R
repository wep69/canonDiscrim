# Complex agricultural designs: distinct independent coordinates for each error stratum.
# No row-wise resampling of dependent observations.
.strata_cols <- function(data, responses, roles) {
  if (!is.data.frame(data) || !nrow(data) || anyDuplicated(names(data)) ||
      !is.character(responses) || length(responses)<2L || !is.character(roles) ||
      anyNA(c(responses,roles)) || anyDuplicated(c(responses,roles)) ||
      !all(c(responses,roles)%in%names(data))) stop("Invalid data or overlapping column roles.",call.=FALSE)
  if(anyNA(data[,c(responses,roles),drop=FALSE]) ||
     !all(vapply(data[responses],function(z) is.numeric(z)&&is.null(dim(z))&&all(is.finite(z)),logical(1)))) stop("Complete finite numeric responses required; no deletion.",call.=FALSE)
  for(nm in roles) if(!is.atomic(data[[nm]])||!is.null(dim(data[[nm]]))||is.numeric(data[[nm]])&&any(!is.finite(data[[nm]]))) stop("Invalid design codes.",call.=FALSE)
}
.strata_flag <- function(z) identical(z,TRUE)
.strata_factor <- function(z) { f<-factor(z); if(nlevels(f)<2L) stop("At least two levels required.",call.=FALSE); f }
.strata_q <- function(X,tol) {
  q<-qr(X,tol=tol); if(q$rank!=ncol(X)||nrow(X)<=q$rank) stop("Rank-deficient design or no residual degrees of freedom.",call.=FALSE); q
}
.strata_he <- function(Y,X,L,tol) {
  q<-.strata_q(X,tol); df<-nrow(X)-q$rank
  if(!is.matrix(L)||ncol(L)!=ncol(X)||!nrow(L)||any(!is.finite(L))||qr(t(L),tol=tol)$rank!=nrow(L)) stop("Independent finite contrast rows required.",call.=FALSE)
  Z<-forwardsolve(t(qr.R(q)),t(L[,q$pivot,drop=FALSE])); U<-chol(crossprod(Z))
  D<-L%*%qr.coef(q,Y); H<-crossprod(forwardsolve(t(U),D)); E<-crossprod(qr.resid(q,Y))
  dimnames(H)<-dimnames(E)<-list(colnames(Y),colnames(Y))
  list(H=H,E=E,hdf=nrow(L),df=df)
}
.strata_result <- function(H,E,hdf,df,label,stratum,Y) {
  dimnames(H)<-dimnames(E)<-list(colnames(Y),colnames(Y))
  list(H=.sym(H),E=.sym(E),hdf=hdf,df=df,label=label,stratum=stratum,Y=Y)
}
# Return one complete unit-by-within-level profile, in deterministic level order.
.strata_profiles <- function(data,responses,between,within,unit,block,tol) {
  .sscp_tol(tol); if(any(lengths(list(between,within,unit))!=1L)||(!is.null(block)&&length(block)!=1L)) stop("Each design role must name one column.",call.=FALSE)
  .strata_cols(data,responses,c(between,within,unit,block))
  A<-.strata_factor(data[[between]]); B<-.strata_factor(data[[within]])
  # Unit ID must be globally unique across blocks (explicitly composite if needed).
  U<-factor(data[[unit]]); ids<-levels(U); w<-length(ids); b<-nlevels(B); p<-length(responses)
  ix<-split(seq_len(nrow(data)),U); ai<-bi<-integer(w); Y<-array(NA_real_,c(w,b,p),dimnames=list(ids,levels(B),responses)); index<-matrix(NA_integer_,w,b)
  bl<-if(is.null(block)) NULL else .strata_factor(data[[block]])
  for(i in seq_len(w)) {
    z<-ix[[i]]; if(length(z)!=b||anyDuplicated(B[z])||length(unique(A[z]))!=1L||(!is.null(bl)&&length(unique(bl[z]))!=1L)) stop("Each unit must have one complete profile, constant between treatment and block.",call.=FALSE)
    z<-z[match(levels(B),as.character(B[z]))]; index[i,]<-z; ai[i]<-as.integer(A[z[1L]])
    if(!is.null(bl)) bi[i]<-as.integer(bl[z[1L]])
    Y[i,,]<-as.matrix(data[z,responses,drop=FALSE])
  }
  a<-factor(levels(A)[ai],levels=levels(A)); blockf<-if(is.null(bl)) NULL else factor(levels(bl)[bi],levels=levels(bl))
  if(any(table(a)<2L)) stop("At least two independent units per between level required.",call.=FALSE)
  if(!is.null(blockf)&&any(table(blockf,a)!=1L)) stop("Complete blocks with one independent unit per between treatment required.",call.=FALSE)
  C<-stats::contr.helmert(b); C<-sweep(C,2,sqrt(colSums(C^2)),"/")
  list(Y=Y,A=a,block=blockf,C=C,index=index,ids=ids,levels=levels(B),responses=responses)
}
.strata_between <- function(pr) {
  X<-cbind(intercept=1,stats::contr.sum(levels(pr$A))[as.integer(pr$A),,drop=FALSE]); a<-ncol(X)
  if(!is.null(pr$block)) X<-cbind(X,stats::contr.sum(levels(pr$block))[as.integer(pr$block),,drop=FALSE])
  list(X=X,a=a)
}
.strata_transform <- function(pr) {
  w<-length(pr$ids); b<-length(pr$levels); p<-length(pr$responses)
  M<-matrix(0,w,p,dimnames=list(pr$ids,pr$responses)); Z<-array(0,c(w,b-1L,p))
  for(i in seq_len(w)) { y<-matrix(pr$Y[i,,],b,p); M[i,]<-colSums(y)/sqrt(b); Z[i,,]<-crossprod(pr$C,y) }
  list(M=M,Z=Z)
}
.split_calculate <- function(pr,tol) {
  t<-.strata_transform(pr); x<-.strata_between(pr); w<-nrow(t$M); b<-length(pr$levels); p<-ncol(t$M)
  q<- .strata_he(t$M,x$X,diag(ncol(x$X))[seq.int(2L,x$a),,drop=FALSE],tol)
  # B contrasts in independent orthonormal subplot coordinates; A-by-coordinate
  # is the full subplot mean model. Block-by-B is deliberately pooled into E_B.
  XB<-x$X[,seq_len(x$a),drop=FALSE]; X<-kronecker(diag(b-1L),XB)
  Z<-do.call(rbind,lapply(seq_len(b-1L),function(j) matrix(t$Z[,j,],w,p,dimnames=list(NULL,pr$responses))))
  ib<-1L+(seq_len(b-1L)-1L)*x$a; L<-diag(ncol(X))
  hb<-.strata_he(Z,X,L[ib,,drop=FALSE],tol); hab<-.strata_he(Z,X,L[-ib,,drop=FALSE],tol)
  raw<-matrix(pr$Y,nrow=w*b,ncol=p,dimnames=list(NULL,pr$responses))
  list(A=.strata_result(q$H,q$E,q$hdf,q$df,"A","whole_plot",t$M),
       B=.strata_result(hb$H,hb$E,hb$hdf,hb$df,"B","subplot",raw),
       `A:B`=.strata_result(hab$H,hab$E,hab$hdf,hab$df,"A:B","subplot",raw))
}
#' Balanced split-plot hypotheses with two error strata
#' @param data Complete long-format data.
#' @param responses Numeric response names (at least two).
#' @param whole,sub Whole-plot and subplot treatment column names.
#' @param unit Globally unique whole-plot ID column.
#' @param block Optional complete block column; NULL for CRD whole plots.
#' @param tol Numerical tolerance.
#' @return cda_agri_strata with A, B, A:B H/E matrices and degrees of freedom.
#' @details Balanced whole-plot replication required. Independent whole plots
#' conditional on additive blocks; Gaussian random intercepts and independent
#' homoscedastic subplot errors with arbitrary common response covariance.
#' No block-by-subplot systematic effects. Subplot error pools all block interactions.
#' Split-plot A uses sqrt(b) times whole-plot means. Random effects covariance
#' moments are unconstrained and may be indefinite; never silently truncated.
#' @export
#' @examples
#' set.seed(707)
#' d <- expand.grid(A=letters[1:3],B=1:3,block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
#' d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
#' d$w <- d$B+rnorm(nrow(d))
#'
#' # Case cda_agri_splitplot-01: Two error strata in randomized complete blocks
#' s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
#' s$effects$A$df
#'
#' # Case cda_agri_splitplot-02: Completely randomized whole plots
#' cda_agri_splitplot(d,c("y","v"),"A","B","unit")$variance_components
#'
#' # Case cda_agri_splitplot-03: Three correlated responses in the blocked design
#' cda_agri_splitplot(d,c("y","v","w"),"A","B","unit","block")$effects$B$E
cda_agri_splitplot <- function(data,responses,whole,sub,unit,block=NULL,tol=1e-10) {
  pr<-.strata_profiles(data,responses,whole,sub,unit,block,tol)
  if(length(unique(as.integer(table(pr$A))))!=1L) stop("Balanced whole-plot replication required.",call.=FALSE)
  h<-.split_calculate(pr,tol); b<-length(pr$levels)
  S<-h$B$E/h$B$df; G<-(h$A$E/h$A$df-S)/b
  structure(list(route="splitplot",effects=h,profiles=pr,tol=tol,
     roles=list(between=whole,within=sub,unit=unit,block=block),
     variance_components=list(subplot=S,whole_plot_intercept=G,whole_plot_psd=.sscp_matrix_diagnostic(G,tol)$positive_semidefinite,estimator="unconstrained method of moments"),
     assumptions="Balanced complete split plot; additive fixed block effects; independent Gaussian whole-plot random intercepts and common independent subplot errors; no block-by-subplot systematic effects."),class="cda_agri_strata")
}
#' Complete-profile multivariate repeated measures
#' @param data Complete long-format data.
#' @param responses Numeric response names.
#' @param between Between-unit treatment column.
#' @param time Within-unit occasion column.
#' @param unit Globally unique subject/experimental-unit ID column.
#' @param block Optional complete block column.
#' @param tol Numerical tolerance.
#' @return cda_agri_strata with between, time and between:time hypotheses.
#' @details Orthogonal time contrasts are stacked as response columns (not rows).
#' No sphericity assumption; independent complete profiles with common arbitrary
#' covariance and Gaussian errors conditional on fixed block effects. Within-time
#' block interactions are included as nuisance effects when blocks are supplied.
#' Time effect is an equal-treatment marginal hypothesis; time is categorical.
#' @export
#' @examples
#' set.seed(707)
#' d <- expand.grid(A=letters[1:3],B=1:3,block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
#' d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
#' d$w <- d$B+rnorm(nrow(d))
#'
#' # Case cda_agri_repeated-01: Complete blocked profiles; time contrast
#' cda_agri_repeated(d,c("y","v"),"A","B","unit","block")$effects$time$hdf
#'
#' # Case cda_agri_repeated-02: Independent profiles without blocks
#' cda_agri_repeated(d,c("y","v"),"A","B","unit")$effects$between$df
#'
#' # Case cda_agri_repeated-03: Two occasions retained for every unit
#' dd <- subset(d,B == 1 | B == 3)
#' cda_agri_repeated(dd,c("y","v"),"A","B","unit","block")$effects[["between:time"]]$E
cda_agri_repeated <- function(data,responses,between,time,unit,block=NULL,tol=1e-10) {
  pr<-.strata_profiles(data,responses,between,time,unit,block,tol)
  h<-.repeated_calculate(pr,tol)
  structure(list(route="repeated",effects=h,profiles=pr,tol=tol,
    roles=list(between=between,within=time,unit=unit,block=block),
    assumptions="Independent complete Gaussian profiles conditional on fixed effects; common arbitrary profile covariance; no sphericity; sufficient independent units for full-rank transformed covariance."),class="cda_agri_strata")
}
.repeated_calculate <- function(pr,tol) {
  t<-.strata_transform(pr); x<-.strata_between(pr); w<-nrow(t$M); p<-ncol(t$M); b<-length(pr$levels)
  Z<-do.call(cbind,lapply(seq_len(b-1L),function(j) matrix(t$Z[,j,],w,p)))
  colnames(Z)<-unlist(lapply(seq_len(b-1L),function(j) paste0(pr$responses,"__timeC",j)),use.names=FALSE)
  rownames(Z)<-pr$ids; if(anyDuplicated(colnames(Z))) stop("Nonunique transformed response labels.",call.=FALSE)
  L<-diag(ncol(x$X)); la<-L[seq.int(2L,x$a),,drop=FALSE]
  qa<-.strata_he(t$M,x$X,la,tol); qb<-.strata_he(Z,x$X,L[1L,,drop=FALSE],tol); qab<-.strata_he(Z,x$X,la,tol)
  list(between=.strata_result(qa$H,qa$E,qa$hdf,qa$df,"between","unit_average",t$M),
       time=.strata_result(qb$H,qb$E,qb$hdf,qb$df,"time","within_unit_contrast_response",Z),
       `between:time`=.strata_result(qab$H,qab$E,qab$hdf,qab$df,"between:time","within_unit_contrast_response",Z))
}
.strata_get <- function(x,effect) {
  if(!inherits(x,"cda_agri_strata")||length(effect)!=1L||is.na(effect)||!effect%in%names(x$effects)) stop("Select one effect from names(x$effects).",call.=FALSE)
  x$effects[[effect]]
}

# Separable random-intercept model: Cov(vec(Y)) = Sigma %x% (I + rho ZZ').
# Whitening uses cluster means, not an explicit n x n inverse.
.mixed_whiten <- function(M,cl,rho) {
  out<-M
  for(i in split(seq_len(nrow(M)),cl)) {
    a<-1-1/sqrt(1+rho*length(i)); out[i,]<-sweep(M[i,,drop=FALSE],2,a*colMeans(M[i,,drop=FALSE]),"-")
  }; out
}
.mixed_fit <- function(Y,X,cl,rho,upper,tol) {
  eval_fit<-function(r) {
    Xw<-.mixed_whiten(X,cl,r); Yw<-.mixed_whiten(Y,cl,r); q<-.strata_q(Xw,tol)
    df<-nrow(X)-q$rank; E<-crossprod(qr.resid(q,Yw)); S<-E/df
    u<-.importance_equilibrate(S,tol); logS<-2*sum(log(u$scale))+2*sum(log(diag(u$U)))
    objective<-ncol(Y)*(sum(log1p(r*as.numeric(table(cl))))+2*sum(log(abs(diag(qr.R(q))))))+df*logS
    list(rho=r,objective=objective,Xw=Xw,Yw=Yw,coef=qr.coef(q,Yw),S=S,df=df)
  }
  if(!is.null(rho)) return(eval_fit(rho))
  # REML covariance ratio identifiable only if residualized ZZ' is not scalar I.
  q0<-.strata_q(X,tol); d0<-nrow(X)-q0$rank
  Z<-outer(as.integer(cl),seq_len(nlevels(cl)),"==")*1
  v<-svd(qr.resid(q0,Z),nu=0,nv=0)$d^2
  vmax<-max(v); vmin<-if(length(v)<d0) 0 else sort(v,decreasing=TRUE)[d0]
  if(vmax<=tol*max(as.numeric(table(cl)))||vmax-vmin<=tol*vmax) stop("Random-intercept ratio is not identifiable on the residual subspace.",call.=FALSE)
  # Grid plus local bounded searches; compare both endpoints. Report boundary.
  grid<-seq(0,log1p(upper),length.out=25L)
  vals<-vapply(grid,function(z) eval_fit(expm1(z))$objective,numeric(1))
  cand<-c(0,upper,expm1(grid[which.min(vals)]))
  for(j in seq.int(2L,length(grid)-1L)) if(vals[j]<=vals[j-1L]&&vals[j]<=vals[j+1L]) {
    opt<-stats::optimize(function(z)eval_fit(expm1(z))$objective,c(grid[j-1L],grid[j+1L]),tol=1e-8)
    cand<-c(cand,expm1(opt$minimum))
  }
  # Also search intervals adjacent to endpoints; a minimum near zero can be missed by a coarse grid.
  for(j in c(1L,length(grid)-1L)) {
    opt<-stats::optimize(function(z)eval_fit(expm1(z))$objective,grid[j+c(0L,1L)],tol=1e-8)
    cand<-c(cand,expm1(opt$minimum))
  }
  fs<-lapply(cand,eval_fit); ans<-fs[[which.min(vapply(fs,`[[`,numeric(1),"objective"))]]
  ans$boundary<-if(ans$rho<=1e-7) "zero" else if(ans$rho>=upper*(1-1e-6)) "upper" else "interior"
  ans
}
#' Multivariate separable random-intercept model with REML or fixed variance ratio
#' @param y Finite numeric response matrix (rows are observations).
#' @param X Full-rank numeric fixed-effect design matrix, with explicit intercept if desired.
#' @param contrast Independent named contrast rows of fixed coefficients (columns named as X).
#' @param cluster Independent cluster identifiers, one per observation.
#' @param variance_ratio Known nonnegative random-intercept/residual covariance ratio;
#' NULL estimates a common ratio by profile REML.
#' @param upper Upper bound for REML ratio search.
#' @param tol Numerical tolerance.
#' @return cda_agri_strata object with one fixed-effect hypothesis and covariance diagnostics.
#' @details Random intercept covariance is rho times the common residual response
#' covariance, not an unrestricted multivariate random-effect covariance. Conditional
#' exact null simulation is available only for a truly known ratio. Estimated ratios
#' require the refitted parametric null bootstrap. No random slopes or nested/crossed
#' random effects, heterogeneous residual covariance, or automatic missing-data handling.
#' @export
#' @examples
#' set.seed(708)
#' cl <- rep(1:16,each=3); X <- cbind(intercept=1,treatment=rep(rep(0:1,each=8),each=3))
#' Y <- cbind(y=X[,2]+rnorm(48),v=2*X[,2]+rnorm(48)) + matrix(rnorm(32),16,2)[cl,]
#' L <- c(intercept=0,treatment=1)
#' # Case cda_agri_mixed-01: Fixed variance ratio
#' m <- cda_agri_mixed(Y,X,L,cl,variance_ratio=.5)
#' m$variance_components
#' # Case cda_agri_mixed-02: Zero variance ratio
#' cda_agri_mixed(Y,X,L,cl,variance_ratio=0)$effects$contrast$H
#' # Case cda_agri_mixed-03: Estimated variance ratio
#' cda_agri_mixed(Y,X,L,cl)$variance_components
cda_agri_mixed <- function(y,X,contrast,cluster,variance_ratio=NULL,upper=1e4,tol=1e-10) {
  .sscp_tol(tol); Y<-as.matrix(y); X<-as.matrix(X)
  if(!is.numeric(Y)||!is.numeric(X)||ncol(Y)<2L||nrow(Y)!=nrow(X)||ncol(X)<2L||any(!is.finite(Y))||any(!is.finite(X))) stop("Finite numeric Y and X with compatible rows required.",call.=FALSE)
  if(is.null(colnames(Y))) colnames(Y)<-paste0("Y",seq_len(ncol(Y)))
  if(anyNA(colnames(Y))||anyDuplicated(colnames(Y))||is.null(colnames(X))||anyNA(colnames(X))||anyDuplicated(colnames(X))||any(!nzchar(colnames(X)))) stop("Unique response and fixed-design column names required.",call.=FALSE)
  if(!is.atomic(cluster)||!is.null(dim(cluster))||length(cluster)!=nrow(Y)||anyNA(cluster)||is.numeric(cluster)&&any(!is.finite(cluster))) stop("Complete cluster IDs required.",call.=FALSE)
  cl<-factor(cluster); if(nlevels(cl)<2L||all(table(cl)==1L)) stop("At least two independent clusters and replicated cluster observations required.",call.=FALSE)
  if(is.numeric(contrast)&&is.null(dim(contrast))) contrast<-matrix(contrast,1L,dimnames=list(NULL,names(contrast)))
  if(!is.matrix(contrast)||!is.numeric(contrast)||any(!is.finite(contrast))||!nrow(contrast)||nrow(contrast)>=ncol(X)||anyDuplicated(colnames(contrast))||!setequal(colnames(contrast),colnames(X))) stop("Independent named contrast rows; null must retain at least one fixed coefficient.",call.=FALSE)
  L<-contrast[,colnames(X),drop=FALSE]; if(qr(t(L),tol=tol)$rank!=nrow(L)) stop("Contrast rows must be independent.",call.=FALSE)
  q<-.strata_q(X,tol); if(nrow(X)-q$rank<ncol(Y)) stop("Insufficient residual df for multivariate covariance.",call.=FALSE)
  scalar<-function(z) is.numeric(z)&&length(z)==1L&&is.finite(z)
  if(!scalar(upper)||upper<=0||!is.null(variance_ratio)&&(!scalar(variance_ratio)||variance_ratio<0)) stop("Invalid ratio or search bound.",call.=FALSE)
  f<-.mixed_fit(Y,X,cl,variance_ratio,upper,tol)
  h<-.strata_he(f$Yw,f$Xw,L,tol); h<-.strata_result(h$H,h$E,h$hdf,h$df,"contrast","GLS_whitened",Y)
  structure(list(route="mixed",effects=list(contrast=h),tol=tol,Y=Y,X=X,L=L,cluster=cl,
    fixed_ratio=variance_ratio,upper=upper,fit=f,variance_components=list(residual=f$S,random_intercept=f$rho*f$S,ratio=f$rho,boundary=if(is.null(variance_ratio)) f$boundary else "fixed",estimator=if(is.null(variance_ratio)) "profile REML" else "known ratio GLS"),
    assumptions="Independent Gaussian clusters; common separable covariance Sigma x (I + rho ZZ'); fixed design; no random slopes; estimated-ratio tests require refitting."),class="cda_agri_strata")
}

#' Canonical description of a selected experimental error stratum
#' @param x cda_agri_strata object.
#' @param effect Exact effect ID from names(x$effects).
#' @param n_dims Maximum retained dimensions.
#' @return Native term-compatible CDA fit; use cda_agri_stratum_test for inference.
#' @details The H/E geometry is effect-specific. Global T is the raw descriptive
#' scatter of the stored observations (sqrt(b)-scaled whole-unit means, subplot observations,
#' transformed response profiles or raw mixed-model responses). It is not H+E.
#' No adjusted centroids, row-wise bootstrap, or classical one-way root tests.
#' @export
#' @examples
#' set.seed(707)
#' d <- expand.grid(A=letters[1:3], B=1:3, block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
#' d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
#' s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_stratum_cda-01: Whole-plot DRC
#' cda_drc(cda_agri_stratum_cda(s,"A"))
#' # Case cda_agri_stratum_cda-02: Subplot residual matrix
#' cda_sscp(cda_agri_stratum_cda(s,"B"))$observed$E
#' r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_stratum_cda-03: Repeated time contrast
#' cda_importance(cda_agri_stratum_cda(r,"time"),"drc")
cda_agri_stratum_cda <- function(x,effect,n_dims=NULL) {
  h<-.strata_get(x,effect); Y<-h$Y
  T<-crossprod(sweep(Y,2,colMeans(Y),"-")); dimnames(T)<-dimnames(h$E)
  # No invented full-model H: not generally defined in the raw T geometry.
  d<-list(E=h$E,T=T,H_model=NULL,Y=Y,df=h$df,X=matrix(numeric(),0,0))
  out<-.make_term_fit(NULL,d,h$H,h$hdf,h$label,"stratum",n_dims,x$tol,match.call())
  out$data_info$method_used<-"stratum_he"; out$sscp$method<-"stratum_he"
  out$sscp$observed$source<-paste("selected H/E:",h$stratum,"; T: raw descriptive scatter")
  out$sscp$geometry$source<-paste(x$route,h$stratum,"selected H/E; not a one-way fit")
  out$sscp$notes<-c(x$assumptions,"H+E is effect-specific; T is raw descriptive scatter, not the selected H+E.","Canonical scores are descriptive projections, not independent residual coordinates.")
  out$audit<-data.frame(step="hypothesis",decision=h$stratum,reason=x$assumptions,severity="info")
  out$complex_design<-list(route=x$route,effect=effect,stratum=h$stratum,assumptions=x$assumptions)
  out$algorithm_version<-"cda-stratum-07D.1"; out
}

.strata_control <- function(B,seed) {
  if(!is.numeric(B)||length(B)!=1L||!is.finite(B)||B<1||B>1000000||B!=floor(B)) stop("B must be an integer in 1:1000000.",call.=FALSE)
  if(!is.null(seed)&&(!is.numeric(seed)||length(seed)!=1L||!is.finite(seed)||seed!=floor(seed)||abs(seed)>.Machine$integer.max)) stop("Invalid seed.",call.=FALSE)
}
.mixed_null <- function(x) {
  Q<-qr.Q(qr(t(x$L),tol=x$tol),complete=TRUE); K<-Q[,seq.int(nrow(x$L)+1L,ncol(x$X)),drop=FALSE]; X0<-x$X%*%K
  f0<-.mixed_fit(x$Y,X0,x$cluster,x$fixed_ratio,x$upper,x$tol)
  list(mean=X0%*%f0$coef,S=f0$S,rho=f0$rho,boundary=f0$boundary)
}
.mixed_draw <- function(x,nul) {
  p<-ncol(x$Y); n<-nrow(x$Y); U<-chol(nul$S)
  Y<-nul$mean+matrix(stats::rnorm(n*p),n,p)%*%U
  if(nul$rho>0) Y<-Y+sqrt(nul$rho)*(matrix(stats::rnorm(nlevels(x$cluster)*p),nlevels(x$cluster),p)%*%U)[as.integer(x$cluster),,drop=FALSE]
  colnames(Y)<-colnames(x$Y)
  f<-.mixed_fit(Y,x$X,x$cluster,x$fixed_ratio,x$upper,x$tol)
  h<-.strata_he(f$Yw,f$Xw,x$L,x$tol); h$ratio<-f$rho; h$boundary<-if(is.null(x$fixed_ratio)) f$boundary else "fixed"; h
}
.split_randomize <- function(pr,effect) {
  if(effect=="A") {
    groups<-if(is.null(pr$block)) list(seq_along(pr$ids)) else split(seq_along(pr$ids),pr$block)
    for(i in groups) pr$Y[i,,]<-pr$Y[i[sample.int(length(i))],,,drop=FALSE]
  } else for(i in seq_along(pr$ids)) pr$Y[i,,]<-pr$Y[i,sample.int(length(pr$levels)),,drop=FALSE]
  pr
}
#' Inference using the correct complex-design error stratum
#' @param x cda_agri_strata object.
#' @param effect Effect ID.
#' @param method Classical Pillai, covariance-free Gaussian null, split-plot
#' randomization, or refitted parametric null bootstrap for a mixed model.
#' @param statistic Multivariate criterion.
#' @param B Number of draws.
#' @param seed Optional integer seed.
#' @param randomized Confirm actual two- or three-stage split-plot randomization.
#' @return Test, p-value, degrees of freedom, null draws and assumptions.
#' @details A randomization tests the sharp null of no A effect at any B;
#' B randomization tests no B effect at any higher/lower treatment; C uses the
#' analogous sharp null within subplots. Interaction-only randomization
#' is not authorized. Time labels are never permuted. Mixed REML null bootstrap
#' estimates ratio and response covariance under the restricted null and refits
#' the full model for every draw; p-values are approximate, not exact. Failed
#' draws stop rather than change the simulated null distribution.
#' @export
#' @examples
#' set.seed(707)
#' d <- expand.grid(A=letters[1:3], B=1:3, block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
#' d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
#' s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_stratum_test-01: Whole-plot classical test
#' cda_agri_stratum_test(s,"A")
#' # Case cda_agri_stratum_test-02: Subplot Gaussian Wilks
#' cda_agri_stratum_test(s,"B","gaussian","Wilks",B=19,seed=1)
#' r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_stratum_test-03: Repeated time test
#' cda_agri_stratum_test(r,"time")
cda_agri_stratum_test <- function(x,effect,method=c("classical","gaussian","randomization","parametric"),statistic=c("Pillai","Wilks","Hotelling-Lawley","Roy"),B=999L,seed=NULL,randomized=FALSE) {
  h<-.strata_get(x,effect); method<-match.arg(method); statistic<-match.arg(statistic); tol<-x$tol
  if(x$route=="mixed"&&is.null(x$fixed_ratio)&&method!="parametric") stop("Estimated covariance requires refitted parametric null bootstrap.",call.=FALSE)
  if(method=="parametric"&&x$route!="mixed") stop("Parametric refitting is for the separable mixed model.",call.=FALSE)
  randomized_effects<-if(x$route=="splitsplit") c("A","B","C") else c("A","B")
  if(method=="randomization"&&(!x$route%in%c("splitplot","splitsplit")||!effect%in%randomized_effects||!.strata_flag(randomized))) stop("Only A or B (or C in split-split) sharp-null split-plot randomization with explicit protocol confirmation.",call.=FALSE)
  p<-nrow(h$E); if(h$df<p) stop("Insufficient independent residual df for this response space.",call.=FALSE)
  obs<-.agri_stat(h$H,h$E,statistic,tol); F<-df1<-df2<-NA_real_; draws<-numeric(); hits<-NA_integer_; nul<-NULL; refit<-NULL
  if(method=="classical") {
    if(statistic!="Pillai") stop("Classical F route uses Pillai only.",call.=FALSE)
    s<-min(p,h$hdf); df1<-s*(abs(p-h$hdf)+s); df2<-s*(h$df-p+s)
    if(df2<=0||obs>=s) stop("Undefined Pillai F approximation.",call.=FALSE)
    F<-(df2/df1)*obs/(s-obs); pv<-stats::pf(F,df1,df2,lower.tail=FALSE)
  } else {
    .strata_control(B,seed)
    if(method=="parametric") nul<-.mixed_null(x)
    run<-function() lapply(seq_len(B),function(i) {
      v<-switch(method,gaussian=list(H=crossprod(matrix(stats::rnorm(h$hdf*p),h$hdf,p)),E=crossprod(matrix(stats::rnorm(h$df*p),h$df,p))),
                randomization=if(x$route=="splitsplit") .splitsplit_calculate(.splitsplit_randomize(x$profiles,effect),tol)[[effect]] else .split_calculate(.split_randomize(x$profiles,effect),tol)[[effect]],parametric=.mixed_draw(x,nul))
      list(value=.agri_stat(v$H,v$E,statistic,tol),ratio=v$ratio,boundary=v$boundary)
    })
    sims<-if(is.null(seed)) run() else .com_semente(run(),seed=seed)
    draws<-vapply(sims,`[[`,numeric(1),"value")
    if(method=="parametric") refit<-data.frame(replicate=seq_len(B),ratio=vapply(sims,`[[`,numeric(1),"ratio"),boundary=vapply(sims,`[[`,character(1),"boundary"))
    hits<-sum(draws>=obs-tol*max(1,abs(obs))); pv<-(1+hits)/(B+1)
  }
  list(route=x$route,effect=effect,stratum=h$stratum,method=method,statistic=statistic,value=if(statistic=="Wilks") exp(-obs) else obs,
    test_value=obs,p_value=pv,F=F,df1=df1,df2=df2,hypothesis_df=h$hdf,residual_df=h$df,response_dimension=p,
    null_draws=draws,B=length(draws),exceedances=hits,seed=seed,null_fit=nul,refit_diagnostics=refit,assumptions=x$assumptions,
    interpretation=switch(method,classical="Pointwise Pillai F approximation under model assumptions.",gaussian="Covariance-free Wishart null under model assumptions and known geometry.",randomization=if(effect=="A") "Sharp null: no A effect at any lower treatment combination; whole profiles permuted within blocks or across CRD units." else if(effect=="B") "Sharp null: no B effect at any A (and C if present); subplot profiles permuted within whole plots." else "Sharp null: no C effect at any A or B; sub-subplot labels permuted within subplots.",parametric="Approximate restricted-null parametric bootstrap with full covariance refit for estimated ratio."))
}

#' Design-preserving bootstrap for split plots and repeated profiles
#' @param x Split-plot, split-split-plot or repeated-profile cda_agri_strata object.
#' @param effect Selected effect ID.
#' @param B Number of attempts.
#' @param seed Optional integer seed.
#' @param statistic Discriminant criterion.
#' @param resample_blocks Confirm that complete blocks are independent sampling units
#' from a target block population; required for a block bootstrap.
#' @return Descriptive bootstrap draws, complete sampling indices and failure ledger.
#' @details Resamples independent whole profiles stratified by between treatment in
#' CRD, or entire blocks in RCBD. No observation-level resampling. Block bootstrap
#' targets a population of blocks, not inference conditional on fixed blocks.
#' No automatic axis-wise intervals or significance tests. Failures are retained.
#' @export
#' @examples
#' set.seed(707)
#' d <- expand.grid(A=letters[1:3], B=1:3, block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$y <- as.integer(factor(d$A))+d$B+rnorm(nrow(d))
#' d$v <- as.integer(factor(d$A))*d$B+rnorm(nrow(d))
#' s <- cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_strata_bootstrap-01: Whole-plot block bootstrap
#' cda_agri_strata_bootstrap(s,"A",B=9,seed=1,resample_blocks=TRUE)$ledger
#' # Case cda_agri_strata_bootstrap-02: Subplot block bootstrap
#' cda_agri_strata_bootstrap(s,"B",B=9,seed=2,resample_blocks=TRUE)$draws
#' r <- cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
#' # Case cda_agri_strata_bootstrap-03: Repeated complete profiles
#' cda_agri_strata_bootstrap(r,"time",B=9,seed=3,resample_blocks=TRUE)$ledger
cda_agri_strata_bootstrap <- function(x,effect,B=999L,seed=NULL,statistic=c("Pillai","Wilks","Hotelling-Lawley","Roy"),resample_blocks=FALSE) {
  h<-.strata_get(x,effect); .strata_control(B,seed); statistic<-match.arg(statistic)
  if(!x$route%in%c("splitplot","splitsplit","repeated")) stop("Use the mixed model parametric null test; this is a profile bootstrap.",call.=FALSE)
  pr<-x$profiles; tol<-x$tol; obs<-.agri_stat(h$H,h$E,statistic,tol)
  if(!is.null(pr$block)&&!identical(resample_blocks,TRUE)) stop("Confirm population-of-blocks target with resample_blocks=TRUE.",call.=FALSE)
  run<-function() lapply(seq_len(B),function(b) {
    z<-pr
    if(is.null(pr$block)) {
      idx<-unlist(lapply(split(seq_along(pr$ids),pr$A),function(i)i[sample.int(length(i),length(i),replace=TRUE)]),use.names=FALSE)
      z$block<-NULL
    } else {
      groups<-split(seq_along(pr$ids),pr$block); k<-length(groups); s<-sample.int(k,k,replace=TRUE)
      idx<-unlist(groups[s],use.names=FALSE); z$block<-factor(rep(seq_len(k),lengths(groups[s])))
    }
    z$Y<-if(x$route=="splitsplit") pr$Y[idx,,,,drop=FALSE] else pr$Y[idx,,,drop=FALSE]; z$A<-factor(pr$A[idx],levels=levels(pr$A)); z$ids<-paste0("boot_",seq_along(idx)); dimnames(z$Y)[[1L]]<-z$ids
    ans<-tryCatch({v<-switch(x$route,splitplot=.split_calculate(z,tol),splitsplit=.splitsplit_calculate(z,tol),repeated=.repeated_calculate(z,tol))[[effect]]; list(value=.agri_stat(v$H,v$E,statistic,tol),H=v$H,E=v$E,error=NA_character_)},error=function(e) list(value=NA_real_,H=NULL,E=NULL,error=conditionMessage(e)))
    ans$index<-idx; ans
  })
  draws<-if(is.null(seed)) run() else .com_semente(run(),seed=seed)
  val<-vapply(draws,`[[`,numeric(1),"value"); if(statistic=="Wilks") {val<-exp(-val); obs<-exp(-obs)}
  list(route=x$route,effect=effect,statistic=statistic,estimate=obs,draws=val,
       ledger=data.frame(replicate=seq_len(B),valid=is.finite(val),error=vapply(draws,`[[`,character(1),"error")),
       replicates=draws,B=B,valid=sum(is.finite(val)),seed=seed,target=if(is.null(pr$block)) "independent whole profiles within treatment" else "population of independent complete blocks")
}

#' Multivariate GLS with a known observation covariance shape
#' @param y Numeric response matrix.
#' @param X Full-rank fixed-design matrix with named columns.
#' @param contrast Named independent contrast rows of fixed coefficients.
#' @param V Known symmetric positive-definite observation covariance shape;
#' covariance of vectorized responses is Sigma x V.
#' @param tol Numerical tolerance.
#' @return cda_agri_strata object with one GLS hypothesis.
#' @details Allows unbalanced designs and known AR(1), block, nested or crossed
#' covariance shapes through a supplied V. V must be known independently of the
#' analyzed responses; plug-in estimation is not covered by the exact null.
#' No covariance-parameter estimation or nonseparable model is performed here.
#' @export
#' @examples
#' set.seed(708)
#' cl <- rep(1:16,each=3); X <- cbind(intercept=1,treatment=rep(rep(0:1,each=8),each=3))
#' Y <- cbind(y=X[,2]+rnorm(48),v=2*X[,2]+rnorm(48)) + matrix(rnorm(32),16,2)[cl,]
#' L <- c(intercept=0,treatment=1)
#' V <- diag(48)+.5*outer(cl,cl,"==")
#' # Case cda_agri_gls-01: Known clustered covariance
#' g <- cda_agri_gls(Y,X,L,V)
#' cda_agri_stratum_test(g,"contrast")
#' # Case cda_agri_gls-02: Independent covariance
#' cda_agri_gls(Y,X,L,diag(48))$effects$contrast$E
#' # Case cda_agri_gls-03: Known autoregressive covariance
#' cda_agri_gls(Y,X,L,toeplitz(.4^(0:47)))$effects$contrast$H
cda_agri_gls <- function(y,X,contrast,V,tol=1e-10) {
  .sscp_tol(tol); Y<-as.matrix(y); X<-as.matrix(X)
  if(!is.numeric(Y)||!is.numeric(X)||ncol(Y)<2L||nrow(Y)!=nrow(X)||any(!is.finite(Y))||any(!is.finite(X))||is.null(colnames(X))||anyNA(colnames(X))||anyDuplicated(colnames(X))||any(!nzchar(colnames(X)))) stop("Finite Y and named full-rank X required.",call.=FALSE)
  if(is.null(colnames(Y))) colnames(Y)<-paste0("Y",seq_len(ncol(Y)))
  if(anyNA(colnames(Y))||anyDuplicated(colnames(Y))) stop("Unique response labels required.",call.=FALSE)
  if(!is.matrix(V)||!identical(dim(V),c(nrow(Y),nrow(Y)))||!.sscp_matrix_diagnostic(V,tol)$positive_definite) stop("V must be a symmetric positive-definite matrix matching the row order.",call.=FALSE)
  if(is.numeric(contrast)&&is.null(dim(contrast))) contrast<-matrix(contrast,1L,dimnames=list(NULL,names(contrast)))
  if(!is.matrix(contrast)||!is.numeric(contrast)||anyDuplicated(colnames(contrast))||!setequal(colnames(contrast),colnames(X))) stop("Contrast columns must match X.",call.=FALSE)
  L<-contrast[,colnames(X),drop=FALSE]; U<-chol(.sym(V)); Yw<-forwardsolve(t(U),Y); Xw<-forwardsolve(t(U),X); colnames(Yw)<-colnames(Y); colnames(Xw)<-colnames(X)
  h<-.strata_he(Yw,Xw,L,tol); h<-.strata_result(h$H,h$E,h$hdf,h$df,"contrast","GLS_whitened",Y)
  structure(list(route="gls",effects=list(contrast=h),tol=tol,assumptions="Known positive-definite row covariance shape independent of response data; common separable Gaussian response covariance; fixed design.",Y=Y,X=X,L=L,V=V),class="cda_agri_strata")
}

.splitsplit_calculate <- function(pr,tol) {
  w<-length(pr$ids); b<-length(pr$levels); c0<-length(pr$levels_c); p<-length(pr$responses)
  # Intermediate profiles use the orthonormal constant coordinate of C.
  mid<-pr; mid$Y<-array(0,c(w,b,p),dimnames=list(pr$ids,pr$levels,pr$responses))
  C<-stats::contr.helmert(c0); C<-sweep(C,2,sqrt(colSums(C^2)),"/")
  Z<-array(0,c(w*b,c0-1L,p))
  for(j in seq_len(b)) for(i in seq_len(w)) {
    y<-matrix(pr$Y[i,j,,],c0,p); mid$Y[i,j,]<-colSums(y)/sqrt(c0)
    Z[i+(j-1L)*w,,]<-crossprod(C,y)
  }
  h<-.split_calculate(mid,tol); h$A$stratum<-"whole_plot"; h$B$stratum<-"subplot"; h[["A:B"]]$stratum<-"subplot"
  # Full A*B mean model for each orthogonal C contrast coordinate.
  ac<-stats::contr.sum(levels(pr$A))[as.integer(rep(pr$A,times=b)),,drop=FALSE]
  bc<-stats::contr.sum(b)[rep(seq_len(b),each=w),,drop=FALSE]
  ab<-do.call(cbind,lapply(seq_len(ncol(ac)),function(i) bc*ac[,i]))
  X0<-cbind(1,ac,bc,ab); k<-ncol(X0)
  aa<-seq.int(2L,1L+ncol(ac)); bb<-seq.int(max(aa)+1L,max(aa)+ncol(bc)); ii<-seq.int(max(bb)+1L,k)
  X<-kronecker(diag(c0-1L),X0); L<-diag(ncol(X)); cols<-function(z) unlist(lapply(seq_len(c0-1L),function(j)(j-1L)*k+z),use.names=FALSE)
  Y<-do.call(rbind,lapply(seq_len(c0-1L),function(j) matrix(Z[,j,],w*b,p,dimnames=list(NULL,pr$responses))))
  raw<-matrix(pr$Y,w*b*c0,p,dimnames=list(NULL,pr$responses))
  for(nm in c("C","A:C","B:C","A:B:C")) {
    z<-switch(nm,C=1L,`A:C`=aa,`B:C`=bb,`A:B:C`=ii)
    q<-.strata_he(Y,X,L[cols(z),,drop=FALSE],tol)
    h[[nm]]<-.strata_result(q$H,q$E,q$hdf,q$df,nm,"subsubplot",raw)
  }
  h
}
#' Balanced split-split-plot hypotheses with three error strata
#' @param data Complete long-format data, one row per sub-subplot.
#' @param responses At least two numeric response column names.
#' @param whole,sub,subsub Treatment columns at the three randomization levels.
#' @param unit,subunit Globally unique whole-plot and subplot identifiers.
#' @param block Optional complete block factor.
#' @param tol Numerical tolerance.
#' @return cda_agri_strata with seven effects, three error strata and covariance moments.
#' @details Complete and balanced profiles at both nested levels; additive fixed
#' blocks, independent Gaussian whole-plot and subplot random intercepts, and
#' common independent Gaussian sub-subplot errors. Covariance matrices of these
#' three sources may differ across sources, but are common across treatments.
#' No systematic block-by-B or block-by-C effects. Covariance moments can be
#' indefinite, and do not constitute a constrained mixed-model REML fit.
#' @export
#' @examples
#' set.seed(709)
#' d <- expand.grid(A=1:2,B=1:2,C=1:3,block=1:8)
#' d$unit <- interaction(d$block,d$A,drop=TRUE)
#' d$subunit <- interaction(d$unit,d$B,drop=TRUE)
#' d$y <- d$A+d$B+d$C+rnorm(nrow(d)); d$v <- d$A*d$C+rnorm(nrow(d))
#' d$w <- d$C+rnorm(nrow(d))
#'
#' # Case cda_agri_splitsplit-01: Three strata with fixed blocks
#' s <- cda_agri_splitsplit(d,c("y","v"),"A","B","C","unit","subunit","block")
#' vapply(s$effects,function(e)e$df,numeric(1))
#'
#' # Case cda_agri_splitsplit-02: Completely randomized whole plots
#' cda_agri_splitsplit(d,c("y","v"),"A","B","C","unit","subunit")$variance_components
#'
#' # Case cda_agri_splitsplit-03: Three response variables; sub-subplot interaction
#' s3 <- cda_agri_splitsplit(d,c("y","v","w"),"A","B","C","unit","subunit","block")
#' cda_agri_stratum_test(s3,"B:C")
cda_agri_splitsplit <- function(data,responses,whole,sub,subsub,unit,subunit,block=NULL,tol=1e-10) {
  .sscp_tol(tol)
  if(any(lengths(list(whole,sub,subsub,unit,subunit))!=1L)||(!is.null(block)&&length(block)!=1L)) stop("Each role must name one column.",call.=FALSE)
  .strata_cols(data,responses,c(whole,sub,subsub,unit,subunit,block))
  low<-.strata_profiles(data,responses,sub,subsub,subunit,NULL,tol)
  for(j in seq_along(low$ids)) {
    idx<-low$index[j,]; if(length(unique(data[[whole]][idx]))!=1L||length(unique(data[[unit]][idx]))!=1L||(!is.null(block)&&length(unique(data[[block]][idx]))!=1L)) stop("A subplot must belong to exactly one whole plot, A level and block.",call.=FALSE)
  }
  ix<-low$index[,1L]; mm<-.strata_transform(low)$M
  rn<-paste0(".response",seq_along(responses)); dd<-as.data.frame(mm); names(dd)<-rn
  dd$.A<-data[[whole]][ix]; dd$.B<-data[[sub]][ix]; dd$.unit<-data[[unit]][ix]
  if(!is.null(block)) dd$.block<-data[[block]][ix]
  pr<-.strata_profiles(dd,rn,".A",".B",".unit",if(is.null(block)) NULL else ".block",tol)
  if(length(unique(as.integer(table(pr$A))))!=1L) stop("Balanced whole-plot replication required.",call.=FALSE)
  w<-length(pr$ids); b<-length(pr$levels); c0<-length(low$levels); p<-length(responses)
  Y<-array(0,c(w,b,c0,p),dimnames=list(pr$ids,pr$levels,low$levels,responses))
  for(j in seq_len(b)) for(i in seq_len(w)) Y[i,j,,]<-low$Y[pr$index[i,j],,]
  pr$Y<-Y; pr$responses<-responses; pr$levels_c<-low$levels; pr$index<-NULL
  h<-.splitsplit_calculate(pr,tol); S<-h$C$E/h$C$df; MB<-h$B$E/h$B$df; MA<-h$A$E/h$A$df
  GB<-(MB-S)/c0; GA<-(MA-MB)/(b*c0)
  structure(list(route="splitsplit",effects=h,profiles=pr,tol=tol,
    roles=list(between=whole,within=sub,within_c=subsub,unit=unit,subunit=subunit,block=block),
    variance_components=list(subsubplot=S,subplot_intercept=GB,whole_plot_intercept=GA,subplot_psd=.sscp_matrix_diagnostic(GB,tol)$positive_semidefinite,whole_plot_psd=.sscp_matrix_diagnostic(GA,tol)$positive_semidefinite,estimator="unconstrained method of moments"),
    assumptions="Balanced complete split-split plot; additive fixed blocks; independent Gaussian whole-plot and subplot random intercepts and common independent sub-subplot errors; no systematic block-by-subplot interactions."),class="cda_agri_strata")
}
.splitsplit_randomize <- function(pr,effect) {
  if(effect=="A") {
    groups<-if(is.null(pr$block)) list(seq_along(pr$ids)) else split(seq_along(pr$ids),pr$block)
    for(i in groups) pr$Y[i,,,]<-pr$Y[i[sample.int(length(i))],,,,drop=FALSE]
  } else if(effect=="B") {
    for(i in seq_along(pr$ids)) pr$Y[i,,,]<-pr$Y[i,sample.int(length(pr$levels)),,,drop=FALSE]
  } else for(i in seq_along(pr$ids)) for(j in seq_along(pr$levels)) pr$Y[i,j,,]<-pr$Y[i,j,sample.int(length(pr$levels_c)),,drop=FALSE]
  pr
}
