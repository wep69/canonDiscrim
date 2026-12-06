# 08B/C. Prediction-only objects; no descriptive canonical inference.
.pred_data <- function(y, group=NULL) {
  X <- as.matrix(y)
  if(!is.numeric(X)||!nrow(X)||!ncol(X)||any(!is.finite(X))) stop("Finite numeric matrix required.",call.=FALSE)
  if(is.null(colnames(X))||anyNA(colnames(X))||any(!nzchar(colnames(X)))||anyDuplicated(colnames(X))) stop("Unique nonempty variable names required.",call.=FALSE)
  if(is.null(group)) return(X)
  if(length(group)!=nrow(X)||anyNA(group)||(is.numeric(group)&&any(!is.finite(group)))||!is.atomic(group)||!is.null(dim(group))) stop("Complete grouping vector required.",call.=FALSE)
  g <- droplevels(factor(group)); if(nlevels(g)<2L||any(table(g)<2L)) stop("At least two training rows per class required.",call.=FALSE)
  list(X=X,g=g)
}
.pred_scalar <- function(x, lo, hi, name, integer=FALSE) {
  if(!is.numeric(x)||length(x)!=1L||!is.finite(x)||x<lo||x>hi||(integer&&x!=floor(x))) stop(paste("Invalid",name),call.=FALSE)
  x
}
.pred_logsum <- function(x) { m<-max(x); if(!is.finite(m)) return(m); m+log(sum(exp(x-m))) }
#' Train a native prediction-only discriminant classifier
#' @param y Finite named numeric matrix or data frame.
#' @param group Complete class labels, at least two training rows per class.
#' @param method Ridge pooled Gaussian, regularized QDA, thresholded diagonal centroid, resistant median/MAD diagonal centroid, or Gaussian kernel density classifier.
#' @param lambda Positive convex covariance shrinkage intensity, at most one.
#' @param screen Optional training-only marginal feature count; disabled for resistant centroid.
#' @param threshold Nonnegative soft threshold in pooled residual SD units for sparse centroid.
#' @param bandwidth Positive Gaussian kernel bandwidth in standardized units.
#' @param prior Training class proportions or equal priors.
#' @details Prediction-only object; no canonical roots or MANOVA inference. Standardization, constant filtering and optional screening are learned on training rows only. Ridge uses thin SVD. QDA uses class covariance shrunk toward a common positive spherical target (maximum 300 features). Sparse centroid is a thresholded diagonal rule, not the exact PAM algorithm or sparse optimal scoring. Resistant centroid uses medians and MADs and drops zero-MAD variables; no formal breakdown-point guarantee. Centroid score probabilities are working probabilities, not calibrated. Kernel uses class-conditional Gaussian density estimates. All methods require complete inputs.
#' @return A cda_predictive_fit object.
#' @export
#' @examples
#' # Case cda_predictive_fit-01: Ridge classifier
#' f <- cda_predictive_fit(iris[,1:4],iris$Species,lambda=.2)
#' # Case cda_predictive_fit-02: Soft-threshold centroid
#' s <- cda_predictive_fit(iris[,1:4],iris$Species,method="sparse_centroid",threshold=.5)
#' # Case cda_predictive_fit-03: Kernel classifier
#' k <- cda_predictive_fit(iris[,1:4],iris$Species,method="kernel",bandwidth=.6)
cda_predictive_fit <- function(y, group, method=c("ridge","qda","sparse_centroid","resistant_centroid","kernel"),lambda=.1,screen=NULL,threshold=.25,bandwidth=1,prior=c("sample","equal")) {
  method<-match.arg(method); prior<-match.arg(prior); d<-.pred_data(y,group); X<-d$X; g<-d$g; lev<-levels(g); n<-nrow(X); G<-length(lev); counts<-as.numeric(table(g));
  .pred_scalar(lambda,1e-8,1,"lambda"); .pred_scalar(threshold,0,1e6,"threshold"); .pred_scalar(bandwidth,1e-8,1e6,"bandwidth")
  resistant<-method=="resistant_centroid"
  center<-if(resistant) apply(X,2,stats::median) else colMeans(X)
  spread<-if(resistant) apply(X,2,stats::mad) else apply(X,2,stats::sd)
  if(any(!is.finite(spread))) stop("Nonrepresentable scale.",call.=FALSE)
  keep<-which(spread>0); if(!length(keep)) stop("No variable with positive training scale.",call.=FALSE)
  Z<-sweep(sweep(X[,keep,drop=FALSE],2,center[keep],"-"),2,spread[keep],"/")
  if(any(!is.finite(Z))) stop("Nonrepresentable standardized values.",call.=FALSE)
  M<-do.call(rbind,lapply(lev,function(k) if(resistant) apply(Z[g==k,,drop=FALSE],2,stats::median) else colMeans(Z[g==k,,drop=FALSE])))
  rownames(M)<-lev
  if(!is.null(screen)) {
    if(resistant) stop("Marginal mean screening is disabled for resistant centroid.",call.=FALSE)
    .pred_scalar(screen,1,ncol(Z),"screen",TRUE)
    W<-Z-M[as.integer(g),,drop=FALSE]; between<-colSums(sweep(M^2,1,counts,"*")); den<-between+colSums(W^2)
    jj<-order(-between/den,colnames(Z),method="radix")[seq_len(screen)]; keep<-keep[jj]; Z<-Z[,jj,drop=FALSE]; M<-M[,jj,drop=FALSE]
  }
  p<-ncol(Z); W<-Z-M[as.integer(g),,drop=FALSE]; obj<-list(method=method,levels=lev,selected=colnames(X)[keep],center=center[keep],spread=spread[keep],prior=if(prior=="equal") rep(1/G,G) else counts/n,means=M,lambda=lambda,threshold=threshold,bandwidth=bandwidth)
  if(method=="ridge") {
    target<-sum(W^2)/((n-G)*p); r<-lambda*target
    if(!is.finite(r)||r<=0) stop("Positive pooled residual scale required.",call.=FALSE)
    sv<-svd(W,nu=0,nv=min(n,p)); V<-sv$v; delta<-(1-lambda)*sv$d^2/(n-G); B<-t(M); P<-crossprod(V,B)
    obj$linear<-V%*%sweep(P,1,delta+r,"/")+(B-V%*%P)/r
    obj$offset<--.5*colSums(B*obj$linear)
  } else if(method=="qda") {
    if(p>300L) stop("Dense QDA restricted to 300 retained variables.",call.=FALSE)
    target<-sum(W^2)/((n-G)*p); if(!is.finite(target)||target<=0) stop("Positive pooled residual scale required.",call.=FALSE)
    obj$chol<-lapply(lev,function(k) chol((1-lambda)*crossprod(W[g==k,,drop=FALSE])/(sum(g==k)-1)+diag(lambda*target,p)))
  } else if(method %in% c("sparse_centroid","resistant_centroid")) {
    if(method=="sparse_centroid") {
      s<-sqrt(colSums(W^2)/(n-G)); s<-sqrt((1-lambda)*s^2+lambda*mean(s^2)); if(any(s<=0)) stop("Positive residual scale required.",call.=FALSE)
      M<-sign(M)*pmax(abs(M)-matrix(threshold*s,G,p,byrow=TRUE),0)
      active<-colSums(abs(M))>0; obj$active<-obj$selected[active]; obj$means<-M; obj$variance<-s^2
    } else {
      s<-apply(W,2,stats::mad); s<-sqrt((1-lambda)*s^2+lambda*mean(s^2)); if(any(s<=0)) stop("Positive resistant residual scale required.",call.=FALSE)
      obj$variance<-s^2
    }
  } else { obj$training<-Z; obj$group<-g }
  obj$excluded<-setdiff(colnames(X),obj$selected); obj$probability_note<-if(method %in% c("sparse_centroid","resistant_centroid")) "Normalized working Gaussian scores; not calibrated probabilities." else "Model-based probabilities; calibration not certified."
  class(obj)<-"cda_predictive_fit"; obj
}
#' Predict from a native discriminant classifier
#' @param fit Native prediction-only fit.
#' @param newdata Named finite numeric observations containing selected variables.
#' @details Uses only stored training parameters; variable order is matched by name. Posterior columns are class levels; ties use the first class in level order. No calibration guarantee.
#' @return List with class, posterior matrix and probability note.
#' @export
#' @examples
#' f <- cda_predictive_fit(iris[,1:4],iris$Species)
#' # Case cda_predictive_predict-01: Ridge prediction
#' cda_predictive_predict(f,iris[1:3,1:4])
#' q <- cda_predictive_fit(iris[,1:4],iris$Species,method="qda")
#' # Case cda_predictive_predict-02: QDA with reordered columns
#' cda_predictive_predict(q,iris[51:53,4:1])
#' k <- cda_predictive_fit(iris[,1:4],iris$Species,method="kernel")
#' # Case cda_predictive_predict-03: Kernel prediction
#' cda_predictive_predict(k,iris[101:103,1:4])
cda_predictive_predict <- function(fit,newdata) {
  if(!inherits(fit,"cda_predictive_fit")) stop("Use cda_predictive_fit().",call.=FALSE)
  X<-as.matrix(newdata); if(!is.numeric(X)||is.null(colnames(X))||anyDuplicated(colnames(X))||!all(fit$selected%in%colnames(X))||!nrow(X)) stop("Provide named selected numeric variables.",call.=FALSE)
  Z<-sweep(sweep(X[,fit$selected,drop=FALSE],2,fit$center,"-"),2,fit$spread,"/"); if(any(!is.finite(Z))) stop("Nonfinite prediction values.",call.=FALSE)
  G<-length(fit$levels); n<-nrow(Z); L<-matrix(0,n,G)
  if(fit$method=="ridge") L<-sweep(Z%*%fit$linear,2,fit$offset,"+") else for(k in seq_len(G)) {
    D<-sweep(Z,2,fit$means[k,],"-")
    L[,k]<-switch(fit$method,qda={C<-fit$chol[[k]]; -.5*colSums(forwardsolve(t(C),t(D))^2)-sum(log(diag(C)))},sparse_centroid=-.5*rowSums(sweep(D^2,2,fit$variance,"/")),resistant_centroid=-.5*rowSums(sweep(D^2,2,fit$variance,"/")),kernel={T<-fit$training[fit$group==fit$levels[k],,drop=FALSE]; vapply(seq_len(n),function(i) .pred_logsum(-rowSums(sweep(T,2,Z[i,],"-")^2)/(2*fit$bandwidth^2))-log(nrow(T)),numeric(1))})
  }
  L<-sweep(L,2,log(fit$prior),"+"); if(any(!is.finite(L))) stop("Nonfinite predictive scores.",call.=FALSE)
  P<-exp(L-apply(L,1,max)); P<-P/rowSums(P); colnames(P)<-fit$levels
  list(class=factor(fit$levels[max.col(P,ties.method="first")],levels=fit$levels),posterior=P,probability_note=fit$probability_note)
}
# Partition units, not rows. Reject infeasible splits rather than silently reduce folds.
.pred_folds <- function(g,v,units=NULL) {
  .pred_scalar(v,2,length(g),"fold count",TRUE); g<-factor(g); n<-length(g)
  if(is.null(units)) units<-seq_len(n)
  if(length(units)!=n||anyNA(units)||any(!nzchar(as.character(units)))) stop("Complete unit IDs required.",call.=FALSE)
  u<-unique(as.character(units)); ii<-match(as.character(units),u); if(length(u)<v) stop("Fewer independent units than folds.",call.=FALSE)
  cls<-lapply(seq_along(u),function(i) unique(as.character(g[ii==i]))); homogeneous<-all(lengths(cls)==1L)
  for(attempt in seq_len(500L)) {
    ids<-integer(length(u))
    if(homogeneous) for(k in levels(g)) {j<-which(vapply(cls,function(z) identical(z,k),logical(1))); if(length(j)<v) stop("Too few independent units per class.",call.=FALSE); j<-j[sample.int(length(j))]; ids[j]<-rep(sample.int(v),length.out=length(j))} else {j<-sample.int(length(u)); ids[j]<-rep(seq_len(v),length.out=length(j))}
    f<-ids[ii]; valid<-vapply(seq_len(v),function(k) all(table(factor(g[f==k],levels=levels(g)))>0)&all(table(factor(g[f!=k],levels=levels(g)))>=2),logical(1))
    if(all(valid)) return(f)
  }
  stop("No feasible class-complete unit partition found in 500 attempts.",call.=FALSE)
}
.pred_metrics <- function(g,P) {
  lev<-levels(g); if(any(!is.finite(P))||nrow(P)!=length(g)||!identical(colnames(P),lev)) stop("Incomplete predictions.",call.=FALSE)
  pred<-factor(lev[max.col(P,ties.method="first")],levels=lev); cm<-table(g,pred); hit<-diag(cm); recall<-hit/rowSums(cm); f1<-2*hit/(rowSums(cm)+colSums(cm)); ind<-cbind(seq_along(g),as.integer(g)); Y<-matrix(0,nrow(P),ncol(P)); Y[ind]<-1
  c(accuracy=sum(hit)/sum(cm),balanced_accuracy=mean(recall),macro_f1=mean(f1),log_loss=-mean(log(pmax(P[ind],1e-15))),brier=mean(rowSums((P-Y)^2)))
}
#' Nested validation of complete predictive pipelines
#' @param y Complete named numeric matrix or data frame, before feature selection.
#' @param group Class labels.
#' @param candidates List of named classifier argument lists, at most 100.
#' @param outer Number of outer folds.
#' @param inner Number of inner folds.
#' @param units Optional independent unit IDs, kept intact in every partition.
#' @param seed Nonnegative integer or NULL.
#' @param criterion Inner selection by maximum balanced accuracy or minimum log loss.
#' @details All data preprocessing and parameter selection are performed inside the relevant training fold. Partitions require all classes in each assessment and at least two rows per class in training. Candidate failure in any inner fold excludes that candidate for that outer fold. Ties use candidate order. Both per-method tuning and the overall selected pipeline are assessed on held-out outer folds. Metrics are pooled across outer rows, not averaged fold scores; incomplete predictions withhold all metrics for that track. Grouped folds estimate performance on new units, with row-weighted metrics. No confidence intervals from dependent folds. Do not select a winning method using the outer metrics and report that same score as unbiased. See Varma and Simon (2006), doi:10.1186/1471-2105-7-91.
#' @return List with summary, posterior matrices, truth, partition plan, candidate diagnostics, outer selections and feature audit.
#' @export
#' @examples
#' g <- list(list(method="ridge",lambda=.1),list(method="ridge",lambda=.5))
#' # Case cda_nested_validate-01: Tune ridge inside folds
#' cda_nested_validate(iris[,1:4],iris$Species,g,outer=3,inner=2)$summary
#' # Case cda_nested_validate-02: Kernel with log-loss selection
#' cda_nested_validate(iris[,1:4],iris$Species,list(list(method="kernel")),outer=3,inner=2,criterion="log_loss")$summary
#' u <- rep(seq_len(75),each=2)
#' # Case cda_nested_validate-03: Group independent units in folds
#' cda_nested_validate(iris[,1:4],iris$Species,g,outer=3,inner=2,units=u)$summary
cda_nested_validate <- function(y,group,candidates=list(list(method="ridge",lambda=.1),list(method="ridge",lambda=.5),list(method="qda",lambda=.2),list(method="sparse_centroid"),list(method="resistant_centroid"),list(method="kernel")),outer=5L,inner=3L,units=NULL,seed=1234,criterion=c("balanced_accuracy","log_loss")) {
  d<-.pred_data(y,group); X<-d$X; g<-d$g; lev<-levels(g); criterion<-match.arg(criterion); n<-nrow(X)
  if(!is.list(candidates)||!length(candidates)||length(candidates)>100L||!all(vapply(candidates,function(z) is.list(z)&&!is.null(names(z))&&!anyDuplicated(names(z))&&"method"%in%names(z)&&all(names(z)%in%c("method","lambda","screen","threshold","bandwidth","prior")),logical(1)))) stop("Use a list of up to 100 named candidate argument lists.",call.=FALSE)
  if(!all(vapply(candidates,function(z) is.character(z$method)&&length(z$method)==1L&&!is.na(z$method)&&z$method%in%c("ridge","qda","sparse_centroid","resistant_centroid","kernel"),logical(1)))) stop("Unknown candidate method.",call.=FALSE)
  if(!is.null(seed)) .pred_scalar(seed,0,.Machine$integer.max,"seed",TRUE)
  methods<-unique(vapply(candidates,`[[`,character(1),"method")); tracks<-c("selected_pipeline",methods); ids<-seq_along(candidates)
  plan<-.com_semente({o<-.pred_folds(g,outer,units); list(outer=o,inner=lapply(seq_len(outer),function(k) .pred_folds(g[o!=k],inner,if(is.null(units)) NULL else units[o!=k])))},seed=seed)
  pp<-stats::setNames(lapply(tracks,function(z) matrix(NA_real_,n,length(lev),dimnames=list(NULL,lev))),tracks); logs<-list(); choices<-list(); audit<-list()
  run<-function(tr,te,j) {f<-do.call(cda_predictive_fit,c(list(y=X[tr,,drop=FALSE],group=g[tr]),candidates[[j]])); list(P=cda_predictive_predict(f,X[te,,drop=FALSE])$posterior,selected=f$selected)}
  for(k in seq_len(outer)) {
    tr<-which(plan$outer!=k); te<-which(plan$outer==k); f<-plan$inner[[k]]; score<-rep(NA_real_,length(ids));
    for(j in ids) {
      P<-matrix(NA_real_,length(tr),length(lev),dimnames=list(NULL,lev)); errs<-character()
      for(h in seq_len(inner)) {
        fit<-tryCatch(run(tr[f!=h],tr[f==h],j),error=function(e)e)
        if(inherits(fit,"error")) errs<-c(errs,paste(h,conditionMessage(fit))) else P[f==h,]<-fit$P
      }
      if(!length(errs)) score[j]<-.pred_metrics(g[tr],P)[criterion]
      logs[[length(logs)+1L]]<-data.frame(outer=k,candidate=j,method=candidates[[j]]$method,score=score[j],error=paste(errs,collapse=" | "))
    }
    for(track in tracks) {
      eligible<-ids[is.finite(score)&(track=="selected_pipeline"|vapply(candidates,`[[`,character(1),"method")==track)]
      j<-if(length(eligible)) eligible[which.min(if(criterion=="log_loss") score[eligible] else -score[eligible])] else NA_integer_
      fit<-if(is.na(j)) simpleError("No complete inner candidate") else tryCatch(run(tr,te,j),error=function(e)e)
      err<-if(inherits(fit,"error")) conditionMessage(fit) else ""
      if(!nzchar(err)) {pp[[track]][te,]<-fit$P; audit[[length(audit)+1L]]<-list(outer=k,track=track,training=tr,assessment=te,selected=fit$selected)}
      choices[[length(choices)+1L]]<-data.frame(outer=k,track=track,candidate=j,error=err)
    }
  }
  summary<-do.call(rbind,lapply(tracks,function(z) {P<-pp[[z]]; good<-rowSums(!is.finite(P))==0; m<-if(all(good)) .pred_metrics(g,P) else stats::setNames(rep(NA_real_,5),c("accuracy","balanced_accuracy","macro_f1","log_loss","brier")); data.frame(track=z,n_predicted=sum(good),n_requested=n,as.list(m),check.names=FALSE)}))
  structure(list(summary=summary,predictions=pp,truth=g,plan=plan,units=units,candidates=candidates,inner_results=do.call(rbind,logs),choices=do.call(rbind,choices),audit=audit,criterion=criterion,seed=seed,note="Each method and selected pipeline tuned in inner folds; no outer outcomes used for selection. Metrics withheld for incomplete outer predictions. Row-weighted metrics; group folds target new units, not new observations in existing units. No confidence interval from dependent folds."),class="cda_nested_validation")
}
