# Complete-estimand blocks prevent rank inflation after a missing variable.
.boot_rank_blocks <- function(x) {
  if(!inherits(x,"cda_bootstrap_importance")) stop("Use cda_bootstrap_importance().",call.=FALSE)
  a <- x$point; p <- unique(a$variable); N <- x$requested_R
  if(!nrow(a) || !identical(dim(x$estimates),dim(x$ranks)) || nrow(x$ranks)!=nrow(a) || ncol(x$ranks)!=N)
    stop("Invalid attribution replicate matrices.",call.=FALSE)
  tmp <- a; tmp$variable <- ""
  key <- .boot_importance_key(tmp); labels <- unique(key)
  cols <- c("method_id","metric_id","scope","unit","dimension","contrast_id","weighting")
  dict <- a[match(labels,key),cols,drop=FALSE]; dict$column_id <- seq_along(labels); rownames(dict)<-NULL
  blocks <- lapply(labels,function(z) {
    i <- which(key==z); if(anyDuplicated(a$variable[i])) stop("Duplicate variables in an estimand block.",call.=FALSE)
    if(!setequal(a$variable[i],p)) stop("Incomplete reference variable set.",call.=FALSE)
    i <- i[match(p,a$variable[i])]
    e <- x$estimates[i,,drop=FALSE]; r <- x$ranks[i,,drop=FALSE]
    valid_rank <- function(v) all(is.finite(v)) && identical(as.numeric(rank(v,ties.method="min")),as.numeric(v))
    ok <- colSums(is.finite(e))==length(p) & apply(r,2,valid_rank)
    ref_ok <- all(is.finite(a$estimate[i])) && valid_rank(a$rank[i])
    list(rows=i,estimate=e,rank=r,valid=ok,reference_ok=ref_ok)
  })
  list(dictionary=dict,blocks=blocks,variables=p,N=N)
}
.boot_gate <- function(min_valid,min_fraction,level=NULL) {
  if(!is.numeric(min_valid)||length(min_valid)!=1L||!is.finite(min_valid)||min_valid<2||min_valid!=floor(min_valid) ||
     !is.numeric(min_fraction)||length(min_fraction)!=1L||!is.finite(min_fraction)||min_fraction<=0||min_fraction>1 ||
     (!is.null(level) && (!is.numeric(level)||length(level)!=1L||!is.finite(level)||level<=0||level>=1)))
    stop("Invalid minimum counts, fraction or level.",call.=FALSE)
}
.boot_ok <- function(n,N,min_valid,min_fraction) n>=min_valid && n/N>=min_fraction
.boot_topk <- function(k,p) {
  if(!is.numeric(k)||length(k)!=1L||!is.finite(k)||k!=floor(k)||k<1||k>p) stop("top_k must be between 1 and the number of variables.",call.=FALSE)
}
.boot_column <- function(column_id,n) {
  if(!is.numeric(column_id)||length(column_id)!=1L||!is.finite(column_id)||column_id!=floor(column_id)||column_id<1||column_id>n) stop("Choose one column_id from the dictionary.",call.=FALSE)
}
#' Bootstrap stability of method-specific rankings
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=20,seed=12)
#' a <- cda_bootstrap_importance(b,c("loss","shapley"))
#' # Case cda_rank_stability-01: Default validity gate
#' cda_rank_stability(a) # withheld at default minimum
#' # Case cda_rank_stability-02: Top-two frequency
#' cda_rank_stability(a,top_k=2,min_valid=10)
#' # Case cda_rank_stability-03: Top-four frequency and alternative level
#' cda_rank_stability(a,top_k=4,min_valid=10,level=.8)
cda_rank_stability <- function(x,top_k=1L,level=.95,min_valid=100L,min_fraction=.8) {
  .boot_gate(min_valid,min_fraction,level); b <- .boot_rank_blocks(x); p<-length(b$variables); .boot_topk(top_k,p)
  tab<-lapply(seq_along(b$blocks),function(j) {
    z<-b$blocks[[j]]; n<-sum(z$valid); ok<-z$reference_ok && .boot_ok(n,b$N,min_valid,min_fraction)
    s<-data.frame(column_id=j,variable=b$variables,reference_rank=x$point$rank[z$rows],R_requested=b$N,R_valid=n,
      valid_fraction=n/b$N,prob_top_k=NA_real_,mean_rank=NA_real_,median_rank=NA_real_,rank_lower=NA_real_,rank_upper=NA_real_,status=if(ok) "ok" else if(!z$reference_ok) "undefined_reference" else "insufficient_valid")
    if(ok) {
      r<-z$rank[,z$valid,drop=FALSE]; q<-t(apply(r,1,stats::quantile,probs=c((1-level)/2,.5,(1+level)/2),type=1,names=FALSE))
      s$prob_top_k<-rowMeans(r<=top_k); s$mean_rank<-rowMeans(r); s$rank_lower<-q[,1]; s$median_rank<-q[,2]; s$rank_upper<-q[,3]
    }; s
  })
  list(table=do.call(rbind,tab),columns=b$dictionary,top_k=top_k,level=level,bootstrap_id=x$bootstrap_id,
       interpretation="Complete method/axis blocks; original method-specific ranks, competition ties included. Rank quantiles describe the resampling distribution, not confidence intervals for a population rank.")
}
#' Paired bootstrap agreement between two ranking estimands
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=20,seed=12)
#' a <- cda_bootstrap_importance(b,c("loss","shapley"))
#' # Case cda_rank_agreement_bootstrap-01: Paired Spearman agreement
#' cda_rank_agreement_bootstrap(a,1,2,min_valid=10)
#' # Case cda_rank_agreement_bootstrap-02: Paired Kendall agreement
#' cda_rank_agreement_bootstrap(a,1,2,method="kendall",min_valid=10)
#' # Case cda_rank_agreement_bootstrap-03: Self-agreement control
#' cda_rank_agreement_bootstrap(a,1,1,min_valid=10,level=.8)
cda_rank_agreement_bootstrap <- function(x,column_a,column_b,method=c("spearman","kendall"),level=.95,min_valid=100L,min_fraction=.8) {
  method<-match.arg(method); .boot_gate(min_valid,min_fraction,level); b<-.boot_rank_blocks(x)
  .boot_column(column_a,length(b$blocks)); .boot_column(column_b,length(b$blocks))
  a<-b$blocks[[column_a]]; d<-b$blocks[[column_b]]
  corr<-function(v,w) if(length(unique(v))<2L||length(unique(w))<2L) NA_real_ else stats::cor(v,w,method=method)
  values<-rep(NA_real_,b$N)
  for(i in which(a$valid & d$valid)) values[i]<-corr(a$rank[,i],d$rank[,i])
  point<-if(a$reference_ok && d$reference_ok) corr(x$point$rank[a$rows],x$point$rank[d$rows]) else NA_real_
  n<-sum(is.finite(values)); ok<-is.finite(point) && .boot_ok(n,b$N,min_valid,min_fraction)
  q<-if(ok) stats::quantile(values,c((1-level)/2,.5,(1+level)/2),na.rm=TRUE,names=FALSE) else rep(NA_real_,3)
  list(summary=data.frame(column_a=column_a,column_b=column_b,method=method,estimate=point,R_requested=b$N,R_valid=n,
    median=q[2],lower=q[1],upper=q[3],status=if(ok) "ok" else if(!is.finite(point)) "undefined_reference" else "insufficient_valid"),
    replicates=data.frame(replicate_id=colnames(x$ranks) %||% paste0("B",seq_len(b$N)),agreement=values),columns=b$dictionary,
    level=level,bootstrap_id=x$bootstrap_id,interpretation="Paired replicate rank correlation; percentile range is descriptive, not independent evidence across methods.")
}
# Cumulative rules apply only to documented additive allocations. A signed
# allocation must be nonnegative in the particular draw; do not take abs().
.boot_cumulative <- function(v,target,tol=1e-8) {
  if(any(!is.finite(v))||any(v< -tol*max(abs(v)))||sum(v)<=0) return(rep(NA,length(v)))
  v<-pmax(v,0); ord<-order(v,decreasing=TRUE); j<-which(cumsum(v[ord])/sum(v)>=target-1e-12)[1L]
  if(is.na(j)) return(rep(NA,length(v)))
  v>=v[ord[j]] & v>0
}
#' Selection frequencies for a specified attribution estimand
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=20,seed=12)
#' a <- cda_bootstrap_importance(b,"shapley")
#' # Case cda_stable_selection-01: Top-k selection
#' cda_stable_selection(a,1,top_k=2,min_valid=10)
#' # Case cda_stable_selection-02: Threshold selection
#' cda_stable_selection(a,1,"threshold",threshold=.1,min_valid=10)
#' # Case cda_stable_selection-03: Cumulative additive contribution
#' cda_stable_selection(a,1,"cumulative",target=.8,min_valid=10)
cda_stable_selection <- function(x,column_id,rule=c("top_k","threshold","cumulative"),top_k=1L,threshold=NULL,
                                 target=.8,direction=c("positive","absolute"),probability=.8,min_valid=100L,min_fraction=.8) {
  rule<-match.arg(rule); direction<-match.arg(direction); .boot_gate(min_valid,min_fraction)
  b<-.boot_rank_blocks(x); .boot_column(column_id,length(b$blocks)); z<-b$blocks[[column_id]]; p<-length(b$variables)
  if(!is.numeric(probability)||length(probability)!=1L||!is.finite(probability)||probability<=0||probability>1) stop("Invalid selection probability.",call.=FALSE)
  if(rule=="top_k") .boot_topk(top_k,p)
  if(rule=="threshold" && (!is.numeric(threshold)||length(threshold)!=1L||!is.finite(threshold)||threshold<0)) stop("Supply a nonnegative threshold in the chosen estimand's units.",call.=FALSE)
  if(rule=="cumulative") {
    if(!is.numeric(target)||length(target)!=1L||!is.finite(target)||target<=0||target>1) stop("Invalid cumulative target.",call.=FALSE)
    d<-b$dictionary[column_id,]; eligible<-d$method_id %in% c("normalized_square","subspace_participation","parallel_drc","singh","shapley","dominance") || (d$method_id=="weighted_parallel_drc" && isTRUE(d$weighting=="retained"))
    if(!eligible) stop("Cumulative selection requires an explicitly additive allocation, not magnitudes or overlapping components.",call.=FALSE)
  }
  pick<-function(v,r) switch(rule,top_k=r<=top_k,threshold=(if(direction=="absolute") abs(v) else v)>=threshold,cumulative=.boot_cumulative(v,target))
  ref<-if(z$reference_ok) pick(x$point$estimate[z$rows],x$point$rank[z$rows]) else rep(NA,p)
  selected<-matrix(NA,p,b$N,dimnames=list(b$variables,colnames(x$ranks)))
  for(i in which(z$valid)) selected[,i]<-pick(z$estimate[,i],z$rank[,i])
  good<-colSums(!is.na(selected))==p; n<-sum(good); ok<-all(!is.na(ref)) && .boot_ok(n,b$N,min_valid,min_fraction)
  freq<-if(ok) rowMeans(selected[,good,drop=FALSE]) else rep(NA_real_,p)
  list(table=data.frame(column_id=column_id,variable=b$variables,reference_selected=ref,R_requested=b$N,R_valid=n,
    valid_fraction=n/b$N,frequency=freq,selected=if(ok) freq>=probability else rep(NA,p),status=if(ok) "ok" else if(anyNA(ref)) "undefined_reference" else "insufficient_valid"),
    selected_draws=selected,columns=b$dictionary,rule=rule,threshold=threshold,top_k=top_k,target=target,direction=direction,
    probability=probability,bootstrap_id=x$bootstrap_id,interpretation="Descriptive selection frequencies conditional on complete eligible draws; inclusive cutoff ties, no FDR or error-control guarantee. Cumulative rule may exclude signed draws; no claim of a minimal stable subset.")
}
