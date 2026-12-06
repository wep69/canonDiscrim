# Identity of each scalar estimand; length-prefix encoding avoids separator
# collisions in variable names and NA differs from an empty string.
.boot_importance_key <- function(x) {
  if(!nrow(x)) return(character())
  cols <- c("variable","method_id","metric_id","scope","unit","dimension","contrast_id","weighting")
  do.call(paste0,lapply(x[cols],function(v) {v<-as.character(v); ifelse(is.na(v),"N;",paste0(nchar(v,type="bytes"),":",v,";"))}))
}

#' Recompute multimethod attribution on a shared set of bootstrap refits
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=5,seed=25)
#' # Case cda_bootstrap_importance-01: DRCs per draw
#' a <- cda_bootstrap_importance(b,"drc")
#' head(a$estimates)
#' # Case cda_bootstrap_importance-02: Singh and loss families
#' cda_bootstrap_importance(b,c("singh","loss"))$method_log
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_bootstrap_importance-03: Ridge Shapley
#' cda_bootstrap_importance(cda_bootstrap(r,R=5,seed=25),"shapley")$point
cda_bootstrap_importance <- function(bootstrap, methods=c("coefficients","structure","potency","drc","singh","loss"),
  metric=c("fitted","observed"), structure_metric=c("total","within","between"),
  potency_metric="total", weighting=c("retained","global"), fit_id="fit", tol=1e-10,
  coalition_criterion=c("pillai","log_wilks","hotelling_lawley","roy"), max_exact=12L,
  bootstrap_id="bootstrap", gap_tol=.05, min_cosine=.7, match_margin=.05) {
  if(!inherits(bootstrap,"cda_bootstrap") || is.null(bootstrap$fits)) stop("Use cda_bootstrap(..., keep_fits=TRUE).",call.=FALSE)
  if(!is.character(bootstrap_id)||length(bootstrap_id)!=1L||is.na(bootstrap_id)||!nzchar(bootstrap_id)) stop("bootstrap_id must be nonempty.",call.=FALSE)
  if(missing(methods)&&inherits(bootstrap$reference,"cda_term_fit")) methods<-setdiff(methods,"singh")
  methods <- unique(match.arg(methods,c("coefficients","structure","potency","drc","singh","mahalanobis","loss","shapley","dominance","commonality","subspace"),several.ok=TRUE))
  metric<-match.arg(metric); weighting<-match.arg(weighting); coalition_criterion<-match.arg(coalition_criterion)
  if(!isTRUE(bootstrap$aligned)) bootstrap<-cda_bootstrap_align(bootstrap,gap_tol,min_cosine,match_margin)
  run <- function(f,m) cda_importance(f,methods=m,metric=metric,structure_metric=structure_metric,
    potency_metric=potency_metric,weighting=weighting,fit_id=fit_id,tol=tol,
    coalition_criterion=coalition_criterion,max_exact=max_exact)
  point_list <- lapply(methods,function(m) run(bootstrap$reference,m)); point <- do.call(rbind,point_list); rownames(point)<-NULL
  keys <- .boot_importance_key(point)
  if(anyDuplicated(keys)) stop("Duplicate reference estimand keys.",call.=FALSE)
  N <- bootstrap$requested_R; ids<-bootstrap$replicate_log$replicate_id
  if(as.double(nrow(point))*N>2e7) stop("Attribution matrix exceeds 20 million cells; reduce methods or R.",call.=FALSE)
  estimates <- matrix(NA_real_,nrow(point),N,dimnames=list(NULL,ids)); ranks<-estimates
  logs <- vector("list",N*length(methods)); counter<-0L
  linear <- c("raw_coef","pooled_coef","total_coef","structure_total","structure_within","structure_between")
  # When the retained subspace cuts a near tie, refuse aggregate estimands
  # depending on that truncation. Full H/E coalition and deletion measures
  # remain estimable independently of retained directions.
  for(b in seq_len(N)) {
    fb <- bootstrap$fits[[b]]; al <- bootstrap$alignment$axes[bootstrap$alignment$axes$replicate_id==ids[b],,drop=FALSE]
    for(i in seq_along(methods)) {
      m<-methods[i]; counter<-counter+1L; reason<-""; nvalid<-0L
      if(is.null(fb)) reason<-"fit_failed" else {
        result<-tryCatch({
          z<-run(fb,m)
          if(m=="mahalanobis" && !identical(attr(z,"pair_dictionary"),attr(point_list[[i]],"pair_dictionary"))) stop("Pair dictionary mismatch.")
          ax<-which(z$scope=="axis")
          if(length(ax)) {
            eligible<-al[al$identifiable,,drop=FALSE]; j<-match(z$dimension[ax],eligible$matched_dimension)
            good<-!is.na(j); keep<-rep(TRUE,nrow(z)); keep[ax[!good]]<-FALSE
            if(any(good)) {
              rr<-ax[good]; jj<-j[good]; z$dimension[rr]<-eligible$dimension[jj]
              signrow<-z$method_id[rr]%in%linear
              z$estimate[rr[signrow]]<-z$estimate[rr[signrow]]*eligible$sign[jj[signrow]]
            }
            z<-z[keep,,drop=FALSE]
          }
          if(!isTRUE(bootstrap$alignment$boundary_ok[[b]])) z<-z[z$scope!="subspace",,drop=FALSE]
          key<- .boot_importance_key(z); if(anyDuplicated(key)) stop("Duplicate replicate estimand keys.")
          pos<-match(key,keys); if(anyNA(pos)) stop("Unexpected replicate estimand key.")
          good<-is.finite(z$estimate) & is.finite(point$estimate[pos]); pos<-pos[good]
          list(pos=pos,value=z$estimate[good],rank=z$rank[good],n=sum(good))
        },error=function(e) e)
        if(inherits(result,"error")) reason<-conditionMessage(result) else {
          estimates[result$pos,b]<-result$value; ranks[result$pos,b]<-result$rank; nvalid<-result$n
          if(nvalid<nrow(point_list[[i]])) reason<-"Some estimands unavailable (rank, boundary, alignment or undefined value)."
        }
      }
      logs[[counter]]<-data.frame(replicate_id=ids[b],family=m,valid_rows=nvalid,expected_rows=nrow(point_list[[i]]),reason=reason,stringsAsFactors=FALSE)
    }
  }
  structure(list(schema_version="05C.1",point=point,estimates=estimates,ranks=ranks,keys=keys,
    bootstrap_id=bootstrap_id,requested_R=N,scheme=bootstrap$scheme,fit_spec=bootstrap$fit_spec,
    alignment=bootstrap$alignment,replicate_log=bootstrap$replicate_log,method_log=do.call(rbind,logs),
    pair_dictionary=if("mahalanobis"%in%methods) attr(point_list[[match("mahalanobis",methods)]],"pair_dictionary") else NULL,
    interpretation="Exact point estimands recomputed per refit. No imputation. Axis results conditional on accepted matching; no rotated eigenvectors."),class="cda_bootstrap_importance")
}

#' Pointwise bootstrap uncertainty for scalar attribution estimands
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' a <- cda_bootstrap_importance(cda_bootstrap(f,R=20,seed=7),"loss")
#' # Case cda_bootstrap_intervals-01: Withheld at default minimum
#' head(cda_bootstrap_intervals(a)) # intervals withheld by default
#' # Case cda_bootstrap_intervals-02: Illustrative percentile interval
#' head(cda_bootstrap_intervals(a,level=.8,min_valid=10,min_tail=1))
#' # Case cda_bootstrap_intervals-03: Illustrative basic interval
#' head(cda_bootstrap_intervals(a,level=.8,method="basic",min_valid=10,min_tail=1))
cda_bootstrap_intervals <- function(x, level=.95, method=c("percentile","basic","normal"),
                                    min_valid=100L,min_fraction=.8,min_tail=5L) {
  if(!inherits(x,"cda_bootstrap_importance")) stop("Use cda_bootstrap_importance().",call.=FALSE)
  method<-match.arg(method)
  if(!is.numeric(level)||length(level)!=1L||!is.finite(level)||level<=0||level>=1 ||
     !is.numeric(min_fraction)||length(min_fraction)!=1L||!is.finite(min_fraction)||min_fraction<=0||min_fraction>1) stop("Invalid level or min_fraction.",call.=FALSE)
  for(v in list(min_valid,min_tail)) if(!is.numeric(v)||length(v)!=1L||!is.finite(v)||v!=floor(v)||v<1) stop("Minimum counts must be positive integers.",call.=FALSE)
  if(min_valid<2L) stop("min_valid must be at least two.",call.=FALSE)
  a<-x$point; n<-rowSums(is.finite(x$estimates)); N<-x$requested_R; alpha<-(1-level)/2
  a$bootstrap_id<-x$bootstrap_id; a$R_requested<-N; a$R_valid<-n; a$valid_fraction<-n/N
  a$bootstrap_mean<-a$bootstrap_median<-a$bias<-a$bootstrap_se<-a$prob_positive<-a$prob_negative<-rep(NA_real_,nrow(a))
  a$interval_status<-rep("insufficient_valid",nrow(a)); a$interval_reason<-rep("Insufficient usable replications.",nrow(a))
  for(i in seq_len(nrow(a))) {
    z<-x$estimates[i,is.finite(x$estimates[i,])]; theta<-a$estimate[i]
    if(!is.finite(theta)) {a$interval_status[i]<-"undefined_point"; a$interval_reason[i]<-"Reference estimand undefined."; next}
    if(length(z)) {
      a$bootstrap_mean[i]<-mean(z); a$bootstrap_median[i]<-stats::median(z); a$bias[i]<-mean(z)-theta
      a$prob_positive[i]<-mean(z>0); a$prob_negative[i]<-mean(z<0)
    }
    if(length(z)>=2L) a$bootstrap_se[i]<-stats::sd(z)
    if(n[i]<min_valid || n[i]/N<min_fraction || n[i]*alpha+1e-12<min_tail) next
    q<-as.numeric(stats::quantile(z,c(alpha,1-alpha),type=7,names=FALSE))
    ci<-switch(method,percentile=q,basic=2*theta-rev(q),normal=theta-a$bias[i]+c(-1,1)*stats::qnorm(1-alpha)*a$bootstrap_se[i])
    if(any(!is.finite(ci))) next
    a$lower[i]<-ci[1L]; a$upper[i]<-ci[2L]; a$interval_level[i]<-level; a$interval_method[i]<-method
    a$interval_status[i]<-"ok"; a$interval_reason[i]<-if(n[i]<N) "Conditional on usable replicates; assess missingness." else NA_character_
  }
  attr(a,"pair_dictionary")<-x$pair_dictionary
  attr(a,"inference")<-"Pointwise bootstrap intervals; not simultaneous, not BCa. Failed/ambiguous refits excluded and counted. No clipping of endpoints. Coverage not certified."
  a
}
