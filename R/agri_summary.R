# 07E: explicit routes; failures in one effect never silently remove other effects.
#' Consolidate agricultural effect tables without mixing error strata
#' @param x Agricultural design, stratum or covariance-component fit.
#' @param effects Exact effect labels; NULL uses all available effects.
#' @param type Type II or III for fixed-design effects only.
#' @param methods Attribution families accepted by cda_importance.
#' @param inference None, or route-appropriate classical/parametric inference.
#' @param B Number of null simulation attempts for parametric inference.
#' @param seed Optional seed; each test uses the same reproducible stream.
#' @param adjust None or Holm across the requested family, only when all p-values exist.
#' @return List of effect ledger, long attribution table, adjusted means (fixed designs), and fitted objects.
#' @details No pooled ranking across effects, no automatic test on a descriptive covariance geometry. Failures and unavailable p-values are explicit. Projected means are not unconditional canonical intervals.
#' @export
#' @examples
#' set.seed(41)
#' d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
#' d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
#' d$yield <- 5+3*(d$P=="high")+2*(d$N=="high" & d$P=="high")+rnorm(nrow(d))
#' a <- cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block")
#'
#' # Case cda_agri_summary-01: Effect table for simulated factorial blocks
#' cda_agri_summary(a)$effects
#'
#' # Case cda_agri_summary-02: DRC plus classical inference for each effect
#' cda_agri_summary(a,methods="drc",inference="classical")$importance
#'
#' # Case cda_agri_summary-03: Different design: independent one-factor simulated units
#' b <- cda_agri_design(d,c("height","yield"),"N")
#' cda_agri_summary(b,methods="loss")$means
cda_agri_summary <- function(x,effects=NULL,type=c("II","III"),methods=c("coefficients","structure","drc","loss"),inference=c("none","classical","parametric"),B=199L,seed=NULL,adjust=c("none","holm")) {
  type<-match.arg(type); inference<-match.arg(inference); adjust<-match.arg(adjust)
  route<-if(inherits(x,"cda_agri_fit")) "fixed" else if(inherits(x,"cda_agri_strata")) "strata" else if(inherits(x,"cda_agri_covfit")) "covariance" else stop("Use an agricultural fit.",call.=FALSE)
  available<-switch(route,fixed=x$terms$term,strata=names(x$effects),covariance="contrast")
  if(is.null(effects)) effects<-available
  if(!is.character(effects)||!length(effects)||anyNA(effects)||anyDuplicated(effects)||!all(effects%in%available)) stop("Select distinct exact effect labels.",call.=FALSE)
  if(inference=="classical"&&(route=="covariance"||route=="strata"&&x$route=="mixed"&&is.null(x$fixed_ratio))) stop("Estimated covariance requires parametric inference, not classical MANOVA.",call.=FALSE)
  if(inference=="parametric"&&!(route=="covariance"||route=="strata"&&x$route=="mixed")) stop("Parametric route is for covariance fits or separable mixed fits.",call.=FALSE)
  safe<-function(expr) tryCatch(list(value=force(expr),reason=NA_character_),error=function(e) list(value=NULL,reason=conditionMessage(e)))
  fits<-importance<-tests<-vector("list",length(effects)); rows<-fits
  for(i in seq_along(effects)) {
    e<-effects[i]; f<-safe(switch(route,fixed=cda_agri_term(x,e,type),strata=cda_agri_stratum_cda(x,e),covariance=cda_agri_covariance_cda(x)))
    fits[i]<-list(f$value); a<-if(is.null(f$value)) list(value=NULL,reason=f$reason) else safe(cda_importance(f$value,methods=methods,fit_id=paste0("effect_",i)))
    if(!is.null(a$value)) { a$value$effect<-e; a$value$design_route<-route; a$value$geometry<-if(route=="covariance") "descriptive nugget; not Wald" else if(route=="strata") x$effects[[e]]$stratum else paste("type",type) }
    importance[i]<-list(a$value)
    t<-if(inference=="none") list(value=NULL,reason=NA_character_) else safe(switch(route,fixed=cda_agri_test(f$value,method="classical"),strata=cda_agri_stratum_test(x,e,method=inference,B=B,seed=seed),covariance=cda_agri_covariance_test(x,B=B,seed=seed)))
    tests[i]<-list(t$value); v<-t$value; bounds<-if(is.null(v$p_bounds)) rep(NA_real_,2) else v$p_bounds
    h<-if(route=="strata") x$effects[[e]] else NULL
    rows[[i]]<-data.frame(effect=e,route=route,stratum=if(route=="strata") h$stratum else if(route=="fixed") "unit residual" else "full contrast covariance",geometry_status=if(is.null(f$value)) "failed" else "ok",geometry_reason=f$reason,importance_reason=a$reason,test_method=inference,test_status=if(inference=="none") "not_requested" else if(is.null(v)) "failed" else if(!is.finite(v$p_value)) "incomplete" else "ok",test_reason=t$reason,statistic=if(is.null(v)) NA_character_ else v$statistic,statistic_value=if(is.null(v)) NA_real_ else if(route=="covariance") v$observed else v$value,p_value=if(is.null(v)) NA_real_ else v$p_value,p_lower=bounds[1],p_upper=bounds[2],stringsAsFactors=FALSE)
  }
  tab<-do.call(rbind,rows); tab$p_adjusted<-NA_real_
  if(adjust=="holm"&&all(is.finite(tab$p_value))) tab$p_adjusted<-stats::p.adjust(tab$p_value,"holm")
  names(fits)<-names(tests)<-effects
  list(effects=tab,importance=if(all(vapply(importance,is.null,logical(1)))) data.frame() else do.call(rbind,importance),means=if(route=="fixed") cda_agri_means(x) else NULL,fits=fits,tests=tests,adjustment=adjust,interpretation="Effect-specific geometry; no cross-effect contribution pooling. Holm only for a complete requested family; conditional on valid individual tests.")
}
