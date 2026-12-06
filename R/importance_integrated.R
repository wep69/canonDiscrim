# Common point-result schema. Extra rank and weighting fields are intentionally
# kept in the R table; the transport schema describes the subset of core fields.
.importance_record <- function(variable,method,metric,scope,unit,estimate,rank,
                               signed,fit_id,estimand,dimension=NA_integer_,
                               contrast_id=NA_character_,denominator=NA_real_,
                               weighting=NA_character_,retained_share=NA_real_) {
  valid <- is.finite(estimate); estimate[!valid] <- NA_real_
  data.frame(fit_id=fit_id,variable=variable,method_id=method,estimand=estimand,
    metric_id=metric,scope=scope,unit=unit,dimension=as.integer(dimension),
    contrast_id=contrast_id,estimate=estimate,denominator=denominator,signed=signed,
    status=ifelse(valid,"ok","undefined"),
    reason=ifelse(valid,NA_character_,"zero variance or undefined component"),
    bootstrap_id=NA_character_,R_requested=NA_integer_,R_valid=NA_integer_,
    lower=NA_real_,upper=NA_real_,interval_level=NA_real_,interval_method=NA_character_,
    rank=rank,weighting=weighting,retained_share=retained_share,
    stringsAsFactors=FALSE)
}

#' Integrate point-estimate variable attribution tables
#' @param fit Native H/E fit.
#' @param methods Families: coefficients, structure, potency, drc, singh,
#' mahalanobis, loss, shapley, dominance. If omitted, centroid-only families are omitted for term fits.
#' @param metric Observed or fitted covariance for distances and deletion loss.
#' @param structure_metric Scatter metrics for structural tables.
#' @param potency_metric Scatter metric for potency.
#' @param weighting Retained or global spectrum weighting.
#' @param fit_id User-specified identifier for this fit, unique across combined fits.
#' @param bootstrap Optional cda_bootstrap object from exactly this fit; returns default pointwise percentile summary. Use cda_bootstrap_importance and cda_bootstrap_intervals for configurable inference.
#' @param tol Relative conditioning tolerance for distance and deletion loss.
#' @param coalition_criterion Criterion for exact Shapley and general dominance.
#' @param max_exact Maximum number of variables for exact coalition enumeration.
#' @return Long data frame with explicit estimand, scope, metric, units and rank.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_importance-01: Default multimethod table
#' head(cda_importance(f))
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_importance-02: Singh and loss for ridge
#' head(cda_importance(r,c("singh","loss")))
#'
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_importance-03: Generalized effect table
#' head(cda_importance(cda_term(m,"Species",reference=FALSE)))
cda_importance <- function(fit,methods=c("coefficients","structure","potency","drc","singh","loss"),
                           metric=c("fitted","observed"),
                           structure_metric=c("total","within","between"),
                           potency_metric="total",weighting=c("retained","global"),
                           fit_id="fit",bootstrap=NULL,tol=1e-10,
                           coalition_criterion=c("pillai","log_wilks","hotelling_lawley","roy"),max_exact=12L) {
  g <- .importance_geometry(fit)
  if (!is.character(fit_id) || length(fit_id)!=1L || is.na(fit_id) || !nzchar(fit_id))
    stop("fit_id must be a nonempty character identifier.",call.=FALSE)
  if(missing(methods) && g$term) methods <- setdiff(methods,"singh")
  methods <- match.arg(methods,c("coefficients","structure","potency","drc","singh","mahalanobis","loss","shapley","dominance","commonality","subspace"),several.ok=TRUE)
  metric <- match.arg(metric); weighting <- match.arg(weighting)
  coalition_criterion <- match.arg(coalition_criterion)
  if (!is.null(bootstrap)) {
    if (!inherits(bootstrap,"cda_bootstrap") || !identical(fit,bootstrap$reference))
      stop("Bootstrap must be a cda_bootstrap object from exactly this reference fit.",call.=FALSE)
    return(cda_bootstrap_intervals(cda_bootstrap_importance(bootstrap,methods=methods,
      metric=metric,structure_metric=structure_metric,potency_metric=potency_metric,
      weighting=weighting,fit_id=fit_id,tol=tol,coalition_criterion=coalition_criterion,max_exact=max_exact)))
  }
  make <- function(...) .importance_record(...,fit_id=fit_id)
  structural <- function(a) {
    make(variable=a$variable,method=a$method_id,metric=a$metric_id,scope=a$scope,unit=a$unit,
         estimate=a$estimate,rank=a$rank,signed=a$signed,estimand=if ("interpretation" %in% names(a)) paste(a$method_id,a$interpretation,sep=": ") else a$method_id,
         dimension=a$dimension,weighting=a$weighting,retained_share=a$retained_share)
  }
  coalition_record <- function(a,m) make(variable=a$variable,method=m,
    metric=paste(metric,"HE_fixed",a$criterion,sep="_"),scope="global",unit="value_unit",
    estimate=a$estimate,rank=a$rank,signed=TRUE,denominator=a$full_value,
    estimand=paste("exact marginal attribution of",a$criterion))
  ans <- lapply(methods,function(m) switch(m,
    subspace=structural(cda_subspace_importance(fit,tol=tol)),
    commonality={a<-cda_commonality(fit,coalition_criterion,metric,max_exact,tol)$variables;
      rbind(make(variable=a$variable,method="commonality",metric=paste(metric,"HE_fixed",a$criterion,"unique",sep="_"),scope="global",unit="value_unit",estimate=a$unique,rank=rank(-a$unique,ties.method="min"),signed=TRUE,denominator=a$full_value,estimand="unique commonality"),
      make(variable=a$variable,method="commonality",metric=paste(metric,"HE_fixed",a$criterion,"shared_involving",sep="_"),scope="global",unit="value_unit",estimate=a$shared_involving,rank=rank(-a$shared_involving,ties.method="min"),signed=TRUE,denominator=a$full_value,estimand="overlapping shared commonality; not additive across variables"))},
    shapley=coalition_record(cda_shapley(fit,coalition_criterion,metric,max_exact=max_exact,tol=tol),"shapley"),
    dominance=coalition_record(cda_dominance(fit,coalition_criterion,metric,max_exact,tol)$general,"dominance"),
    coefficients={a<-cda_coefficients(fit); make(variable=a$variable,
      method=ifelse(a$type=="raw","raw_coef",ifelse(a$type=="total","total_coef","pooled_coef")),
      metric=a$metric_id,scope="axis",unit=a$unit,estimate=a$estimate,rank=a$rank,
      signed=TRUE,estimand=a$type,dimension=a$dimension)},
    structure=structural(cda_structure_table(fit,structure_metric)),
    potency=structural(cda_potency(fit,potency_metric,weighting)),
    drc=structural(cda_drc(fit,weighting)),
    singh={a<-cda_singh(fit,metric,tol); rbind(make(variable=a$variable,method="singh",
      metric=paste0(metric,"_pooled_covariance"),scope="global",unit="signed_fraction",
      estimate=a$fraction,rank=ifelse(is.finite(a$fraction),a$rank,NA_real_),signed=TRUE,
      estimand="equal centroid pairs; signed Singh decomposition",denominator=a$total_distance_squared),
      make(variable=a$variable,method="singh",metric=paste0(metric,"_pooled_covariance_abs_sum"),
      scope="global",unit="fraction",estimate=a$absolute_fraction,
      rank=ifelse(is.finite(a$absolute_fraction),a$absolute_rank,NA_real_),signed=FALSE,
      estimand="absolute value of signed pair sum, normalized as biotools",denominator=a$absolute_total))},
    mahalanobis={a<-cda_mahalanobis(fit,metric,tol); make(variable=a$variable,method="mahalanobis_signed",
      metric=paste0(metric,"_pooled_covariance"),scope="pairwise",unit="squared_distance",
      estimate=a$contribution,rank=stats::ave(a$contribution,a$pair_id,FUN=function(x)rank(-x,ties.method="min")),
      signed=TRUE,estimand="signed contribution to squared centroid distance",contrast_id=a$pair_id,
      denominator=a$distance_squared)},
    loss={a<-cda_discrimination_loss(fit,metric,tol); make(variable=a$variable,method=a$method_id,
      metric=paste0(metric,"_HE_fixed"),scope="global",
      unit=ifelse(a$method_id=="wilks_partial","log_ratio",ifelse(a$method_id=="roy_loss","root_difference","trace_difference")),
      estimate=a$estimate,rank=a$rank,signed=FALSE,estimand="full minus reduced; fixed principal submatrices")}
  ))
  out <- do.call(rbind,ans); rownames(out)<-NULL
  # A pair identifier is local to this fit, but retain its mapping in metadata.
  if("mahalanobis" %in% methods) {
    pairs <- cda_mahalanobis(fit,metric,tol)
    attr(out,"pair_dictionary") <- unique(pairs[c("pair_id","group1","group2")])
  }
  if(identical(fit$complex_design$route,"nonseparable_descriptive")) {
    out$estimand<-paste(out$estimand,"descriptive design-normalized contrast / nugget metric, not Wald decomposition",sep="; ")
    attr(out,"geometry_scope")<-"nonseparable_descriptive"
  }
  attr(out,"fit_method") <- g$method
  attr(out,"inference") <- "point estimates only; no bootstrap or tests"
  out
}

#' Compare point importance columns without mixing scales
#' @param x Table returned by cda_importance for a single fit.
#' @param value Rank or estimate. Raw estimates may have different units.
#' @return List of a wide table and a dictionary identifying each column.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_importance_compare-01: Loss rankings
#' cda_importance_compare(cda_importance(f,"loss"))
#'
#' a <- cda_importance(f,"mahalanobis")
#' # Case cda_importance_compare-02: Pairwise estimates
#' cda_importance_compare(a,"estimate")
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_importance_compare-03: Singh ranking for ridge
#' cda_importance_compare(cda_importance(r,"singh"))
cda_importance_compare <- function(x,value=c("rank","estimate")) {
  value <- match.arg(value)
  key <- c("method_id","metric_id","scope","unit","dimension","contrast_id","weighting")
  if(!is.data.frame(x) || !all(c("fit_id","variable",value,key) %in% names(x)) ||
     !nrow(x) || length(unique(x$fit_id))!=1L) stop("Expected a nonempty table for one fit.",call.=FALSE)
  labels <- do.call(paste,c(lapply(x[key],function(z) ifelse(is.na(z),"",as.character(z))),sep="|"))
  # Check uniqueness instead of silently taking the first estimate.
  if(anyDuplicated(data.frame(variable=x$variable,column=labels))) stop("Duplicate variable/estimand rows.",call.=FALSE)
  labs <- unique(labels); v <- unique(x$variable)
  dict <- x[match(labs,labels),key,drop=FALSE]; dict$column <- paste0("m",seq_along(labs))
  out <- data.frame(variable=v,stringsAsFactors=FALSE)
  for(i in seq_along(labs)) { a<-x[labels==labs[i],,drop=FALSE]; out[[dict$column[i]]]<-a[[value]][match(v,a$variable)] }
  rownames(dict)<-NULL
  list(table=out,columns=dict,value=value,pair_dictionary=attr(x,"pair_dictionary"))
}
