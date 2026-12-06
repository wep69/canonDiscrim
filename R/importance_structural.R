# Point estimands only. All axis measures use the actual retained directions.
.importance_geometry <- function(fit) {
  if (!inherits(fit,c("cda_fit","cda_term_fit")) ||
      !isTRUE(fit$data_info$method_used %in% c("classical","ridge","shrinkage","term_mlm","stratum_he")))
    stop("Requires a native classical, ridge, shrinkage or term H/E fit.",call.=FALSE)
  s <- cda_sscp(fit); A <- fit$canonical$coefficients
  if (!is.matrix(A) || !ncol(A) || any(!is.finite(A)) || is.null(rownames(A)) ||
      anyDuplicated(rownames(A))) stop("Invalid canonical coefficients; refit.",call.=FALSE)
  mats <- list(total=s$observed$T,within=s$observed$E,between=s$observed$H,
               fitted_within=s$geometry$E,effect_total=s$geometry$H+s$geometry$E)
  for (M in mats) if (!is.matrix(M) || !identical(rownames(M),rownames(A)) ||
                       !identical(colnames(M),rownames(A)) || any(!is.finite(M)))
    stop("Incomplete or incompatible matrix geometry; refit.",call.=FALSE)
  list(A=A,mats=mats,method=fit$data_info$method_used,term=inherits(fit,"cda_term_fit"))
}
# Correlations from a scatter matrix. Normalize both matrix and directions to
# avoid unnecessary overflow. A zero variance has undefined correlation.
.importance_components <- function(M,A) {
  sc <- max(abs(M)); if (sc==0) sc <- 1
  Z <- M/sc; B <- sweep(A,2,apply(abs(A),2,max),"/")
  C <- Z %*% B; v <- colSums(B*C); d <- diag(Z)
  if (any(d<0) || any(v < -1e-10*max(abs(v)))) stop("Invalid scatter variances.",call.=FALSE)
  den <- outer(sqrt(pmax(d,0)),sqrt(pmax(v,0)))
  cor <- C/ifelse(den>0,den,NA_real_)
  if (any(abs(cor)>1+1e-6,na.rm=TRUE)) stop("Scatter correlation outside [-1,1].",call.=FALSE)
  cor[] <- pmax(-1,pmin(1,cor))
  ratio <- sweep(B*C,2,ifelse(v>0,v,NA_real_),"/")
  magnitude <- abs(sweep(B,1,sqrt(pmax(d,0)),"*"))
  magnitude <- sweep(magnitude,2,sqrt(ifelse(v>0,v,NA_real_)),"/")
  list(correlation=cor,ratio=ratio,magnitude=magnitude)
}
.importance_rows <- function(A,z,method,metric,unit,scope="axis",signed=FALSE,
                             rank_absolute=FALSE,weighting=NA_character_,share=NA_real_) {
  if (scope=="subspace") z <- matrix(z,ncol=1)
  out <- lapply(seq_len(ncol(z)),function(k) {
    v <- z[,k]; valid <- is.finite(v); v[!valid] <- NA_real_
    data.frame(variable=rownames(A),dimension=if(scope=="axis") k else NA_integer_,
               axis=if(scope=="axis") colnames(A)[k] else NA_character_,
               method_id=method,metric_id=metric,scope=scope,unit=unit,
               estimate=as.numeric(v),signed=signed,
               rank=rank(-(if(rank_absolute) abs(v) else v),na.last="keep",ties.method="min"),
               status=ifelse(valid,"ok","undefined"),
               reason=ifelse(valid,NA_character_,"zero variance or undefined component"),
               weighting=weighting,retained_share=share,stringsAsFactors=FALSE)
  })
  do.call(rbind,out)
}
.importance_weights <- function(fit,weighting,A) {
  s <- cda_spectral(fit); tab <- s$table; w <- tab$proportion[tab$retained]
  if (length(w)!=ncol(A) || any(!is.finite(w)) || sum(w)<=0) stop("Invalid retained spectrum.",call.=FALSE)
  share <- sum(w)
  if (weighting=="retained") w <- w/share
  list(w=w,share=share)
}
#' Long-form structural correlations and squared associations
#' @param fit Native classical, regularized or term H/E fit.
#' @param metric One or more scatter metrics: total, within, between,
#' fitted_within, effect_total. For term fits between refers to selected H.
#' @return Long table with correlations, squared associations and optional
#' normalized squares. Undefined values remain NA. Rankings use absolute
#' correlations or descending squared values. No inferential claims.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_structure_table-01: Total correlations
#' head(cda_structure_table(f,"total"))
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_structure_table-02: Observed and fitted within correlations
#' head(cda_structure_table(r,c("within","fitted_within")))
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_structure_table-03: Selected hypothesis correlations
#' cda_structure_table(cda_term(m,"Species",reference=FALSE),"between")
cda_structure_table <- function(fit,metric=c("total","within","between","fitted_within","effect_total")) {
  g <- .importance_geometry(fit); metric <- match.arg(metric,several.ok=TRUE)
  out <- lapply(metric,function(m) {
    A <- g$A; r <- .importance_components(g$mats[[m]],A)$correlation; q <- r^2
    # Do not renormalize a partially undefined axis.
    den <- colSums(q); norm <- sweep(q,2,ifelse(den>0,den,NA_real_),"/")
    id <- switch(m,total="structure_total",within="structure_within",between="structure_between",fitted_within="structure_within",effect_total="structure_total")
    rbind(.importance_rows(A,r,id,m,"correlation",signed=TRUE,rank_absolute=TRUE),
          .importance_rows(A,q,"structure_squared",m,"squared_correlation"),
          .importance_rows(A,norm,"normalized_square",m,"fraction"))
  })
  out <- do.call(rbind,out); rownames(out)<-NULL; out
}

#' Eigenvalue-weighted structural potency
#' @param fit Native H/E fit.
#' @param metric Scatter metric used for the squared associations.
#' @param weighting Retained roots normalized to one or global full-spectrum
#' weights (omitted axes contribute no terms; retained share is reported).
#' @return Per-variable structural potency. Not a partition across variables.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_potency-01: Default potency
#' cda_potency(f)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' # Case cda_potency-02: Global weights with truncation
#' cda_potency(t,weighting="global")
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_potency-03: Fitted within geometry
#' cda_potency(r,metric="fitted_within")
cda_potency <- function(fit,metric=c("total","within","between","fitted_within","effect_total"),
                        weighting=c("retained","global")) {
  g <- .importance_geometry(fit); metric <- match.arg(metric); weighting <- match.arg(weighting)
  A <- g$A; w <- .importance_weights(fit,weighting,A)
  r <- .importance_components(g$mats[[metric]],A)$correlation
  .importance_rows(A,as.vector(r^2 %*% w$w),"power",metric,"squared_correlation",
                   scope="subspace",weighting=weighting,share=w$share)
}

#' Parallel and total discriminant ratio coefficients
#' @param fit Native H/E fit.
#' @param weighting Retained or full-spectrum weighting for the separate
#' aggregated fitted parallel ratio, not the historical total DRC.
#' @return Long table distinguishing observed and fitted scatter metrics.
#' The total DRC is a nonadditive magnitude, not a fraction partition.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_drc-01: Classical signed and total DRC
#' head(cda_drc(f))
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' # Case cda_drc-02: Global root weighting
#' cda_drc(t,weighting="global")
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_drc-03: Observed DRC for ridge directions
#' head(cda_drc(r))
cda_drc <- function(fit,weighting=c("retained","global")) {
  g <- .importance_geometry(fit); weighting <- match.arg(weighting); A <- g$A
  w <- .importance_weights(fit,weighting,A)
  e <- .importance_components(g$mats$fitted_within,A)$ratio
  h <- .importance_components(g$mats$between,A)$ratio
  # Thomas (1992), Appendix C: for stabilized directions use the original
  # observed scatter, not H + E_regularized. For a selected term, use its
  # hypothesis plus residual scatter; the global T contains other effects.
  M <- if (g$term) g$mats$between + g$mats$within else g$mats$total
  metric <- if (g$term) "observed_effect_total" else "total"
  d <- .importance_components(M,A)
  if (any(!is.finite(e)) || any(!is.finite(h)) || max(abs(e-h))>1e-5 ||
      max(abs(colSums(e)-1))>1e-7) stop("Inconsistent fitted H/E ratios; inspect numerical diagnostics.",call.=FALSE)
  out <- rbind(.importance_rows(A,e,"parallel_drc","fitted_within","signed_fraction",signed=TRUE),
               .importance_rows(A,h,"parallel_drc","between","signed_fraction",signed=TRUE),
               .importance_rows(A,d$ratio,"parallel_drc",metric,"signed_fraction",signed=TRUE),
               .importance_rows(A,d$magnitude,"total_drc",metric,"dimensionless_magnitude"),
               .importance_rows(A,as.vector(e %*% w$w),"weighted_parallel_drc","fitted_within","signed_fraction",
                                scope="subspace",signed=TRUE,weighting=weighting,share=w$share))
  out$interpretation <- if (g$method=="classical") "classical descriptive" else "descriptive extension"
  out$interpretation[out$metric_id==metric] <- if (g$term) "selected hypothesis plus observed error; term extension" else if (g$method=="classical") "Thomas (1992); Thomas and Zumbo (1996)" else "observed scatter at stabilized directions; Thomas (1992) Appendix C geometry"
  # Retain the old fitted-magnitude estimand under the confirmed name and its
  # original metric for regularized fits only. It is not the observed DRC.
  if (!g$term && g$method!="classical") {
    z <- .importance_components(g$mats$effect_total,A)
    extra <- .importance_rows(A,z$magnitude,"total_drc","effect_total","dimensionless_magnitude")
    extra$interpretation <- "fitted scatter magnitude; descriptive extension, not observed DRC"
    out <- rbind(out,extra)
  }
  rownames(out)<-NULL; out
}
