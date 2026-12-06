#' Signed canonical coefficients in explicitly identified scales
#' @param fit Native classical, ridge, shrinkage or generalized term/contrast fit.
#' @param type One or more of raw, pooled_observed, pooled_fitted, total.
#' @return Long data frame of signed estimates, absolute magnitudes, axis-specific
#' ranks, standard deviations and variance-status flags. Not percentages or tests.
#' @details Raw coefficients depend on units. Pooled fitted scaling is the
#' legacy coef(type="pooled") convention, using the fitted error metric;
#' pooled observed uses empirical residual SSCP. Term total means global T.
#' Analytic weights use the nominal frequency divisor, for description only.
#' No inference is supplied. Zero observed variance is flagged, not interpreted
#' as evidence of irrelevance. Tied roots have non-unique individual axes.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_coefficients-01: Classical coefficients
#' head(cda_coefficients(f))
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_coefficients-02: Observed versus fitted residual scaling
#' cda_coefficients(r,c("pooled_observed","pooled_fitted"))
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_coefficients-03: Conditional effect total scaling
#' cda_coefficients(cda_term(m,"Species",reference=FALSE),"total")
cda_coefficients <- function(fit,type=c("raw","pooled_observed","pooled_fitted","total")) {
  if (!inherits(fit,c("cda_fit","cda_term_fit")) || is.null(fit$data_info$method_used) ||
      !fit$data_info$method_used %in% c("classical","ridge","shrinkage","term_mlm","stratum_he"))
    stop("Only native H/E classical, ridge, shrinkage and term fits are supported.",call.=FALSE)
  type <- match.arg(type,several.ok=TRUE)
  A <- fit$canonical$coefficients; s <- cda_sscp(fit)
  df <- s$geometry$nominal_df_within; N <- if (inherits(fit,"cda_term_fit")) fit$data_info$n else fit$data_info$n_frequency
  if (is.null(N)) N <- fit$data_info$weights$n_for_df
  if (is.null(N) || !is.finite(N) || N<=1 || is.null(df) || df<=0 || !is.matrix(A))
    stop("Incomplete fit; refit with the current version.",call.=FALSE)
  S <- list(raw=rep(1,nrow(A)),pooled_observed=sqrt(diag(s$observed$E)/df),
            pooled_fitted=sqrt(diag(s$geometry$E)/df),total=sqrt(diag(s$observed$T)/(N-1)))
  out <- lapply(type,function(k) {
    sc <- S[[k]]; B <- sweep(A,1,sc,"*")
    if (any(!is.finite(B))) stop("Non-finite standardized coefficient.",call.=FALSE)
    do.call(rbind,lapply(seq_len(ncol(B)),function(j) {
      b <- B[,j]; data.frame(variable=rownames(A),dimension=j,axis=colnames(A)[j],
        type=k,metric_id=switch(k,raw="fitted_axis_original_units",pooled_observed="observed_E",pooled_fitted="fitted_E",total="global_T"),
        estimate=as.numeric(b),absolute=abs(as.numeric(b)),rank=rank(-abs(b),ties.method="min"),
        scale=as.numeric(sc),zero_scale=if (k=="raw") FALSE else sc==0,
        unit=if (k=="raw") "original-unit coefficient" else "dimensionless",stringsAsFactors=FALSE)
    }))
  })
  out <- do.call(rbind,out); rownames(out)<-NULL; out
}

#' @export
coef.cda_term_fit <- function(object,type=c("raw","pooled","total"),...) {
  type <- match.arg(type)
  switch(type,raw=object$canonical$coefficients,pooled=object$canonical$coefficients_pooled,
         total=object$canonical$coefficients_total)
}
