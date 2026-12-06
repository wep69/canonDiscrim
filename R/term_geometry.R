# Term fits intentionally do not inherit from cda_fit: group-only procedures
# must not silently operate on an adjusted hypothesis or dependent design.
.term_design <- function(model,tol) {
  .sscp_tol(tol)
  if (!inherits(model,"mlm")) stop("'model' must inherit from 'mlm'.",call.=FALSE)
  mf <- stats::model.frame(model)
  if (!is.null(stats::model.weights(mf)) || !is.null(stats::model.offset(mf)) ||
      attr(stats::terms(model),"intercept") != 1L)
    stop("Only unweighted intercept models without offset are supported.",call.=FALSE)
  X <- stats::model.matrix(model); Y <- as.matrix(stats::model.response(mf))
  if (nrow(X)!=nrow(Y) || ncol(Y)<2L || any(!is.finite(X)) || any(!is.finite(Y)))
    stop("Invalid multivariate model data.",call.=FALSE)
  q <- qr(X,tol=tol); df <- nrow(X)-q$rank
  if (q$rank!=ncol(X) || df<=0 || model$rank!=q$rank)
    stop("Rank-deficient model design or non-positive residual df.",call.=FALSE)
  if (is.null(colnames(Y))) colnames(Y) <- paste0("Y",seq_len(ncol(Y)))
  if (anyDuplicated(colnames(Y))) stop("Response names must be unique.",call.=FALSE)
  E <- crossprod(qr.resid(q,Y)); T <- crossprod(sweep(Y,2,colMeans(Y),"-"))
  H_model <- crossprod(sweep(qr.fitted(q,Y),2,colMeans(Y),"-"))
  dimnames(E) <- dimnames(T) <- dimnames(H_model) <- list(colnames(Y),colnames(Y))
  list(X=X,Y=Y,qr=q,E=E,T=T,H_model=H_model,df=df)
}
.make_term_fit <- function(model,d,H,hdf,term,type,n_dims,tol,call,contrast=NULL) {
  E <- d$E; T <- d$T; ge <- .generalized_cda(E,H,d$df,n_dims,tol)
  A <- ge$coefficients; dims <- .canonical_dimension_table(ge)
  pooled <- sweep(A,1,sqrt(diag(E)/d$df),"*")
  total <- sweep(A,1,sqrt(diag(T)/(nrow(d$Y)-1)),"*")
  scores <- sweep(d$Y,2,colMeans(d$Y),"-") %*% A
  ss <- list(schema_version="0.2E.1",method="term_mlm",
             observed=list(H=H,E=E,T=T,H_model=d$H_model,T_effect=H+E,
                           nominal_df_within=d$df,hypothesis_df=hdf,
                           source="selected model hypothesis; global total SSCP"),
             geometry=list(H=H,E=E,E_estimated=E,nominal_df_within=d$df,
                           source="classical full-model residual metric"),
             weights=list(analytic=FALSE,frequency=FALSE,total_case_mass=nrow(d$Y)),
             notes=c("T is global observed scatter; selected H+E need not equal T.",
                     "Type III depends on contrast coding; no automatic adjusted centroid interpretation.",
                     "Independent homoscedastic model errors are needed for classical inference."))
  out <- list(call=call,model=model,term=term,type=type,contrast=contrast,candisc=NULL,
              reference_status="not attached",X=d$Y,
              data_info=list(n=nrow(d$Y),p=ncol(d$Y),method_used="term_mlm",
                             variable_names=colnames(d$Y),rows_used=rownames(d$Y)),
              hypothesis=list(id=term,type=type,df=hdf,coding=attr(d$X,"contrasts"),contrast=contrast),
              matrices=list(E=E,E_used=E,H=H,T=T,H_model=d$H_model,T_effect=H+E,
                            pooled_covariance=E/d$df,raw_pooled_covariance=E/d$df,df_within=d$df),
              sscp=ss,canonical=list(dimensions=dims,spectrum=ge$spectrum,
                                     eigenvalues=ge$values,squared_correlation=dims$squared_correlation,
                                     cancor=dims$canonical_correlation,coefficients=A,
                                     coefficients_pooled=pooled,coefficients_total=total,
                                     scores=scores,means=NULL,structure=NULL),
              audit=data.frame(step="hypothesis",decision=type,reason="Native selected H; full model E",severity="info"),
              algorithm_version="cda-term-0.2E")
  class(out) <- "cda_term_fit"; out
}

#' Canonical analysis of an explicit model coefficient contrast
#' @param model Full-rank unweighted multivariate lm with intercept, no offset.
#' @param contrast Numeric matrix (rows are independent contrasts). Columns
#' must be named with exactly the model coefficient names; a named vector is
#' accepted for a single contrast. The tested null is L B = 0.
#' @param n_dims Maximum retained dimensions.
#' @param tol Numerical tolerance.
#' @return A cda_term_fit object (no candisc reference for arbitrary contrasts).
#' @export
#' @examples
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species,data=iris)
#' L <- setNames(c(0,1,0),rownames(coef(m)))
#'
#' # Case cda_contrast-01: Single coefficient contrast
#' cda_contrast(m,L)$canonical$eigenvalues
#'
#' # Case cda_contrast-02: Joint two-row contrast
#' C <- diag(3)[2:3,,drop=FALSE]; colnames(C) <- names(L)
#' cda_contrast(m,C)$hypothesis$df
#'
#' # Case cda_contrast-03: Compare the two nonreference groups
#' L2 <- setNames(c(0,1,-1),names(L))
#' cda_sscp(cda_contrast(m,L2))$observed$H
cda_contrast <- function(model, contrast, n_dims = NULL, tol = 1e-10) {
  d <- .term_design(model,tol)
  if (is.numeric(contrast) && is.null(dim(contrast)))
    contrast <- matrix(contrast,nrow=1L,dimnames=list(NULL,names(contrast)))
  cn <- colnames(d$X)
  if (!is.matrix(contrast) || !is.numeric(contrast) || nrow(contrast)<1L ||
      ncol(contrast)!=length(cn) || any(!is.finite(contrast)) ||
      anyDuplicated(colnames(contrast)) || !setequal(colnames(contrast),cn))
    stop("Contrast must have finite entries and exactly the named coefficient columns.",call.=FALSE)
  L <- contrast[,cn,drop=FALSE]
  if (qr(t(L),tol=tol)$rank != nrow(L)) stop("Contrast rows must be independent.",call.=FALSE)
  # X[,pivot] = Q R; L(X'X)^(-1)L' = Z'Z, Z = R'^(-1)L[,pivot]'.
  R <- qr.R(d$qr); Z <- forwardsolve(t(R),t(L[,d$qr$pivot,drop=FALSE]))
  U <- chol(crossprod(Z)); LB <- L %*% qr.coef(d$qr,d$Y)
  H <- crossprod(forwardsolve(t(U),LB)); dimnames(H) <- dimnames(d$E)
  .make_term_fit(model,d,H,nrow(L),"explicit_contrast","contrast",n_dims,tol,match.call(),contrast=L)
}
