#' MANOVA summary associated with a CDA fit
#'
#' @description
#' Computes the classical one-way MANOVA table from the variables used in `cda()`.
#' For multi-factor multivariate linear models use `cda_term()` together with the
#' original `mlm` object.
#'
#' @param fit A `cda_fit` object.
#' @param test Classical MANOVA statistic passed to `summary.manova()`.
#' @param method `"classical"` or `"resampling"`.
#' @param iter,resampling,alpha,seed,para,CPU Controls forwarded to `MANOVA.RM::MANOVA.wide()` for resampling inference.
#' @return A classical MANOVA summary or a `MANOVA.RM` result object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_manova-01: Pillai test for independent Iris observations
#' cda_manova(f,test="Pillai")
#'
#' # Case cda_manova-02: Wilks for simulated agricultural treatments
#' cda_manova(a,test="Wilks")
#'
#' # Case cda_manova-03: Hotelling-Lawley for a different criterion
#' cda_manova(f,test="Hotelling-Lawley")
cda_manova <- function(fit, test = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
                        method = c("classical", "resampling"), iter = 9999,
                        resampling = c("paramBS", "WildBS"), alpha = 0.05,
                        seed = NULL, para = FALSE, CPU = NULL) {
  stopifnot(inherits(fit, "cda_fit")); method <- match.arg(method)
  .require_unweighted(fit, "cda_manova")
  if (method == "classical") {
    test <- match.arg(test)
    Y <- fit$X; g <- fit$group
    dat <- data.frame(g = g)
    mv <- stats::manova(Y ~ g, data = dat)
    return(summary(mv, test = test))
  }
  .stop_if_missing_pkg("MANOVA.RM", "resampling-based MANOVA")
  resampling <- match.arg(resampling)
  vn <- paste0(".y", seq_len(ncol(fit$X)))
  dat <- data.frame(.group=fit$group, fit$X, check.names=FALSE)
  names(dat) <- c(".group",vn)
  ff <- stats::as.formula(paste0("cbind(",paste(vn,collapse=","),") ~ .group"))
  args <- list(formula=ff, data=dat, iter=as.integer(iter), alpha=alpha,
               resampling=resampling, para=para)
  if (!is.null(seed)) args$seed <- seed
  if (!is.null(CPU)) args$CPU <- CPU
  do.call(MANOVA.RM::MANOVA.wide,args)
}

#' Generalized post-MANOVA canonical analysis for one model term
#' @param model Full-rank, unweighted multivariate lm with an intercept and no offset.
#' @param term Model term label.
#' @param type Type II (hierarchical) or III (conditional on all other columns).
#' @param n_dims Maximum retained dimensions.
#' @param ... Optional arguments to the separate candisc reference backend.
#' @param reference Attach candisc reference when installed? Native fit does not require it.
#' @param tol Numerical rank tolerance.
#' @return A cda_term_fit object with native SSCP, spectrum and coefficients.
#' @export
#' @examples
#' m <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Length,Petal.Width)~Species,data=iris)
#' # Case cda_term-01: One-way hypothesis
#' cda_term(m,"Species",reference=FALSE)$canonical$eigenvalues
#' m2 <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_term-02: Adjusted group effect
#' cda_sscp(cda_term(m2,"Species",reference=FALSE))$observed$H
#' # Case cda_term-03: Conditional covariate effect
#' cda_term(m2,"Petal.Length",type="III",reference=FALSE)$canonical$dimensions
cda_term <- function(model, term, type = c("II", "III", "2", "3"), n_dims = NULL, ...,
                     reference = TRUE, tol = 1e-10) {
  type <- match.arg(type); type <- if (type %in% c("II","2")) "II" else "III"
  d <- .term_design(model,tol)
  labels <- attr(stats::terms(model),"term.labels")
  j <- match(term,labels)
  if (length(term)!=1L || is.na(j)) stop("Unknown or non-unique model term.", call.=FALSE)
  assign <- attr(d$X,"assign")
  keep <- rep(TRUE,ncol(d$X))
  if (type == "II") {
    factors <- attr(stats::terms(model),"factors") > 0
    # Exclude strict higher-order terms containing the target term.
    supersets <- vapply(seq_along(labels),function(k)
      k!=j && all(!factors[,j] | factors[,k]) && any(!factors[,j] & factors[,k]),logical(1))
    keep <- !assign %in% which(supersets)
  }
  lo <- keep & assign!=j
  qhi <- qr(d$X[,keep,drop=FALSE],tol=tol)
  qlo <- qr(d$X[,lo,drop=FALSE],tol=tol)
  hdf <- qhi$rank-qlo$rank
  if (hdf<=0) stop("Term is not estimable.",call.=FALSE)
  effect <- qr.fitted(qhi,d$Y)-qr.fitted(qlo,d$Y)
  H <- crossprod(effect); dimnames(H) <- dimnames(d$E)
  out <- .make_term_fit(model,d,H,hdf,term,type,n_dims,tol,match.call())
  if (!is.logical(reference) || length(reference)!=1L || is.na(reference)) stop("'reference' must be TRUE or FALSE.",call.=FALSE)
  if (reference && requireNamespace("candisc",quietly=TRUE)) {
    args <- c(list(mod=model,term=term,type=type),if (!is.null(n_dims)) list(ndim=n_dims),list(...))
    ref <- tryCatch(do.call(candisc::candisc,args),error=function(e) e)
    if (inherits(ref,"error")) {
      out$reference_status <- conditionMessage(ref)
      warning("Native term fit succeeded; candisc reference failed: ",out$reference_status,call.=FALSE)
    } else {
      out$candisc <- ref; out$reference_status <- "attached, not a numerical certification"
      # Reference means remain in out$candisc; do not mix coordinate systems.
    }
  } else if (length(list(...))) stop("Additional arguments require the candisc reference backend.",call.=FALSE)
  out
}

#' Mahalanobis distances among group centroids
#'
#' @param fit A `cda_fit` object.
#' @param squared Return squared distances when `TRUE`.
#' @return A distance object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_distances-01: Mahalanobis distances
#' cda_distances(f)
#'
#' # Case cda_distances-02: Squared distance in fitted ridge metric
#' cda_distances(r,squared=TRUE)
#'
#' # Case cda_distances-03: Simulated treatment distances
#' cda_distances(a,squared=TRUE)
cda_distances <- function(fit, squared = FALSE) {
  stopifnot(inherits(fit, "cda_fit"))
  M <- fit$means$groups
  S <- fit$matrices$pooled_covariance
  Sinv <- try(solve(S), silent = TRUE)
  if (inherits(Sinv, "try-error")) Sinv <- qr.solve(S)
  lev <- rownames(M); D <- matrix(0, nrow(M), nrow(M), dimnames = list(lev, lev))
  for (i in seq_len(nrow(M))) for (j in seq_len(nrow(M))) {
    d <- M[i, ] - M[j, ]
    D[i, j] <- as.numeric(t(d) %*% Sinv %*% d)
  }
  if (!squared) D <- sqrt(pmax(D, 0))
  stats::as.dist(D)
}

#' Univariate follow-up summaries
#'
#' @description
#' Fits one-way ANOVA models for each quantitative variable. These summaries are
#' complementary to, not replacements for, the multivariate analysis. Multiplicity
#' adjustment is provided for the omnibus p-values.
#'
#' @param fit A `cda_fit` object.
#' @param p_adjust Multiplicity adjustment method.
#' @return A data frame.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_univariate-01: Holm-adjusted follow-up
#' cda_univariate(f,p_adjust="holm")
#'
#' # Case cda_univariate-02: Unadjusted descriptive follow-up
#' cda_univariate(f,p_adjust="none")
#'
#' # Case cda_univariate-03: Bonferroni adjustment for simulated treatments
#' cda_univariate(a,p_adjust="bonferroni")
cda_univariate <- function(fit, p_adjust = "holm") {
  stopifnot(inherits(fit, "cda_fit"))
  .require_unweighted(fit, "cda_univariate")
  ans <- lapply(seq_len(ncol(fit$X)), function(j) {
    dat <- data.frame(y = fit$X[, j], group = fit$group)
    tab <- summary(stats::aov(y ~ group, data = dat))[[1]]
    data.frame(variable = colnames(fit$X)[j], df_group = tab[1, "Df"],
               df_error = tab[2, "Df"], F = tab[1, "F value"], p_value = tab[1, "Pr(>F)"])
  })
  out <- do.call(rbind, ans)
  out$p_adjusted <- stats::p.adjust(out$p_value, method = p_adjust)
  rownames(out) <- NULL
  out
}
