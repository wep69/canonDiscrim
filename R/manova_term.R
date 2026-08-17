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
cda_manova <- function(fit, test = c("Pillai", "Wilks", "Hotelling-Lawley", "Roy"),
                        method = c("classical", "resampling"), iter = 9999,
                        resampling = c("paramBS", "WildBS"), alpha = 0.05,
                        seed = NULL, para = FALSE, CPU = NULL) {
  stopifnot(inherits(fit, "cda_fit")); method <- match.arg(method)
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
#'
#' @description
#' Adapts `candisc::candisc()` for a selected term in a multivariate linear model.
#' This is the preferred route for factorial MANOVA terms, interactions, and other
#' effects beyond a one-way grouping design.
#'
#' @param model An `mlm` model fitted by `lm(cbind(...) ~ ...)`.
#' @param term Model term to analyze.
#' @param type Hypothesis type passed to `candisc::candisc()`.
#' @param n_dims Number of canonical dimensions to retain.
#' @param ... Additional arguments passed to `candisc::candisc()`.
#' @return A `cda_term_fit` object containing the original candisc result plus a
#'   normalized set of extractors when available.
#' @export
cda_term <- function(model, term, type = c("II", "III", "2", "3"), n_dims = NULL, ...) {
  if (!inherits(model, "mlm")) stop("'model' must inherit from 'mlm'.", call. = FALSE)
  .stop_if_missing_pkg("candisc", "generalized post-MANOVA canonical analysis")
  type <- match.arg(type)
  args <- list(mod = model, term = term, type = type)
  if (!is.null(n_dims)) args$ndim <- n_dims
  cd <- do.call(candisc::candisc, c(args, list(...)))
  out <- list(call = match.call(), model = model, term = term, type = type,
              candisc = cd,
              canonical = list(
                eigenvalues = cd$eigenvalues %||% cd$eigen,
                squared_correlation = cd$canrsq,
                cancor = if (!is.null(cd$canrsq)) sqrt(cd$canrsq) else cd$cancor,
                coefficients = cd$coeffs.raw %||% cd$coeffs,
                structure = cd$structure,
                scores = cd$scores,
                means = cd$means
              ),
              audit = data.frame(step = "backend", decision = "candisc::candisc",
                                 reason = "Generalized term-wise canonical decomposition.",
                                 severity = "info", stringsAsFactors = FALSE))
  class(out) <- "cda_term_fit"
  out
}

#' Mahalanobis distances among group centroids
#'
#' @param fit A `cda_fit` object.
#' @param squared Return squared distances when `TRUE`.
#' @return A distance object.
#' @export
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
cda_univariate <- function(fit, p_adjust = "holm") {
  stopifnot(inherits(fit, "cda_fit"))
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
