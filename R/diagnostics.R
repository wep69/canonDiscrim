#' Diagnose a canonical discriminant analysis
#'
#' @description
#' Provides a design-aware diagnostic summary including group sizes, p/n ratios,
#' rank and conditioning of the within-group matrix, optional Box's M test,
#' optional multivariate-normality summaries, and Mahalanobis outlier flags.
#' Diagnostics are reported as evidence, not as automatic pass/fail gates.
#'
#' @param fit A `cda_fit` object.
#' @param box_m Run `biotools::boxM()` when available.
#' @param mvn Run per-group multivariate-normality diagnostics through `MVN` when available.
#' @param alpha Reference level for diagnostic flags.
#' @param outlier_quantile Chi-square quantile for a descriptive Mahalanobis flag.
#' @return An object of class `cda_diagnostics`.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#'
#' # Case cda_diagnose-01: Core diagnostics without optional tests
#' cda_diagnose(f,box_m=FALSE)
#'
#' # Case cda_diagnose-02: Outlier sensitivity for simulated contamination
#' d <- simulate_cda("outliers",seed=31)
#' z <- cda(group ~ .,data=d)
#' cda_diagnose(z,box_m=FALSE,outlier_quantile=.95)
#'
#' # Case cda_diagnose-03: Diagnose weighted descriptive fit; tests disabled
#' w <- cda(y=iris[,1:4],group=iris$Species,weights=seq_len(nrow(iris)))
#' cda_diagnose(w)
cda_diagnose <- function(fit, box_m = TRUE, mvn = FALSE, alpha = 0.05,
                         outlier_quantile = 0.975) {
  stopifnot(inherits(fit, "cda_fit"))
  X <- fit$X; g <- fit$group; p <- ncol(X); n <- nrow(X)
  tab <- table(g)
  weighted <- .nonunit_weights(fit)
  if (weighted) { box_m <- FALSE; mvn <- FALSE }
  Sraw <- fit$matrices$raw_pooled_covariance
  if (is.null(Sraw) || anyNA(Sraw)) Sraw <- fit$matrices$pooled_covariance
  Sinv <- try(solve(Sraw), silent = TRUE)
  if (inherits(Sinv, "try-error")) Sinv <- try(qr.solve(Sraw), silent = TRUE)
  md2 <- rep(NA_real_, n)
  if (!inherits(Sinv, "try-error")) {
    for (i in seq_len(n)) {
      mu <- fit$means$groups[as.character(g[i]), ]
      d <- X[i, ] - mu
      md2[i] <- as.numeric(t(d) %*% Sinv %*% d)
    }
  }
  cutoff <- stats::qchisq(outlier_quantile, df = p)
  box <- NULL
  if (box_m && requireNamespace("biotools", quietly = TRUE)) {
    box <- try(biotools::boxM(X, g), silent = TRUE)
    if (inherits(box, "try-error")) box <- NULL
  }
  mvn_res <- NULL
  if (mvn && requireNamespace("MVN", quietly = TRUE)) {
    mvn_res <- lapply(levels(g), function(lv) {
      Xi <- as.data.frame(X[g == lv, , drop = FALSE])
      try(MVN::mvn(Xi, mvn_test = "hz", multivariate_outlier_method = "none", show_new_data = FALSE), silent = TRUE)
    })
    names(mvn_res) <- levels(g)
  }
  warnings <- if (weighted) "Box M and MVN tests disabled for weighted/compressed data; row counts and distances are descriptive." else character()
  if (fit$diagnostics$rank_E < p) warnings <- c(warnings, "Within-group SSCP is rank deficient.")
  if (!is.finite(fit$diagnostics$condition_E) || fit$diagnostics$condition_E > 1e8) warnings <- c(warnings, "Within-group SSCP is severely ill-conditioned.")
  if (any(tab <= p)) warnings <- c(warnings, "At least one group has n <= p; covariance estimation may be unstable.")
  if (n / p < 5) warnings <- c(warnings, "Overall n/p is below 5; inspect stability and regularized alternatives.")
  if (!is.null(box)) {
    pv <- suppressWarnings(as.numeric(box$p.value %||% box$P.value))
    if (length(pv) && is.finite(pv) && pv < alpha) warnings <- c(warnings, "Box's M suggests covariance heterogeneity; use sensitivity analyses rather than an automatic method switch.")
  }
  out <- list(
    sample = data.frame(group = names(tab), n = as.numeric(tab), p = p,
                        n_over_p = as.numeric(tab) / p, row.names = NULL),
    matrix = data.frame(rank_E = fit$diagnostics$rank_E, p = p,
                        condition_E = fit$diagnostics$condition_E,
                        determinant_pooled = tryCatch(det(fit$matrices$pooled_covariance), error = function(e) NA_real_)),
    mahalanobis = data.frame(row = seq_len(n), group = g, md2 = md2,
                             cutoff = cutoff, flagged = md2 > cutoff),
    box_m = box, mvn = mvn_res, alpha = alpha, warnings = unique(warnings)
  )
  class(out) <- "cda_diagnostics"
  out
}

#' @export
print.cda_diagnostics <- function(x, ...) {
  cat("canonDiscrim diagnostics\n")
  print(x$sample, row.names = FALSE)
  cat("\nWithin-group matrix:\n")
  print(x$matrix, row.names = FALSE)
  if (length(x$warnings)) {
    cat("\nDiagnostic notes:\n")
    for (w in x$warnings) cat("- ", w, "\n", sep = "")
  }
  invisible(x)
}
