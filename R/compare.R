#' Compare complementary discriminant workflows
#'
#' @description
#' Fits selected geometry and predictive methods and summarizes their admissibility,
#' variable-space agreement, and out-of-sample predictive performance where
#' available. No automatic winner is chosen solely from accuracy, AIC, or a single
#' diagnostic.
#'
#' @param fit A baseline `cda_fit` object.
#' @param methods Character vector from `c("classical","ridge","shrinkage","resistant",
#'   "sparse","lda","qda","rda","sda_shrinkage","highdim","mixture")`.
#' @param validate Whether to run predictive resampling for classifiers.
#' @param v Number of folds.
#' @param seed Seed used for validation.
#' @param ... Passed to supported adapters where applicable.
#' @return A `cda_comparison` object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_compare-01: Compare native geometry only
#' cda_compare(f,methods=c("classical","ridge","shrinkage"),validate=FALSE)$geometry_summary
#'
#' # Case cda_compare-02: Predictive comparison on the same original features
#' if (requireNamespace("MASS",quietly=TRUE)) cda_compare(f,methods=c("lda","qda"),v=3,seed=7)$predictive_summary
#'
#' # Case cda_compare-03: Compare agricultural geometries; report status
#' cda_compare(a,methods=c("classical","ridge"),validate=FALSE)$status
cda_compare <- function(fit,
                        methods = c("classical", "ridge", "shrinkage", "resistant", "sparse", "lda"),
                        validate = TRUE, v = 5L, seed = 1234, ...) {
  stopifnot(inherits(fit, "cda_fit"))
  .require_unweighted(fit, "cda_compare")
  geom_methods <- intersect(methods, c("classical", "ridge", "shrinkage", "resistant", "sparse"))
  pred_map <- c(lda = "lda", qda = "qda", rda = "rda", sda_shrinkage = "shrinkage",
                highdim = "highdim", mixture = "mixture")
  geoms <- list(); classifiers <- list(); validations <- list(); status <- list()
  for (m in geom_methods) {
    z <- try(cda(y = fit$X, group = fit$group, method = m, prior = fit$prior), silent = TRUE)
    if (inherits(z, "try-error")) status[[m]] <- as.character(z) else { geoms[[m]] <- z; status[[m]] <- "ok" }
  }
  for (m in intersect(methods, names(pred_map))) {
    pm <- unname(pred_map[m])
    z <- try(cda_classify(fit, method = pm, ...), silent = TRUE)
    if (inherits(z, "try-error")) { status[[m]] <- as.character(z); next }
    classifiers[[m]] <- z; status[[m]] <- "ok"
    if (isTRUE(validate)) {
      vv <- try(cda_validate(fit, method = pm, v = v, seed = seed, ...), silent = TRUE)
      if (!inherits(vv, "try-error")) validations[[m]] <- vv
    }
  }
  # Subspace angles against the classical/baseline fit where a comparable
  # coefficient matrix exists. Angles summarize geometry, not predictive quality.
  geom_summary <- do.call(rbind, lapply(names(geoms), function(m) {
    A <- fit$canonical$coefficients; B <- geoms[[m]]$canonical$coefficients
    q <- min(ncol(A), ncol(B))
    ang <- try(.principal_angles(A[, seq_len(q), drop=FALSE], B[, seq_len(q), drop=FALSE]), silent=TRUE)
    data.frame(method = m, max_principal_angle_deg = if (inherits(ang,"try-error")) NA else max(ang)*180/pi,
               dimensions = q, stringsAsFactors = FALSE)
  }))
  pred_summary <- do.call(rbind, lapply(names(validations), function(m) {
    x <- validations[[m]]$summary
    data.frame(method = m, metric = x$metric, mean = x$mean, sd = x$sd, stringsAsFactors = FALSE)
  }))
  out <- list(methods = methods, geometries = geoms, classifiers = classifiers,
              validations = validations, geometry_summary = geom_summary,
              predictive_summary = pred_summary,
              status = data.frame(method = names(status), status = unlist(status), row.names = NULL),
              capabilities = cda_capabilities(),
              note = "Methods estimate different objects. Geometry, stability, diagnostics, predictive performance, and scientific purpose must be interpreted jointly.")
  class(out) <- "cda_comparison"
  out
}

#' @export
print.cda_comparison <- function(x, ...) {
  cat("canonDiscrim method comparison\n\nStatus:\n")
  print(x$status, row.names = FALSE)
  if (!is.null(x$geometry_summary)) { cat("\nGeometry comparison:\n"); print(x$geometry_summary, row.names = FALSE) }
  if (!is.null(x$predictive_summary)) { cat("\nPredictive validation:\n"); print(x$predictive_summary, row.names = FALSE) }
  cat("\n", x$note, "\n", sep="")
  invisible(x)
}
