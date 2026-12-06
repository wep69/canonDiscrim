# Deterministic convex regularization. The tuning target is numerical conditioning,
# not predictive risk or a statistically optimal shrinkage intensity.
.regularize_cov <- function(S, method = c("ridge", "shrinkage"), lambda = NULL,
                            X_within = NULL, condition_max = 1e6, tol = 1e-10) {
  method <- match.arg(method)
  d <- .sscp_matrix_diagnostic(S, tol)
  if (!d$positive_semidefinite) stop("Covariance must be positive semidefinite.", call. = FALSE)
  if (!is.numeric(condition_max) || length(condition_max) != 1L ||
      !is.finite(condition_max) || condition_max <= 1 || condition_max >= 1/tol)
    stop("'condition_max' must be in (1, 1/tol).", call. = FALSE)
  sc <- max(abs(S))
  if (sc <= 0) stop("No positive residual variance; regularization cannot define a scale.", call. = FALSE)
  Z <- .sym(S / sc); p <- ncol(Z)
  # Diagonal target operates in correlation units; strictly positive variances required.
  if (method == "ridge") {
    target_scale <- rep(mean(diag(Z)), p)
  } else {
    target_scale <- diag(Z)
  }
  if (any(!is.finite(target_scale) | target_scale <= 0))
    stop("Target requires positive residual variances; consider ridge or remove constant variables.", call. = FALSE)
  D <- sqrt(target_scale)
  C <- Z / outer(D, D)
  ev <- eigen(.sym(C), symmetric = TRUE, only.values = TRUE)$values
  lo <- max(0, min(ev)); hi <- max(ev)
  # (1-lambda)*C + lambda*I: solve kappa <= condition_max.
  # Divide by condition_max first to avoid avoidable large products.
  delta <- max(0, hi/condition_max - lo)
  required <- delta / (delta + 1 - 1/condition_max)
  automatic <- is.null(lambda)
  if (automatic) lambda <- max(required, min(.25, max(.01, p/(p+50))))
  if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) || lambda < 0 || lambda > 1)
    stop("'lambda' must be a finite number in [0, 1].", call. = FALSE)
  target <- diag(target_scale, nrow = p, ncol = p)
  dimnames(target) <- dimnames(S)
  out <- .sym(((1-lambda)*Z + lambda*target) * sc)
  after <- .sscp_matrix_diagnostic(out, tol)
  if (!after$positive_definite)
    stop("Regularized covariance is not numerically positive definite; increase lambda, rescale variables or use ridge.", call. = FALSE)
  cond_metric <- (hi*(1-lambda)+lambda)/(lo*(1-lambda)+lambda)
  list(S = out, lambda = lambda, engine = paste("native", method),
       method = method, target = target*sc,
       target_type = if (method == "ridge") "scaled_identity" else "diagonal",
       policy = if (automatic) "conditioning_with_heuristic_floor" else "fixed",
       condition_max = condition_max, lambda_minimum = required,
       condition_target_metric = cond_metric,
       target_condition_met = is.finite(cond_metric) && cond_metric <= condition_max*(1+1e-8),
       observed_diagnostics = d, fitted_diagnostics = after,
       tolerance = tol)
}

#' Inspect fitted covariance regularization and precision
#' @param fit A ridge or shrinkage cda_fit created in phase 02D or later.
#' @param precision Compute the fitted precision matrix (inverse covariance)?
#' @return A list with tuning, target, observed and fitted covariance diagnostics,
#' and optionally the precision matrix and inverse residual.
#' @details Ridge uses a scaled identity; shrinkage uses a diagonal target.
#' Automatic tuning is numerical, not an estimator of optimal prediction risk.
#' The condition target for shrinkage is in standardized residual units.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_regularization-01: Fixed ridge intensity
#' cda_regularization(f)$lambda
#' s <- cda(y=iris[,1:4],group=iris$Species,method="shrinkage")
#' # Case cda_regularization-02: Adaptive diagonal shrinkage
#' cda_regularization(s)$target_type
#' x <- cbind(iris[,1:4],duplicate=iris$Petal.Length)
#' a <- cda(y=x,group=iris$Species,method="ridge")
#' # Case cda_regularization-03: Precision under collinearity
#' cda_regularization(a,precision=TRUE)$inverse_residual
cda_regularization <- function(fit, precision = FALSE) {
  if (!inherits(fit,"cda_fit") || is.null(fit$regularization$target_type))
    stop("Refit with native ridge or shrinkage from phase 02D or later.", call. = FALSE)
  if (!is.logical(precision) || length(precision)!=1L || is.na(precision))
    stop("'precision' must be TRUE or FALSE.", call.=FALSE)
  out <- fit$regularization
  out$observed_covariance <- fit$matrices$raw_pooled_covariance
  if (precision) {
    P <- chol2inv(chol(out$S)); dimnames(P) <- dimnames(out$S)
    out$precision <- P
    out$inverse_residual <- max(abs(out$S %*% P - diag(ncol(P))))
  }
  out
}
