# Observed SSCP and estimation geometry are deliberately distinct.
.sscp_tol <- function(tol) {
  if (!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) || tol <= 0 || tol >= 1)
    stop("'tol' must be a finite number in (0, 1).", call. = FALSE)
  invisible(tol)
}

.sscp_matrix_diagnostic <- function(M, tol) {
  .sscp_tol(tol)
  if (!is.matrix(M) || !is.numeric(M) || nrow(M) != ncol(M) ||
      nrow(M) < 1L || any(!is.finite(M)))
    stop("Expected a finite, square numeric matrix.", call. = FALSE)
  sc <- max(abs(M)); if (sc == 0) sc <- 1
  Z <- M / sc
  symmetry_error <- max(abs(Z - t(Z)))
  ev <- eigen(.sym(Z), symmetric = TRUE, only.values = TRUE)$values
  ev_scale <- max(abs(ev))
  cutoff <- tol * ev_scale
  rank <- sum(abs(ev) > cutoff)
  psd <- symmetry_error <= tol && min(ev) >= -cutoff
  pd <- psd && min(ev) > cutoff
  data.frame(order = nrow(M), rank = rank,
             symmetry_error = symmetry_error,
             min_eigenvalue = min(ev) * sc, max_eigenvalue = max(ev) * sc,
             eigen_cutoff = cutoff * sc, positive_semidefinite = psd,
             positive_definite = pd,
             condition_number = if (pd) max(ev) / min(ev) else Inf)
}

.build_sscp <- function(fit, moments = NULL, estimated_error = NULL) {
  if (!inherits(fit, "cda_fit")) stop("Expected a one-way cda_fit.", call. = FALSE)
  M <- fit$matrices; wr <- fit$data_info$weights
  method <- fit$data_info$method_used
  if (is.null(moments)) {
    moments <- .group_moments(fit$X, fit$group, fit$case_weights, wr$n_for_df)
  }
  sparse <- identical(method, "sparse")
  resistant <- identical(method, "resistant")
  if (is.null(estimated_error) && !sparse && !resistant) estimated_error <- moments$E
  # A sparse fit has no generalized H/E eigenproblem. Do not substitute the
  # observed pair for an unavailable fitted metric. Legacy resistant fits
  # do not retain their pre-regularization scatter, hence NULL in that case.
  list(schema_version = "0.2A.1", method = method,
       observed = list(H = moments$H, E = moments$E, T = moments$T,
                       group_mass = moments$group_weight,
                       group_rows = moments$group_n,
                       nominal_df_within = moments$df_within,
                       source = "weighted empirical SSCP"),
       geometry = list(H = if (sparse) NULL else M$H,
                       E = if (sparse) NULL else M$E_used,
                       E_estimated = estimated_error,
                       nominal_df_within = if (sparse) NULL else M$df_within,
                       source = if (sparse) "not available: sparse directions" else
                         if (resistant) "resistant estimator (may include ridge)" else
                         if (identical(method, "classical")) "empirical SSCP" else
                         "empirical H with regularized E"),
       weights = list(analytic = isTRUE(wr$has_analytic_weights),
                      frequency = isTRUE(wr$has_frequency),
                      total_case_mass = sum(fit$case_weights)),
       notes = c("Nominal df is a divisor, not an inference authorization.",
                 if (resistant && (isTRUE(wr$has_analytic_weights) || isTRUE(wr$has_frequency)))
                   "Observed SSCP uses case weights; resistant backend currently ignores them.",
                 if (sparse && (isTRUE(wr$has_analytic_weights) || isTRUE(wr$has_frequency)))
                   "Observed SSCP uses case weights; sparse backend currently ignores them."))
}

#' Extract observed and fitted SSCP matrices
#' @param fit A one-way or native term/contrast fit.
#' @return A named list with observed H, E, T and geometry-specific H, E,
#' pre-regularization error scatter (when available), provenance and nominal df.
#' @details The sparse route has no generalized H/E eigenproblem; its geometry
#' matrices are NULL. Term fits contain selected H, full-model H_model and global T.
#' @export
#' @examples
#' f <- cda(y = iris[, 1:4], group = iris$Species, method = "classical")
#' # Case cda_sscp-01: Observed scatter
#' cda_sscp(f)$observed$H
#'
#' r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge", lambda = .2)
#' # Case cda_sscp-02: Fitted ridge scatter
#' cda_sscp(r)$geometry$E
#'
#' w <- cda(y = iris[, 1:4], group = iris$Species, frequency = rep(2, nrow(iris)))
#' # Case cda_sscp-03: Compressed frequencies
#' cda_sscp(w)$observed$group_mass
cda_sscp <- function(fit) {
  if (inherits(fit,"cda_term_fit")) {
    if (is.null(fit$sscp)) stop("Legacy term fit: refit to obtain native SSCP.",call.=FALSE)
    return(fit$sscp)
  }
  if (!inherits(fit, "cda_fit")) stop("Expected a one-way cda_fit or cda_term_fit.", call. = FALSE)
  if (!is.null(fit$sscp)) return(fit$sscp)
  .build_sscp(fit)
}

#' Diagnose observed and fitted SSCP matrices
#' @param fit A one-way or native term/contrast fit.
#' @param tol Relative spectral and symmetry tolerance, in (0, 1).
#' @return A list containing a diagnostic table, observed SSCP closure error,
#' hypothesis rank bound, tolerance, and geometry provenance.
#' @details Condition numbers are infinite for matrices not numerically positive
#' definite. Closure uses independently computed T; no classical inferential
#' interpretation is assigned to a regularized or resistant geometry.
#' @export
#' @examples
#' f <- cda(y = iris[, 1:4], group = iris$Species)
#' # Case cda_matrix_diagnostics-01: Classical matrix diagnostics
#' cda_matrix_diagnostics(f)$matrices
#'
#' r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge", lambda = .2)
#' # Case cda_matrix_diagnostics-02: Ridge closure
#' cda_matrix_diagnostics(r)$closure_error
#'
#' s <- cda(y = cbind(iris[, 1:4], duplicate = iris$Petal.Length),
#'          group = iris$Species, method = "ridge", lambda = .2)
#' # Case cda_matrix_diagnostics-03: Exact collinearity with ridge
#' cda_matrix_diagnostics(s)$matrices
cda_matrix_diagnostics <- function(fit, tol = 1e-10) {
  .sscp_tol(tol)
  x <- cda_sscp(fit); o <- x$observed; g <- x$geometry
  mats <- list(H_obs = o$H, E_obs = o$E, T_obs = o$T,
               H_used = g$H, E_used = g$E, E_estimated = g$E_estimated)
  mats <- Filter(Negate(is.null), mats)
  tab <- do.call(rbind, lapply(names(mats), function(nm) {
    data.frame(matrix = nm, .sscp_matrix_diagnostic(mats[[nm]], tol))
  }))
  term_fit <- inherits(fit,"cda_term_fit")
  closure_H <- if (term_fit) o$H_model else o$H
  closure <- NA_real_
  if (!is.null(closure_H)) {
    scale <- max(abs(o$T), abs(closure_H), abs(o$E)); if (scale == 0) scale <- 1
    closure <- max(abs(o$T / scale - closure_H / scale - o$E / scale))
  }
  h_bound <- if (term_fit) o$hypothesis_df else length(o$group_mass) - 1L
  list(matrices = tab, closure_error = closure, closure_ok = closure <= tol,
       hypothesis_rank_bound = h_bound,
       hypothesis_rank_ok = tab$rank[tab$matrix == "H_obs"] <= h_bound,
       closure_basis = if (is.null(closure_H)) "not applicable: separate raw and stratum geometries" else if (term_fit) "global model H + E" else "one-way H + E",
       tolerance = tol, geometry_source = g$source, notes = x$notes)
}
