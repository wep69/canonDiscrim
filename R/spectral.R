#' Full fitted canonical spectrum and numerical diagnostics
#' @param fit A one-way or native term/contrast fit fitted by a generalized H/E solver.
#' @return List with the full numerical spectrum (including zero roots), rank,
#' retained share, eigen residual, normalization error and conditioning.
#' @details Proportions use all numerically positive roots, not just the retained
#' axes. Relative gaps diagnose near ties; they do not establish significance.
#' Sparse and legacy fits without a stored spectrum require a new compatible fit.
#' @export
#' @examples
#' f <- cda(y = iris[, 1:4], group = iris$Species)
#' # Case cda_spectral-01: Full retained spectrum
#' cda_spectral(f)$table
#' t <- cda(y = iris[, 1:4], group = iris$Species, n_dims = 1)
#' # Case cda_spectral-02: Truncated spectrum
#' cda_spectral(t)$retained_share
#' r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge", lambda = .2)
#' # Case cda_spectral-03: Regularized normalization
#' cda_spectral(r)$normalization_error
cda_spectral <- function(fit) {
  if (!inherits(fit, c("cda_fit","cda_term_fit")) || is.null(fit$canonical$spectrum))
    stop("Full fitted H/E spectrum unavailable; refit with a supported solver.", call. = FALSE)
  fit$canonical$spectrum
}
