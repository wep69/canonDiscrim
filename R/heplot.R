#' Canonical hypothesis-error plot
#'
#' @description
#' Creates a hypothesis-error (HE) plot in canonical discriminant space using the
#' established `candisc`/`heplots` implementation. For a native one-way `cda_fit`,
#' the multivariate model and `candisc` reference object are created internally.
#' For a `cda_term_fit`, the already fitted generalized canonical object is used.
#'
#' HE plots visualize hypothesis and error SSCP matrices in the low-dimensional
#' space of maximal discrimination. They complement score/centroid plots and the
#' treatment confidence-circle display; they do not replace those displays.
#'
#' @param fit A `cda_fit` or `cda_term_fit` object.
#' @param which Two canonical dimensions to display.
#' @param ... Additional arguments passed to `heplots::heplot()`.
#' @return Invisibly returns the `heplot` object produced by the backend.
#' @examples
#' if (requireNamespace("candisc", quietly = TRUE) &&
#'     requireNamespace("heplots", quietly = TRUE)) {
#'   fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'              data = iris)
#'   cda_heplot(fit)
#' }
#' @export
cda_heplot <- function(fit, which = c(1, 2), ...) {
  .stop_if_missing_pkg("candisc", "canonical HE plots")
  .stop_if_missing_pkg("heplots", "canonical HE plots")
  which <- as.integer(which)
  if (length(which) != 2L || any(which < 1L)) {
    stop("'which' must contain exactly two positive canonical dimension indices.", call. = FALSE)
  }
  cd <- NULL
  if (inherits(fit, "cda_term_fit")) {
    cd <- fit$candisc
  } else if (inherits(fit, "cda_fit")) {
    if (!identical(fit$data_info$geometry_type, "canonical")) {
      stop("Canonical HE plots require classical/ridge/shrinkage canonical geometry.", call. = FALSE)
    }
    cd <- fit$backend_model
    if (is.null(cd) || !inherits(cd, "candisc")) {
      dd <- data.frame(.group = fit$group, fit$X, check.names = FALSE)
      vn <- paste0(".v", seq_len(ncol(fit$X)))
      names(dd) <- c(".group", vn)
      ff <- stats::as.formula(paste0("cbind(", paste(vn, collapse = ","), ") ~ .group"))
      mm <- stats::lm(ff, data = dd)
      cd <- candisc::candisc(mm, term = ".group")
    }
  } else {
    stop("'fit' must be a cda_fit or cda_term_fit object.", call. = FALSE)
  }
  if (max(which) > cd$ndim) stop("Requested HE dimensions are not available.", call. = FALSE)
  heplots::heplot(cd, which = which, ...)
}
