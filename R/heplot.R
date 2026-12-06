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
#' @param fit An unweighted classical `cda_fit` or `cda_term_fit` object.
#' @param which Two canonical dimensions to display.
#' @param ... Additional arguments passed to `heplots::heplot()`.
#' @return Invisibly returns the `heplot` object produced by the backend.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' set.seed(26)
#' g <- factor(rep(LETTERS[1:4],each=20))
#' Y <- matrix(rnorm(240),80,3)+rbind(c(0,0,0),c(4,0,0),c(0,3,0),c(0,0,2))[as.integer(g),]
#' colnames(Y) <- c("height","biomass","yield")
#' f3 <- cda(y=Y,group=g)
#'
#' # Case cda_heplot-01: Classical two-dimensional reference HE plot
#' if (requireNamespace("candisc",quietly=TRUE) && requireNamespace("heplots",quietly=TRUE)) cda_heplot(f)
#'
#' # Case cda_heplot-02: Alternative axes in genuine three-dimensional data
#' if (requireNamespace("candisc",quietly=TRUE) && requireNamespace("heplots",quietly=TRUE)) cda_heplot(f3,which=c(1,3))
#'
#' # Case cda_heplot-03: Generalized model with attached reference fit
#' if (requireNamespace("candisc",quietly=TRUE) && requireNamespace("heplots",quietly=TRUE)) {
#'   m <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Width) ~ Species,data=iris)
#'   z <- cda_term(m,"Species",reference=TRUE)
#'   cda_heplot(z)
#' }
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
    if (is.null(cd)) stop("HE reference plot requires an attached candisc object; native HE geometry is planned for phase 06.",call.=FALSE)
  } else if (inherits(fit, "cda_fit")) {
    .require_unweighted(fit, "HE reference backend")
    if (!identical(fit$data_info$method_used, "classical")) {
      stop("HE reference plots currently require classical geometry; fitted regularized HE geometry is pending.", call. = FALSE)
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
