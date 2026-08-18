#' Explore multivariate projections with tours
#'
#' @description
#' Prepares or launches a `tourr` grand tour or LDA projection-pursuit tour. Tours
#' complement, rather than replace, the canonical solution by showing how group
#' separation behaves across other low-dimensional projections of the original
#' multivariate space.
#'
#' @param fit A `cda_fit` object.
#' @param type `"grand"` or `"lda_pp"`.
#' @param animate Launch animation when `TRUE`; otherwise return the data/configuration.
#' @param ... Additional arguments passed to `tourr::animate_xy()`.
#' @return Invisibly returns a configuration list, or the animation result.
#' @export
#' @examples
#'#' \dontrun{
#'#'   fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'#'              data = iris)
#'#'   cda_tour(fit)
#'#' }
#'#'
#'#' # Tour with specific dimensions
#'#' \dontrun{
#'#'   cda_tour(fit, dims = c(1, 2))
#'#' }
#'#'
#'#' # Tour for stability assessment
#'#' \dontrun{
#'#'   set.seed(42)
#'#'   cda_tour(fit, type = "stability")
#'#' }
cda_tour <- function(fit, type=c("grand","lda_pp"), animate=interactive(), ...) {
  stopifnot(inherits(fit,"cda_fit")); .stop_if_missing_pkg("tourr", "multivariate tours")
  type <- match.arg(type)
  path <- if (type=="grand") tourr::grand_tour() else tourr::guided_tour(tourr::lda_pp(fit$group))
  cfg <- list(data=fit$X, group=fit$group, type=type, tour_path=path)
  if (!isTRUE(animate)) return(cfg)
  tourr::animate_xy(fit$X, tour_path=path, col=as.integer(fit$group), ...)
}
