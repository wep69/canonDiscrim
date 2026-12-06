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
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_tour-01: Grand-tour configuration without animation
#' if (requireNamespace("tourr",quietly=TRUE)) cda_tour(f,type="grand",animate=FALSE)
#'
#' # Case cda_tour-02: LDA projection-pursuit configuration
#' if (requireNamespace("tourr",quietly=TRUE)) cda_tour(f,type="lda_pp",animate=FALSE)
#'
#' # Case cda_tour-03: Interactive animation of simulated treatment data
#' \dontrun{
#' cda_tour(a,type="grand",animate=TRUE)
#' }
cda_tour <- function(fit, type=c("grand","lda_pp"), animate=interactive(), ...) {
  stopifnot(inherits(fit,"cda_fit")); .stop_if_missing_pkg("tourr", "multivariate tours")
  type <- match.arg(type)
  path <- if (type=="grand") tourr::grand_tour() else tourr::guided_tour(tourr::lda_pp(fit$group))
  cfg <- list(data=fit$X, group=fit$group, type=type, tour_path=path)
  if (!isTRUE(animate)) return(cfg)
  tourr::animate_xy(fit$X, tour_path=path, col=as.integer(fit$group), ...)
}
