#' canonDiscrim: Canonical Discriminant Analysis and Modern Multivariate Discrimination Workflows
#'
#' @description
#' Integrated tools for canonical discriminant analysis, post-MANOVA canonical
#' interpretation, Fisher discrimination, uncertainty/stability, high-dimensional
#' alternatives, treatment confidence-circle visualization, predictive validation,
#' teaching, and audit-ready reporting.
#'
#' @examples
#' # Fit classical CDA on iris
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#'
#' # Summarize canonical dimensions
#' summary(fit)
#'
#' # Confidence circles and overlap grouping
#' cda_confidence_groups(fit, level = 0.95, method = "chi-square")
#'
#' @keywords internal
"_PACKAGE"
