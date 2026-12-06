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

## Nomes que aparecem dentro de ggplot2::aes() e facet_*() e que, por
## serem resolvidos na camada, o R CMD check acusa como "no visible
## binding". Sao variaveis do data frame ggplot monta, nao objetos do
## pacote, e a declaracao e o que a documentacao do ggplot2 indica.
utils::globalVariables(c(
  "x", "y", "group", "group_label", "variable", "value", "dimension",
  "correlation", "coefficient", "percent", "name", "item", "estimate",
  "lower", "upper", "median", "sd", "angle_deg", "n_over_p", "md2",
  "flagged", "group1", "group2", "distance", "value_", "label"
))

utils::globalVariables(c("panel", "rank", "interval_status", "draw", "rank_lower", "rank_upper", "column", "row", "matrix_id", "cell_label", "label_colour"))
