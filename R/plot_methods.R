#' Plot canonical stability results
#'
#' @param object A `cda_stability` object.
#' @param type `"coefficients"`, `"structures"`, or `"angles"`.
#' @param dimension Canonical dimension for coefficient/structure interval plots.
#' @param top Optional number of variables with largest absolute reference value.
#' @param ... Reserved for future controls.
#' @return A `ggplot` object.
#' @export
#' @method autoplot cda_stability
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' set.seed(42)
#' stab <- cda_stability(fit, R = 200)
#' ggplot2::autoplot(stab)
#'
#' # Stability plot shows angles and bootstrap estimates
#' p <- ggplot2::autoplot(stab)
#' print(p)
#'
#' # Save stability figure
#' \dontrun{
#'   ggplot2::ggsave("stability.png", plot = p, dpi = 300)
#' }
autoplot.cda_stability <- function(object,
                                   type = c("coefficients", "structures", "angles"),
                                   dimension = 1L, top = NULL, ...) {
  if (!inherits(object, "cda_stability")) stop("'object' must be a cda_stability object.", call. = FALSE)
  .stop_if_missing_pkg("ggplot2", "stability graphics")
  type <- match.arg(type)
  if (type == "angles") {
    a <- object$principal_angles * 180 / pi
    d <- data.frame(
      dimension = factor(rep(seq_len(ncol(a)), each = nrow(a))),
      angle_deg = as.vector(a)
    )
    return(ggplot2::ggplot(d, ggplot2::aes(x = dimension, y = angle_deg)) +
      ggplot2::geom_boxplot(outlier.alpha = 0.35) +
      ggplot2::labs(x = "Principal-angle index", y = "Principal angle (degrees)",
                    title = "Bootstrap stability of the canonical subspace") +
      ggplot2::theme_minimal())
  }
  tab <- if (type == "coefficients") object$coefficients else object$structures
  dim_name <- object$reference$canonical$dimensions$name[as.integer(dimension)]
  if (is.na(dim_name)) stop("Requested canonical dimension is unavailable.", call. = FALSE)
  d <- tab[tab$dimension == dim_name, , drop = FALSE]
  if (!is.null(top)) {
    top <- max(1L, min(as.integer(top), nrow(d)))
    d <- d[order(abs(d$estimate), decreasing = TRUE)[seq_len(top)], , drop = FALSE]
  }
  d$item <- factor(d$item, levels = rev(d$item[order(d$estimate)]))
  ggplot2::ggplot(d, ggplot2::aes(x = estimate, y = item)) +
    ggplot2::geom_vline(xintercept = 0, linewidth = 0.35) +
    ggplot2::geom_errorbarh(ggplot2::aes(xmin = lower, xmax = upper), height = 0.18) +
    ggplot2::geom_point(size = 2.2) +
    ggplot2::labs(x = if (type == "coefficients") "Canonical coefficient" else "Structure correlation",
                  y = NULL,
                  title = paste("Bootstrap", type, "stability:", dim_name),
                  subtitle = paste0(round(100 * object$level), "% descriptive percentile quantiles; matched simple axes")) +
    ggplot2::theme_minimal()
}

#' @export
plot.cda_stability <- function(x, ...) autoplot.cda_stability(x, ...)

#' Plot canonical diagnostic results
#'
#' @param object A `cda_diagnostics` object.
#' @param type `"mahalanobis"` or `"sample"`.
#' @param ... Reserved for future controls.
#' @return A `ggplot` object.
#' @export
#' @method autoplot cda_diagnostics
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' diag <- cda_diagnose(fit)
#' ggplot2::autoplot(diag)
#'
#' # Diagnostic plot shows group sizes and condition
#' p <- ggplot2::autoplot(diag)
#' print(p)
#'
#' # Save high-resolution diagnostic figure
#' \dontrun{
#'   ggplot2::ggsave("diagnostics.png", plot = p, dpi = 300)
#' }
autoplot.cda_diagnostics <- function(object, type = c("mahalanobis", "sample"), ...) {
  if (!inherits(object, "cda_diagnostics")) stop("'object' must be a cda_diagnostics object.", call. = FALSE)
  .stop_if_missing_pkg("ggplot2", "diagnostic graphics")
  type <- match.arg(type)
  if (type == "sample") {
    return(ggplot2::ggplot(object$sample, ggplot2::aes(x = group, y = n_over_p)) +
      ggplot2::geom_hline(yintercept = 1, linetype = 2, linewidth = 0.4) +
      ggplot2::geom_col() +
      ggplot2::labs(x = "Group", y = "n / p", title = "Group sample size relative to dimension") +
      ggplot2::theme_minimal())
  }
  d <- object$mahalanobis
  ggplot2::ggplot(d, ggplot2::aes(x = row, y = md2, colour = group, shape = flagged)) +
    ggplot2::geom_hline(yintercept = unique(d$cutoff)[1], linetype = 2, linewidth = 0.5) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_viridis_d(end = 0.9) +
    ggplot2::labs(x = "Observation", y = expression(D^2), colour = "Group", shape = "Flagged",
                  title = "Within-group Mahalanobis diagnostic",
                  subtitle = "The chi-square cutoff is a descriptive outlier reference") +
    ggplot2::theme_minimal()
}

#' @export
plot.cda_diagnostics <- function(x, ...) autoplot.cda_diagnostics(x, ...)
