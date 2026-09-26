#' Plot canonical discriminant results
#'
#' @description
#' Produces publication-oriented `ggplot2` graphics for canonical scores, group
#' centroids, canonical structures, coefficients, structure heatmaps, coefficient-versus-structure diagnostics, eigenvalue contributions, and centroid-distance heatmaps. Score plots can add treatment/group confidence
#' circles and descriptive overlap-group labels.
#'
#' @param object A `cda_fit` object.
#' @param type Plot type: `"scores"`, `"centroids"`, `"structure"`, `"structure_heatmap"`, `"coefficients"`, `"coef_structure"`, `"eigen"`, or `"distances"`.
#' @param dims Two canonical dimensions for planar plots.
#' @param structure_type Structure matrix used for `type="structure"`.
#' @param coefficient_type Coefficients used for `type="coefficients"`.
#' @param confidence `"none"`, `"chi-square"`, or `"bootstrap-radius"`.
#' @param confidence_level Confidence level for canonical circles.
#' @param sample_size Effective sample-size definition for canonical circles.
#' @param show_groups Display overlap-group letters at centroids.
#' @param show_points Display observations for score plots.
#' @param show_centroids Display group centroids.
#' @param data_ellipse Add descriptive within-group data ellipses to score plots.
#' @param ellipse_level Coverage level for data ellipses.
#' @param show_vectors Add canonical structure vectors to score/centroid plots.
#' @param vector_scale Optional multiplier for structure vectors.
#' @param label_variables Label vectors in structure plots.
#' @param ... Reserved for future graphical controls.
#' @return A `ggplot` object.
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' plot(fit, confidence = "chi-square", show_groups = TRUE)
#' @export
#' @importFrom ggplot2 autoplot
#' @method autoplot cda_fit
autoplot.cda_fit <- function(object, type = c("scores", "centroids", "structure", "structure_heatmap", "coefficients", "coef_structure", "eigen", "distances"),
                             dims = c(1, 2), structure_type = c("pooled", "total", "between"),
                             coefficient_type = c("pooled", "raw", "total"),
                             confidence = c("none", "chi-square", "bootstrap-radius"),
                             confidence_level = 0.95,
                             sample_size = c("frequency", "rows", "kish"),
                             show_groups = TRUE, show_points = TRUE,
                             show_centroids = TRUE, data_ellipse = FALSE, ellipse_level = 0.68,
                             show_vectors = FALSE, vector_scale = NULL,
                             label_variables = TRUE, ...) {
  stopifnot(inherits(object, "cda_fit"))
  type <- match.arg(type); confidence <- match.arg(confidence); sample_size <- match.arg(sample_size)
  structure_type <- match.arg(structure_type); coefficient_type <- match.arg(coefficient_type)
  .stop_if_missing_pkg("ggplot2", "static graphics")
  if (type %in% c("scores", "centroids", "structure", "coefficients")) {
    dims <- as.integer(dims)
    if (length(dims) != 2L || any(dims < 1L) || any(dims > ncol(object$canonical$scores)))
      stop("A two-dimensional plot requires two available canonical dimensions.", call. = FALSE)
  }
  dim_labels <- function(d) {
    z <- object$canonical$dimensions[d, , drop=FALSE]
    pct <- if (all(is.finite(z$proportion))) sprintf(" (%.1f%%)", 100*z$proportion) else ""
    paste0(z$name, pct)
  }

  if (type %in% c("scores", "centroids")) {
    sc <- as.data.frame(object$canonical$scores[, dims, drop=FALSE])
    names(sc)[1:2] <- c("x", "y"); sc$group <- object$group
    ce <- data.frame(group = rownames(object$canonical$centroids),
                     x = object$canonical$centroids[, dims[1]],
                     y = object$canonical$centroids[, dims[2]], row.names=NULL)
    p <- ggplot2::ggplot()
    if (type == "scores" && show_points)
      p <- p + ggplot2::geom_point(data=sc, ggplot2::aes(x=x, y=y, colour=group, shape=group), alpha=0.65)
    if (type == "scores" && isTRUE(data_ellipse)) {
      p <- p + ggplot2::stat_ellipse(data=sc, ggplot2::aes(x=x, y=y, colour=group, group=group),
                                     level=ellipse_level, linewidth=0.55, alpha=0.65)
    }
    cg <- NULL
    if (confidence != "none") {
      cc <- cda_confidence_circles(object, dims=dims, level=confidence_level,
                                   method=confidence, sample_size=sample_size)
      cg <- cda_confidence_groups(object, circles=cc)
      p <- p + ggplot2::geom_path(data=cc$path,
                                  ggplot2::aes(x=x, y=y, group=group, colour=group),
                                  linewidth=0.8, alpha=0.9)
      ce <- merge(ce, cg$membership[, c("group","overlap_letters","overlap_component")],
                  by="group", all.x=TRUE, sort=FALSE)
    }
    if (show_centroids) {
      p <- p + ggplot2::geom_point(data=ce, ggplot2::aes(x=x, y=y), size=3.2) +
        ggplot2::geom_text(data=ce, ggplot2::aes(x=x, y=y, label=group), nudge_y=0.08, check_overlap=TRUE)
    }
    if (show_groups && !is.null(cg)) {
      ce$group_label <- paste0("[", ce$overlap_letters, "]")
      p <- p + ggplot2::geom_text(data=ce, ggplot2::aes(x=x, y=y, label=group_label),
                                  nudge_y=-0.10, fontface="bold", check_overlap=TRUE)
    }
    if (isTRUE(show_vectors)) {
      S <- cda_structure(object, structure_type)[, dims, drop=FALSE]
      span <- max(abs(c(sc$x, sc$y, ce$x, ce$y)), na.rm=TRUE)
      if (!is.finite(span) || span == 0) span <- 1
      if (is.null(vector_scale)) vector_scale <- 0.75 * span
      vd <- data.frame(variable=rownames(S), x=S[,1]*vector_scale, y=S[,2]*vector_scale,
                       row.names=NULL)
      p <- p + ggplot2::geom_segment(data=vd, ggplot2::aes(x=0, y=0, xend=x, yend=y),
                                     inherit.aes=FALSE,
                                     arrow=grid::arrow(length=grid::unit(0.14,"cm")), linewidth=0.45) +
        ggplot2::geom_text(data=vd, ggplot2::aes(x=x, y=y, label=variable),
                           inherit.aes=FALSE, check_overlap=TRUE, size=3)
    }
    p <- p + ggplot2::labs(x=dim_labels(dims[1]), y=dim_labels(dims[2]),
                            shape="Group", colour="Group",
                            title=if (type=="scores") "Canonical discriminant scores" else "Canonical group centroids",
                            subtitle=if (confidence=="chi-square")
                              paste0(round(100*confidence_level), "% conditional chi-square circles; shared letters denote direct circle overlap")
                            else if (confidence=="bootstrap-radius")
                              paste0(round(100*confidence_level), "% bootstrap-radius circles; shared letters denote direct circle overlap") else NULL) +
      ggplot2::scale_colour_viridis_d(end = 0.9) +
      ggplot2::coord_equal() + ggplot2::theme_minimal()
    attr(p, "confidence_grouping") <- cg
    return(p)
  }

  if (type == "structure_heatmap") {
    S <- cda_structure(object, structure_type)
    dd <- as.data.frame(as.table(S), stringsAsFactors=FALSE)
    names(dd) <- c("variable", "dimension", "correlation")
    return(ggplot2::ggplot(dd, ggplot2::aes(x=dimension, y=variable, fill=correlation)) +
      ggplot2::geom_tile() +
      ggplot2::geom_text(ggplot2::aes(label=sprintf("%.2f", correlation)), size=3) +
      ggplot2::scale_fill_gradient2(limits=c(-1,1), midpoint=0) +
      ggplot2::labs(x="Canonical dimension", y=NULL, fill="Correlation",
                    title=paste("Canonical structure heatmap:", structure_type)) +
      ggplot2::theme_minimal())
  }

  if (type == "coef_structure") {
    d1 <- as.integer(dims[1])
    if (!is.finite(d1) || d1 < 1L || d1 > ncol(object$canonical$scores))
      stop("Requested canonical dimension is unavailable.", call.=FALSE)
    A <- stats::coef(object, type=coefficient_type)[, d1]
    S <- cda_structure(object, structure_type)[, d1]
    dd <- data.frame(variable=names(A) %||% rownames(object$canonical$coefficients),
                     coefficient=as.numeric(A), structure=as.numeric(S))
    return(ggplot2::ggplot(dd, ggplot2::aes(x=coefficient, y=structure, label=variable)) +
      ggplot2::geom_hline(yintercept=0, linewidth=0.3) +
      ggplot2::geom_vline(xintercept=0, linewidth=0.3) +
      ggplot2::geom_point(size=2.4) +
      ggplot2::geom_text(nudge_y=0.035, check_overlap=TRUE) +
      ggplot2::labs(x=paste(coefficient_type, "canonical coefficient"),
                    y=paste(structure_type, "structure correlation"),
                    title=paste("Coefficient versus structure:", object$canonical$dimensions$name[d1])) +
      ggplot2::theme_minimal())
  }

  if (type == "structure") {
    S <- cda_structure(object, structure_type)[, dims, drop=FALSE]
    d <- data.frame(variable=rownames(S), x=S[,1], y=S[,2], row.names=NULL)
    p <- ggplot2::ggplot(d, ggplot2::aes(x=0, y=0, xend=x, yend=y)) +
      ggplot2::geom_segment(arrow=grid::arrow(length=grid::unit(0.16, "cm")), linewidth=0.6) +
      ggplot2::geom_hline(yintercept=0, linewidth=0.3) + ggplot2::geom_vline(xintercept=0, linewidth=0.3) +
      ggplot2::coord_equal(xlim=c(-1,1), ylim=c(-1,1)) +
      ggplot2::labs(x=object$canonical$dimensions$name[dims[1]], y=object$canonical$dimensions$name[dims[2]],
                    title=paste("Canonical structure:", structure_type)) + ggplot2::theme_minimal()
    if (label_variables) p <- p + ggplot2::geom_text(ggplot2::aes(x=x, y=y, label=variable), nudge_y=0.035, check_overlap=TRUE)
    return(p)
  }

  if (type == "coefficients") {
    A <- stats::coef(object, type=coefficient_type)[, dims, drop=FALSE]
    d <- data.frame(variable=rownames(A), x=A[,1], y=A[,2], row.names=NULL)
    return(ggplot2::ggplot(d, ggplot2::aes(x=x, y=y, label=variable)) +
      ggplot2::geom_hline(yintercept=0, linewidth=0.3) + ggplot2::geom_vline(xintercept=0, linewidth=0.3) +
      ggplot2::geom_point(size=2.5) + ggplot2::geom_text(nudge_y=0.04, check_overlap=TRUE) +
      ggplot2::labs(x=object$canonical$dimensions$name[dims[1]], y=object$canonical$dimensions$name[dims[2]],
                    title=paste("Canonical coefficients:", coefficient_type)) + ggplot2::theme_minimal())
  }

  if (type == "eigen") {
    d <- object$canonical$dimensions
    d$percent <- 100*d$proportion
    return(ggplot2::ggplot(d, ggplot2::aes(x=factor(name, levels=name), y=percent)) +
      ggplot2::geom_col() + ggplot2::geom_text(ggplot2::aes(label=sprintf("%.1f%%", percent)), vjust=-0.3) +
      ggplot2::labs(x="Canonical dimension", y="Share of discriminating eigenvalue (%)",
                    title="Canonical eigenvalue contribution") + ggplot2::theme_minimal())
  }

  D <- as.matrix(cda_distances(object, squared=FALSE))
  dd <- as.data.frame(as.table(D)); names(dd) <- c("group1","group2","distance")
  ggplot2::ggplot(dd, ggplot2::aes(x=group1, y=group2, fill=distance)) +
    ggplot2::geom_tile() + ggplot2::geom_text(ggplot2::aes(label=sprintf("%.2f", distance)), size=3) +
    ggplot2::labs(x=NULL, y=NULL, fill="Mahalanobis distance", title="Distances among group centroids") +
    ggplot2::theme_minimal()
}

#' @export
plot.cda_fit <- function(x, ...) autoplot.cda_fit(x, ...)
