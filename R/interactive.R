#' Interactive canonical score plot
#'
#' @description
#' Creates an interactive two- or three-dimensional canonical score plot using
#' `plotly`. In two dimensions, classical chi-square or bootstrap-radius confidence
#' circles can be displayed together with treatment/group overlap labels. In three
#' dimensions, optional within-group data ellipsoid wireframes and canonical
#' structure vectors can be added.
#'
#' @param fit A `cda_fit` object.
#' @param dims Two or three canonical dimensions.
#' @param confidence `"none"`, `"chi-square"`, or `"bootstrap-radius"`.
#' @param confidence_level Confidence level.
#' @param sample_size Effective sample-size definition.
#' @param show_groups Show confidence-overlap letters in 2D.
#' @param data_ellipsoids Add descriptive within-group data ellipsoid wireframes in 3D.
#' @param ellipse_level Probability content used for 3D data ellipsoids.
#' @param show_vectors Add canonical structure vectors in 3D.
#' @param vector_scale Optional 3D vector multiplier.
#' @param source Plotly source identifier; useful for linked Shiny interactions.
#' @param seed Reproducibility seed for the `bootstrap-radius` circles.
#' @param R Number of bootstrap replicates when `confidence = "bootstrap-radius"`.
#' @return A `plotly` object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' set.seed(26)
#' g <- factor(rep(LETTERS[1:4],each=20))
#' Y <- matrix(rnorm(240),80,3)+rbind(c(0,0,0),c(4,0,0),c(0,3,0),c(0,0,2))[as.integer(g),]
#' colnames(Y) <- c("height","biomass","yield")
#' f3 <- cda(y=Y,group=g)
#'
#' # Case plot_interactive-01: 2D score plot without intervals
#' if (requireNamespace("plotly",quietly=TRUE)) plot_interactive(f,confidence="none")
#'
#' # Case plot_interactive-02: 2D conditional confidence circles
#' if (requireNamespace("plotly",quietly=TRUE)) plot_interactive(f,confidence="chi-square",confidence_level=.9)
#'
#' # Case plot_interactive-03: True three-axis simulated data with descriptive ellipsoids
#' if (requireNamespace("plotly",quietly=TRUE)) plot_interactive(f3,dims=1:3,data_ellipsoids=TRUE,show_vectors=TRUE)
plot_interactive <- function(fit, dims=c(1,2), confidence=c("chi-square","none","bootstrap-radius"),
                             confidence_level=0.95, sample_size=c("frequency","rows","kish"),
                             show_groups=TRUE, data_ellipsoids=FALSE, ellipse_level=0.68,
                             show_vectors=FALSE, vector_scale=NULL, source="canonical",
                             seed=NULL, R=999) {
  stopifnot(inherits(fit,"cda_fit")); .stop_if_missing_pkg("plotly", "interactive graphics")
  confidence <- match.arg(confidence); sample_size <- match.arg(sample_size); dims <- as.integer(dims)
  if (!(length(dims) %in% c(2L,3L)) || any(dims < 1L) || any(dims > ncol(fit$canonical$scores)))
    stop("'dims' must contain two or three available canonical dimensions.", call.=FALSE)
  sc <- as.data.frame(fit$canonical$scores[,dims,drop=FALSE]); sc$group <- fit$group
  sc$id <- seq_len(nrow(sc))
  if (length(dims)==3L) {
    names(sc)[1:3] <- c("x","y","z")
    ce <- as.data.frame(fit$canonical$centroids[,dims,drop=FALSE]); names(ce)[1:3] <- c("x","y","z"); ce$group <- rownames(ce)
    p <- plotly::plot_ly(sc, x=~x, y=~y, z=~z, type="scatter3d", mode="markers",
                         color=~group, symbol=~group, key=~id, source=source,
                         text=~paste0("Observation: ",id,"<br>Group: ",group), hoverinfo="text")
    p <- plotly::add_trace(p, data=ce, x=~x, y=~y, z=~z, type="scatter3d", mode="markers+text",
                           text=~group, hoverinfo="text", marker=list(size=7), name="Centroids", inherit=FALSE)
    if (isTRUE(data_ellipsoids)) {
      for (lv in levels(fit$group)) {
        Zg <- sc[sc$group == lv, c("x","y","z"), drop=FALSE]
        if (nrow(Zg) <= 3L) next
        wire <- .cda_ellipsoid_wireframe(colMeans(Zg), stats::cov(Zg), level=ellipse_level)
        p <- plotly::add_trace(p, data=wire, x=~x, y=~y, z=~z, type="scatter3d", mode="lines",
                               name=paste0(lv," data ellipsoid"), hoverinfo="name",
                               line=list(width=2), inherit=FALSE, showlegend=FALSE)
      }
    }
    if (isTRUE(show_vectors)) {
      S <- cda_structure(fit, "pooled")[, dims, drop=FALSE]
      span <- max(abs(unlist(sc[c("x","y","z")])), na.rm=TRUE)
      if (!is.finite(span) || span == 0) span <- 1
      if (is.null(vector_scale)) vector_scale <- 0.75 * span
      for (j in seq_len(nrow(S))) {
        v <- as.numeric(S[j,]) * vector_scale
        vd <- data.frame(x=c(0,v[1]), y=c(0,v[2]), z=c(0,v[3]))
        p <- plotly::add_trace(p, data=vd, x=~x, y=~y, z=~z, type="scatter3d", mode="lines+text",
                               text=c("", rownames(S)[j]), textposition="top center",
                               name=rownames(S)[j], hoverinfo="name", inherit=FALSE, showlegend=FALSE)
      }
    }
    return(plotly::layout(p, scene=list(xaxis=list(title=colnames(fit$canonical$scores)[dims[1]]),
                                             yaxis=list(title=colnames(fit$canonical$scores)[dims[2]]),
                                             zaxis=list(title=colnames(fit$canonical$scores)[dims[3]]),
                                             aspectmode="data"),
                           title="Interactive canonical discriminant scores"))
  }
  names(sc)[1:2] <- c("x","y")
  ce <- data.frame(group=rownames(fit$canonical$centroids), x=fit$canonical$centroids[,dims[1]],
                   y=fit$canonical$centroids[,dims[2]], row.names=NULL)
  p <- plotly::plot_ly(sc, x=~x, y=~y, type="scatter", mode="markers", color=~group, symbol=~group,
                       key=~id, source=source,
                       text=~paste0("Observation: ",id,"<br>Group: ",group), hoverinfo="text")
  if (confidence != "none") {
    ## seed and R are forwarded so the bootstrap-radius circles are
    ## reproducible. Without them, the same call twice drew different
    ## circles, because cda_stability() took the caller's random stream.
    cc <- cda_confidence_circles(fit,dims=dims,level=confidence_level,method=confidence,
                                 sample_size=sample_size,R=R,seed=seed)
    cg <- cda_confidence_groups(fit,circles=cc)
    for (lv in unique(cc$path$group)) {
      z <- cc$path[cc$path$group==lv,,drop=FALSE]
      p <- plotly::add_trace(p, data=z, x=~x, y=~y, type="scatter", mode="lines",
                             name=paste0(lv," circle"), hoverinfo="name", inherit=FALSE)
    }
    ce <- merge(ce,cg$membership[,c("group","overlap_letters")],by="group",all.x=TRUE,sort=FALSE)
    ce$label <- if (show_groups) paste0(ce$group," [",ce$overlap_letters,"]") else ce$group
  } else ce$label <- ce$group
  p <- plotly::add_trace(p,data=ce,x=~x,y=~y,type="scatter",mode="markers+text",text=~label,
                         textposition="top center",name="Centroids",hoverinfo="text",inherit=FALSE)
  plotly::layout(p, xaxis=list(title=colnames(fit$canonical$scores)[dims[1]],scaleanchor="y"),
                 yaxis=list(title=colnames(fit$canonical$scores)[dims[2]]),
                 title="Interactive canonical discriminant scores")
}

.cda_ellipsoid_wireframe <- function(center, covariance, level=0.68, n_lat=7L, n_lon=12L) {
  center <- as.numeric(center); covariance <- as.matrix(covariance)
  ee <- eigen((covariance + t(covariance))/2, symmetric=TRUE)
  vals <- pmax(ee$values, 0)
  A <- ee$vectors %*% diag(sqrt(vals), 3, 3)
  radius <- sqrt(stats::qchisq(level, df=3))
  out <- list(); k <- 0L
  make_curve <- function(U) {
    Z <- sweep(radius * t(A %*% t(U)), 2, center, "+")
    data.frame(x=Z[,1], y=Z[,2], z=Z[,3])
  }
  # latitude rings
  phis <- seq(-pi/2 + pi/(n_lat+1), pi/2 - pi/(n_lat+1), length.out=n_lat)
  theta <- seq(0, 2*pi, length.out=73L)
  for (ph in phis) {
    U <- cbind(cos(ph)*cos(theta), cos(ph)*sin(theta), rep(sin(ph),length(theta)))
    k <- k+1L; out[[k]] <- rbind(make_curve(U), data.frame(x=NA,y=NA,z=NA))
  }
  # longitude rings
  ph <- seq(-pi/2, pi/2, length.out=49L)
  for (th in seq(0, 2*pi, length.out=n_lon+1L)[-1L]) {
    U <- cbind(cos(ph)*cos(th), cos(ph)*sin(th), sin(ph))
    k <- k+1L; out[[k]] <- rbind(make_curve(U), data.frame(x=NA,y=NA,z=NA))
  }
  do.call(rbind,out)
}
