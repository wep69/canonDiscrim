#' Confidence circles for treatment/group centroids in canonical space
#'
#' @description
#' Constructs classical chi-square confidence circles around group centroids in
#' canonical coordinates. For `d` retained canonical dimensions with pooled
#' within-group covariance standardized to identity, the conditional radius for
#' group `i` is `sqrt(qchisq(level, d) / n_i)`. For a two-dimensional plot this
#' yields the familiar chi-square confidence circle.
#'
#' The classical circle conditions on the estimated canonical axes and therefore
#' does not include uncertainty in those axes. `method="bootstrap-radius"` uses
#' aligned bootstrap centroid replicates from `cda_stability()` and defines a
#' circular radius from the empirical quantile of Euclidean centroid displacement.
#'
#' @param fit A `cda_fit` object.
#' @param dims Canonical dimensions used to define the circle; usually `c(1,2)`.
#' @param level Confidence level.
#' @param method `"chi-square"` or `"bootstrap-radius"`.
#' @param sample_size `"frequency"`, `"rows"`, or `"kish"`.
#' @param stability Optional precomputed `cda_stability` object.
#' @param R Number of bootstrap replicates if needed.
#' @param seed Optional bootstrap seed.
#' @param npoints Number of points used to draw each circle.
#' @return A `cda_confidence_circles` object containing centers, radii, and path data.
#' @references Krzanowski WJ (1989). On confidence regions in canonical variate
#' analysis. Biometrika 76(1):107-116. doi:10.1093/biomet/76.1.107.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#'
#' # Case cda_confidence_circles-01: Conditional chi-square circles
#' cda_confidence_circles(f,level=.95)$centers
#'
#' # Case cda_confidence_circles-02: Compressed frequencies interpreted as independent replicates
#' w <- cda(y=iris[,1:4],group=iris$Species,frequency=rep(2,nrow(iris)))
#' cda_confidence_circles(w,sample_size="frequency")$centers
#'
#' # Case cda_confidence_circles-03: Descriptive bootstrap-radius circles; tiny R for demonstration
#' cda_confidence_circles(f,method="bootstrap-radius",R=30,seed=12)$centers
cda_confidence_circles <- function(fit, dims = c(1, 2), level = 0.95,
                                   method = c("chi-square", "bootstrap-radius"),
                                   sample_size = c("frequency", "rows", "kish"),
                                   stability = NULL, R = 999, seed = NULL,
                                   npoints = 181) {
  stopifnot(inherits(fit, "cda_fit")); method <- match.arg(method); sample_size <- match.arg(sample_size)
  dims <- as.integer(dims)
  if (length(dims) != 2L || any(dims < 1L) || any(dims > ncol(fit$canonical$centroids))) {
    stop("Confidence circles require exactly two available canonical dimensions.", call. = FALSE)
  }
  if (!identical(fit$data_info$geometry_type, "canonical") && method == "chi-square") {
    stop("Chi-square confidence circles require the within-standardized canonical geometry; use bootstrap-radius for resistant or sparse alternative spaces.", call. = FALSE)
  }
  C <- fit$canonical$centroids[, dims, drop = FALSE]
  lev <- rownames(C)
  rows_n <- as.numeric(table(fit$group)[lev]); names(rows_n) <- lev
  wr <- fit$data_info$weights
  freq_n <- if (isTRUE(wr$has_frequency)) {
    tapply(wr$frequency, fit$group, sum)[lev]
  } else rows_n
  kish_n <- vapply(lev, function(z) {
    idx <- fit$group == z
    f <- wr$frequency[idx]
    w <- fit$case_weights[idx] / sum(fit$case_weights[idx])
    1 / sum(w[f > 0]^2 / f[f > 0])
  }, numeric(1))
  ni <- switch(sample_size, rows = rows_n, frequency = as.numeric(freq_n), kish = kish_n)
  names(ni) <- lev
  if (method == "bootstrap-radius") .require_unweighted(fit, "Bootstrap confidence regions")
  if (method == "chi-square") {
    rad <- sqrt(stats::qchisq(level, df = 2) / ni)
    note <- "Classical conditional chi-square circle in two within-standardized canonical dimensions; canonical-axis estimation uncertainty is not included."
    if (!identical(fit$data_info$method_used, "classical"))
      note <- paste(note, "The displayed coordinates use regularized covariance geometry, so the circle should be interpreted as a descriptive conditional approximation.")
    if (isTRUE(fit$data_info$weights$has_analytic_weights))
      note <- paste(note, "Analytic weighting: all displayed radii are descriptive sensitivity approximations, not calibrated confidence regions.")
    if (isTRUE(fit$data_info$weights$has_analytic_weights) && sample_size != "kish")
      note <- paste(note, "Analytic weights are present; Kish effective sample size is recommended as a sensitivity analysis.")
  } else {
    if (is.null(stability)) stability <- cda_stability(fit, R = R, level = level, seed = seed)
    if (!inherits(stability, "cda_stability")) stop("'stability' must be a cda_stability object.", call. = FALSE)
    if (!identical(fit,stability$reference)) stop("Stability must use the same reference fit.",call.=FALSE)
    arr <- stability$replicates$centroids[, lev, dims, drop = FALSE]
    rad <- vapply(seq_along(lev), function(i) {
      Z <- matrix(arr[, i, , drop = FALSE], ncol = length(dims))
      d <- sqrt(rowSums((Z - matrix(C[i, ], nrow(Z), ncol(Z), byrow = TRUE))^2))
      if(sum(is.finite(d))<2L) stop("Too few jointly identified centroid replicates; inspect alignment.",call.=FALSE)
      as.numeric(stats::quantile(d, probs = level, na.rm = TRUE))
    }, numeric(1))
    names(rad) <- lev
    note <- "Exploratory bootstrap-radius circle conditional on jointly matched simple axes; coverage not certified; use cda_bootstrap_centroids() and cda_centroid_regions() for explicit validity gates."
  }
  theta <- seq(0, 2*pi, length.out = npoints)
  ## rad and ni are named vectors, and a named element silently supplies
  ## row names to data.frame(), which warns once per group on every call.
  ## unname() on the row-contributing columns removes the noise.
  path <- do.call(rbind, lapply(seq_along(lev), function(i) {
    data.frame(group = lev[i], x = unname(C[i,1] + rad[i] * cos(theta)),
               y = unname(C[i,2] + rad[i] * sin(theta)),
               radius = unname(rad[i]), n = unname(ni[i]),
               row.names = NULL, check.names = FALSE)
  }))
  centers <- data.frame(group = lev, C, radius = as.numeric(rad), n = as.numeric(ni),
                        row.names = NULL, check.names = FALSE)
  out <- list(centers = centers, path = path, dims = dims, level = level,
              method = method, sample_size = sample_size, note = note)
  class(out) <- "cda_confidence_circles"
  out
}

.maximal_cliques_overlap <- function(adj) {
  n <- nrow(adj)
  if (n > 24L) return(NULL)
  out <- list()
  bronk <- function(R, P, X) {
    if (!length(P) && !length(X)) { out[[length(out)+1L]] <<- R; return(invisible(NULL)) }
    for (v in P) {
      Nv <- which(adj[v, ] & seq_len(n) != v)
      bronk(c(R, v), intersect(P, Nv), intersect(X, Nv))
      P <- setdiff(P, v); X <- union(X, v)
    }
    invisible(NULL)
  }
  bronk(integer(), seq_len(n), integer())
  # Ensure isolated vertices are represented.
  used <- unique(unlist(out))
  for (v in setdiff(seq_len(n), used)) out[[length(out)+1L]] <- v
  out
}

.component_groups <- function(adj) {
  n <- nrow(adj); seen <- rep(FALSE, n); comp <- integer(n); k <- 0L
  for (i in seq_len(n)) if (!seen[i]) {
    k <- k + 1L; q <- i; seen[i] <- TRUE; comp[i] <- k
    while (length(q)) {
      v <- q[1]; q <- q[-1]
      nb <- which(adj[v, ] & !seen)
      if (length(nb)) { seen[nb] <- TRUE; comp[nb] <- k; q <- c(q, nb) }
    }
  }
  comp
}

#' Group treatments by overlap of canonical confidence circles
#'
#' @description
#' Builds an overlap graph in which two treatments/groups are adjacent when the
#' Euclidean distance between their canonical centroids is no greater than the
#' sum of their confidence-circle radii. The function reports both connected
#' components and overlap letters derived from maximal cliques. Treatments that
#' share an overlap letter have directly overlapping circles.
#'
#' This is a **visual/descriptive grouping rule**, not a multiple-comparison test.
#' Use `cda_pairwise_centroid_tests()` when formal pairwise inference is required.
#'
#' @param fit A `cda_fit` object.
#' @param circles Optional result from `cda_confidence_circles()`.
#' @param dims,level,method,sample_size Passed to `cda_confidence_circles()`.
#' @return An object of class `cda_confidence_groups`.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#'
#' # Case cda_confidence_groups-01: Default overlap graph; not significance groups
#' cda_confidence_groups(f)$membership
#'
#' # Case cda_confidence_groups-02: Narrower conditional circles
#' cda_confidence_groups(f,level=.80)$overlap
#'
#' # Case cda_confidence_groups-03: Precomputed descriptive bootstrap-radius circles
#' cc <- cda_confidence_circles(f,method="bootstrap-radius",R=30,seed=12)
#' cda_confidence_groups(f,circles=cc)$membership
cda_confidence_groups <- function(fit, circles = NULL, dims = c(1,2), level = 0.95,
                                  method = c("chi-square", "bootstrap-radius"),
                                  sample_size = c("frequency", "rows", "kish")) {
  method <- match.arg(method); sample_size <- match.arg(sample_size)
  if (is.null(circles)) circles <- cda_confidence_circles(fit, dims, level, method, sample_size)
  C <- as.matrix(circles$centers[, 1 + seq_along(circles$dims), drop = FALSE])
  rad <- circles$centers$radius; lev <- circles$centers$group; n <- length(lev)
  D <- as.matrix(stats::dist(C)); adj <- matrix(FALSE, n, n, dimnames = list(lev, lev))
  for (i in seq_len(n)) for (j in seq_len(n)) if (i != j) adj[i,j] <- D[i,j] <= rad[i] + rad[j]
  diag(adj) <- TRUE
  comps <- .component_groups(adj)
  cliques <- .maximal_cliques_overlap(adj)
  letters <- rep("", n)
  if (is.null(cliques)) {
    labs <- paste0("C", comps)
    letters <- labs
    clique_note <- "More than 24 groups: overlap letters fall back to connected-component labels."
  } else {
    labs <- if (length(cliques) <= length(LETTERS)) LETTERS[seq_along(cliques)] else paste0("G", seq_along(cliques))
    for (j in seq_along(cliques)) for (v in cliques[[j]]) letters[v] <- paste0(letters[v], labs[j])
    clique_note <- "Overlap letters represent maximal cliques: every pair sharing a letter has directly overlapping circles."
  }
  membership <- data.frame(group = lev, radius = rad, overlap_component = comps,
                           overlap_letters = letters, stringsAsFactors = FALSE)
  out <- list(membership = membership, overlap = adj, distance = D,
              circles = circles, note = paste(circles$note, clique_note,
                "Circle overlap is descriptive and must not be interpreted as a calibrated pairwise significance test."))
  class(out) <- "cda_confidence_groups"
  out
}

#' @export
print.cda_confidence_groups <- function(x, ...) {
  cat("Treatment/group overlap based on canonical confidence circles\n")
  print(x$membership, row.names = FALSE)
  cat("\n", x$note, "\n", sep = "")
  invisible(x)
}
