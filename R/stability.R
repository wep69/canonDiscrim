#' Bootstrap stability of canonical geometry
#'
#' @description
#' Resamples observations within groups, refits the selected canonical method,
#' aligns bootstrap directions to the reference solution by orthogonal Procrustes,
#' and summarizes variability in coefficients, centroids, roots, and subspaces.
#' This is particularly important because signs of eigenvectors are arbitrary and
#' nearly tied roots can rotate within an essentially equivalent subspace.
#'
#' @param fit A `cda_fit` object.
#' @param R Number of bootstrap replicates.
#' @param level Confidence level for percentile summaries.
#' @param seed Optional seed.
#' @param method Refit method; by default the method used in `fit`.
#' @param parallel Use `future.apply` when available.
#' @return An object of class `cda_stability`.
#' @export
#' @examples
#'#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'#'            data = iris)
#'#' set.seed(42)
#'#' stab <- cda_stability(fit, R = 200)
#'#' print(stab)
#'#'
#'#' # Valid replicates
#'#' stab$n_valid
#'#'
#'#' # Median principal angles
#'#' stab$median
cda_stability <- function(fit, R = 999, level = 0.95, seed = NULL,
                          method = NULL, parallel = FALSE) {
  stopifnot(inherits(fit, "cda_fit"))
  if (identical(fit$data_info$geometry_type, "sparse_discriminant")) {
    stop("Use method-specific resampling for sparseLDA geometry; classical Procrustes stability is not currently defined for this adapter.", call. = FALSE)
  }
  X <- fit$X; g <- fit$group; lev <- levels(g)
  Aref <- fit$canonical$coefficients
  k <- ncol(Aref); p <- nrow(Aref)
  method <- method %||% fit$data_info$method_used
  if (identical(method, "auto")) method <- "classical"
  one <- function(b) {
    idx <- unlist(lapply(lev, function(z) {
      iz <- which(g == z); sample(iz, length(iz), replace = TRUE)
    }), use.names = FALSE)
    fb <- try(cda(y = X[idx, , drop = FALSE], group = g[idx], method = method,
                  n_dims = k, prior = fit$prior), silent = TRUE)
    if (inherits(fb, "try-error") || ncol(fb$canonical$coefficients) < k) return(NULL)
    B <- fb$canonical$coefficients[, seq_len(k), drop = FALSE]
    s <- svd(crossprod(B, Aref))
    Rot <- s$u %*% t(s$v)
    Bal <- B %*% Rot
    Cal <- fb$canonical$centroids[, seq_len(k), drop = FALSE] %*% Rot
    Sal <- fb$canonical$structures$total[, seq_len(k), drop = FALSE] %*% Rot
    ang <- .principal_angles(Aref, Bal)
    list(coef = Bal, centroid = Cal, structure = Sal,
         eigen = fb$canonical$dimensions$eigenvalue[seq_len(k)], angles = ang)
  }
  ## The resampling is the only random part, and it is wrapped so that the
  ## caller's random stream is left exactly as it was found. A bare
  ## set.seed() here would make a fixed `seed` return identical replicates
  ## and make the caller's own set.seed() irrelevant.
  reps <- .com_semente({
    if (parallel && requireNamespace("future.apply", quietly = TRUE)) {
      future.apply::future_lapply(seq_len(R), one, future.seed = TRUE)
    } else lapply(seq_len(R), one)
  }, seed = seed)
  reps <- Filter(Negate(is.null), reps)
  if (!length(reps)) stop("All bootstrap refits failed.", call. = FALSE)
  nr <- length(reps)
  coef_arr <- array(NA_real_, c(nr, p, k), dimnames = list(NULL, rownames(Aref), colnames(Aref)))
  cent_arr <- array(NA_real_, c(nr, nrow(fit$canonical$centroids), k),
                    dimnames = list(NULL, rownames(fit$canonical$centroids), colnames(Aref)))
  str_arr <- array(NA_real_, c(nr, p, k), dimnames = list(NULL, rownames(Aref), colnames(Aref)))
  eig <- matrix(NA_real_, nr, k); ang <- matrix(NA_real_, nr, k)
  for (i in seq_len(nr)) {
    coef_arr[i,,] <- reps[[i]]$coef
    cent_arr[i,,] <- reps[[i]]$centroid[rownames(fit$canonical$centroids), , drop = FALSE]
    str_arr[i,,] <- reps[[i]]$structure
    eig[i,] <- reps[[i]]$eigen
    a <- reps[[i]]$angles
    ang[i, seq_len(min(k, length(a)))] <- a[seq_len(min(k, length(a)))]
  }
  alpha <- (1 - level) / 2
  summarize_array <- function(arr, ref, item_names, dim_names) {
    out <- list(); q <- 1L
    for (j in seq_along(item_names)) for (d in seq_along(dim_names)) {
      z <- arr[,j,d]
      qq <- stats::quantile(z, probs = c(alpha, 0.5, 1-alpha), na.rm = TRUE, names = FALSE)
      out[[q]] <- data.frame(item = item_names[j], dimension = dim_names[d],
                             estimate = ref[j,d], lower = qq[1], median = qq[2], upper = qq[3],
                             sd = stats::sd(z, na.rm = TRUE)); q <- q + 1L
    }
    do.call(rbind, out)
  }
  out <- list(call = match.call(), level = level, requested_R = R, valid_R = nr,
              coefficients = summarize_array(coef_arr, Aref, rownames(Aref), colnames(Aref)),
              centroids = summarize_array(cent_arr, fit$canonical$centroids,
                                          rownames(fit$canonical$centroids), colnames(Aref)),
              structures = summarize_array(str_arr, fit$canonical$structures$total,
                                           rownames(Aref), colnames(Aref)),
              eigenvalues = eig, principal_angles = ang,
              replicates = list(coefficients = coef_arr, centroids = cent_arr,
                                structures = str_arr), reference = fit)
  class(out) <- "cda_stability"
  out
}

#' @export
print.cda_stability <- function(x, ...) {
  cat("Canonical-space bootstrap stability\n")
  cat("Valid replicates:", x$valid_R, "of", x$requested_R, "\n")
  med_ang <- apply(x$principal_angles, 2, stats::median, na.rm = TRUE)
  cat("Median principal angles (degrees):", paste(round(med_ang * 180/pi, 2), collapse = ", "), "\n")
  invisible(x)
}

#' Summarize subspace stability
#'
#' @param x A `cda_stability` object.
#' @param level Confidence level for angle summaries.
#' @return A data frame of principal-angle summaries in degrees.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' set.seed(42)
#' stab <- cda_stability(fit, R = 200)
#' ss <- cda_subspace_stability(stab)
#' print(ss)
#'
#' # Principal angles in degrees
#' ss$median
#'
#' # Smaller angles indicate more stable subspaces
cda_subspace_stability <- function(x, level = x$level %||% 0.95) {
  if (!inherits(x, "cda_stability")) stop("'x' must be a cda_stability object.", call. = FALSE)
  a <- x$principal_angles * 180 / pi
  alpha <- (1 - level)/2
  do.call(rbind, lapply(seq_len(ncol(a)), function(j) {
    q <- stats::quantile(a[,j], c(alpha, .5, 1-alpha), na.rm = TRUE)
    data.frame(angle = j, lower = q[1], median = q[2], upper = q[3],
               mean = mean(a[,j], na.rm = TRUE), sd = stats::sd(a[,j], na.rm = TRUE))
  }))
}
