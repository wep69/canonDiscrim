#' Bootstrap stability of canonical geometry
#'
#' @description
#' Resamples observations within groups, refits the selected canonical method,
#' matches isolated bootstrap directions in a fixed reference metric,
#' and summarizes variability in coefficients, centroids, roots, and subspaces.
#' This is particularly important because signs of eigenvectors are arbitrary and
#' nearly tied roots are not individually identifiable. Legacy quantiles are descriptive; use the unified bootstrap for attribution intervals.
#'
#' @param fit A `cda_fit` object.
#' @param R Number of bootstrap replicates.
#' @param level Confidence level for percentile summaries.
#' @param seed Optional seed.
#' @param method NULL or classical. Alternative refit contracts are deferred.
#' @param parallel Use `future.apply` when available.
#' @return An object of class `cda_stability`.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_stability-01: Descriptive aligned coefficient quantiles
#' cda_stability(f,R=12,seed=42)$coefficients
#'
#' # Case cda_stability-02: Retain only one direction
#' cda_stability(t,R=12,seed=42)$principal_angles
#'
#' # Case cda_stability-03: Simulated agricultural data; alternative level
#' cda_stability(a,R=12,level=.8,seed=43)$centroids
cda_stability <- function(fit, R = 999, level = 0.95, seed = NULL,
                          method = NULL, parallel = FALSE) {
  stopifnot(inherits(fit, "cda_fit"))
  .require_unweighted(fit, "cda_stability")
  if (!identical(fit$data_info$method_used,"classical") || (!is.null(method) && !identical(method,"classical")))
    stop("Bootstrap refits currently require classical CDA; alternative refit contracts are planned for phase 05.",call.=FALSE)
  if (identical(fit$data_info$geometry_type, "sparse_discriminant")) {
    stop("Use method-specific resampling for sparseLDA geometry; classical Procrustes stability is not currently defined for this adapter.", call. = FALSE)
  }
  if(!is.numeric(level)||length(level)!=1L||!is.finite(level)||level<=0||level>=1)
    stop("Invalid level.",call.=FALSE)
  b <- cda_bootstrap_align(cda_bootstrap(fit,R=R,seed=seed,parallel=parallel))
  Aref <- fit$canonical$coefficients; k <- ncol(Aref); p <- nrow(Aref)
  valid <- which(!vapply(b$alignment$subspace_diagnostics,is.null,logical(1)))
  nr <- length(valid)
  if(!nr) stop("All full-dimensional bootstrap refits failed.",call.=FALSE)
  coef_arr <- array(NA_real_,c(nr,p,k),dimnames=list(NULL,rownames(Aref),colnames(Aref)))
  cent_arr <- array(NA_real_,c(nr,nrow(fit$canonical$centroids),k),dimnames=list(NULL,rownames(fit$canonical$centroids),colnames(Aref)))
  str_arr <- coef_arr
  eig <- ang <- matrix(NA_real_,nr,k)
  for(i in seq_along(valid)) {
    j <- valid[i]; fb <- b$fits[[j]]
    al <- b$alignment$axes[b$alignment$axes$replicate_id==b$replicate_log$replicate_id[j],,drop=FALSE]
    ang[i,] <- b$alignment$subspace_diagnostics[[j]]$angles_deg*pi/180
    eig[i,] <- fb$canonical$dimensions$eigenvalue[seq_len(k)] # ordered spectrum, not matched roots
    for(d in which(al$identifiable)) {
      q <- al$matched_dimension[d]; sign <- al$sign[d]
      coef_arr[i,,d] <- fb$canonical$coefficients[,q]*sign
      cent_arr[i,,d] <- fb$canonical$centroids[rownames(fit$canonical$centroids),q]*sign
      str_arr[i,,d] <- fb$canonical$structures$total[,q]*sign
    }
  }
  alpha <- (1-level)/2
  summarize_array <- function(arr,ref,item_names,dim_names) {
    do.call(rbind,lapply(seq_along(item_names),function(j) do.call(rbind,lapply(seq_along(dim_names),function(d) {
      z <- arr[,j,d]; z <- z[is.finite(z)]
      qq <- if(length(z)>=2L) stats::quantile(z,c(alpha,.5,1-alpha),names=FALSE) else rep(NA_real_,3)
      data.frame(item=item_names[j],dimension=dim_names[d],estimate=ref[j,d],
                 lower=qq[1],median=qq[2],upper=qq[3],sd=if(length(z)>=2L) stats::sd(z) else NA_real_,R_valid=length(z))
    }))))
  }
  out <- list(call=match.call(),level=level,requested_R=R,valid_R=nr,
    coefficients=summarize_array(coef_arr,Aref,rownames(Aref),colnames(Aref)),
    centroids=summarize_array(cent_arr,fit$canonical$centroids,rownames(fit$canonical$centroids),colnames(Aref)),
    structures=summarize_array(str_arr,fit$canonical$structures$total,rownames(Aref),colnames(Aref)),
    eigenvalues=eig,principal_angles=ang,replicates=list(coefficients=coef_arr,centroids=cent_arr,structures=str_arr),
    reference=fit,alignment=b$alignment,replicate_log=b$replicate_log,replicate_ids=b$replicate_log$replicate_id[valid],
    note="Legacy descriptive quantiles conditional on matched simple axes; use cda_bootstrap_intervals for explicit validity gates. Centroid region calibration is pending.")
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
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_subspace_stability-01: Two-dimensional subspace angle summaries
#' s <- cda_stability(f,R=12,seed=42)
#' cda_subspace_stability(s)
#'
#' # Case cda_subspace_stability-02: One-dimensional angle summary
#' s1 <- cda_stability(t,R=12,seed=42)
#' cda_subspace_stability(s1)
#'
#' # Case cda_subspace_stability-03: Agricultural subspace with descriptive 80 percent range
#' sa <- cda_stability(a,R=12,seed=43)
#' cda_subspace_stability(sa,level=.8)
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
