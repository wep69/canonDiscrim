# Construct a reproducible resampling plan on the eligible analysis rows.
# Integer frequencies denote independent, identical observations, not clusters.
.bootstrap_counts <- function(frequency, strata, R, cluster = NULL) {
  n <- length(frequency)
  if (is.null(cluster)) {
    units <- split(seq_len(n), strata, drop = TRUE)
    if (any(vapply(units, function(i) sum(frequency[i]), numeric(1)) > .Machine$integer.max))
      stop("A stratum exceeds the multinomial integer size limit.", call. = FALSE)
    out <- matrix(0L, n, R)
    for (i in units) {
      out[i, ] <- stats::rmultinom(R, size = sum(frequency[i]), prob = frequency[i])
    }
  } else {
    # One cluster draw is shared by every row in the selected cluster.
    unit <- match(cluster, unique(cluster))
    first <- match(seq_len(max(unit)), unit)
    pools <- split(seq_along(first), strata[first], drop = TRUE)
    if (any(lengths(pools) < 2L)) stop("At least two clusters per resampling stratum are required.", call. = FALSE)
    counts <- matrix(0L, length(first), R)
    for (i in pools) counts[i, ] <- stats::rmultinom(R, length(i), rep(1, length(i)))
    out <- counts[unit, , drop = FALSE]
  }
  colnames(out) <- paste0("B", seq_len(R))
  out
}

.bootstrap_refit_spec <- function(fit, tuning, analytic_weights) {
  if (!inherits(fit, "cda_fit") || is.null(fit$canonical$spectrum))
    stop("Use a current one-way CDA fit; term/contrast resampling requires a separate design contract.", call. = FALSE)
  method <- fit$data_info$method_used
  if (!method %in% c("classical", "ridge", "shrinkage") || !identical(fit$data_info$geometry_type, "canonical"))
    stop("Only native classical, ridge and shrinkage geometry is supported by this engine.", call. = FALSE)
  wr <- fit$data_info$weights
  n <- nrow(fit$X)
  if (length(wr$analytic) != n || length(wr$frequency) != n || any(!is.finite(wr$analytic)) ||
      any(wr$analytic <= 0) || any(!is.finite(wr$frequency)) || any(wr$frequency < 1 | wr$frequency != floor(wr$frequency)))
    stop("Missing or invalid eligible-row weight metadata; refit with current cda().", call. = FALSE)
  if (isTRUE(wr$has_analytic_weights) && analytic_weights != "fixed_case")
    stop("Analytic weights require explicit analytic_weights='fixed_case'; survey/IPW/reestimated weights are not supported.", call. = FALSE)
  reg <- fit$regularization
  if (method != "classical" && (is.null(reg$policy) || is.null(reg$condition_max)))
    stop("Regularization recipe unavailable; refit with current cda().", call. = FALSE)
  lambda <- if (method == "classical" || (tuning == "original_policy" && reg$policy == "conditioning_with_heuristic_floor")) NULL else reg$lambda
  list(method_requested = fit$data_info$method_requested, method = method,
       engine = "native", original_engine = fit$data_info$engine,
       n_dims = ncol(fit$canonical$coefficients), tol = fit$canonical$spectrum$tolerance,
       lambda = lambda, lambda_reference = reg$lambda,
       condition_max = if (method == "classical") 1e6 else reg$condition_max,
       tuning = tuning, prior = fit$prior, prior_policy = "fixed_reference",
       analytic_weights = analytic_weights, weight_semantics = wr$semantics,
       input_policy = "fixed eligible model-matrix rows; no preprocessing refit")
}

#' Reusable bootstrap plan and unaligned canonical refits
#' @export
#' @examples
#' # Stratified independent rows
#' f <- cda(y = iris[, 1:4], group = iris$Species, method = "classical")
#' # Case cda_bootstrap-01: Independent stratified rows
#' b <- cda_bootstrap(f, R = 10, seed = 42)
#' print(b)
#' # Compressed frequencies, fixed regularization
#' r <- cda(y = iris[, 1:4], group = iris$Species, method = "ridge",
#'          lambda = .2, frequency = rep(2, nrow(iris)))
#' # Case cda_bootstrap-02: Compressed frequency with fixed tuning
#' br <- cda_bootstrap(r, R = 10, seed = 42, tuning = "fixed")
#' head(br$replicate_log)
#' # Illustrative paired clusters across treatment groups
#' # Each cluster ID spans one observation from each species.
#' # Case cda_bootstrap-03: Cluster resampling of illustrative paired units
#' bc <- cda_bootstrap(f, R = 10, scheme = "cluster",
#'                     cluster = rep(seq_len(50), 3), seed = 42)
#' head(bc$replicate_log)
cda_bootstrap <- function(fit, R = 999L,
                          scheme = c("stratified", "ordinary", "cluster", "stratified_cluster"),
                          cluster = NULL, seed = NULL,
                          tuning = c("original_policy", "fixed"),
                          analytic_weights = c("reject", "fixed_case"),
                          keep_fits = TRUE, parallel = FALSE) {
  scheme <- match.arg(scheme); tuning <- match.arg(tuning)
  analytic_weights <- match.arg(analytic_weights)
  if (!is.numeric(R) || length(R) != 1L || !is.finite(R) || R < 1 || R > .Machine$integer.max || R != floor(R))
    stop("'R' must be a positive integer.", call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed) || seed != floor(seed) || abs(seed) > .Machine$integer.max))
    stop("'seed' must be NULL or a representable integer.", call. = FALSE)
  for (flag in list(keep_fits, parallel)) if (!is.logical(flag) || length(flag) != 1L || is.na(flag))
    stop("'keep_fits' and 'parallel' must be TRUE or FALSE.", call. = FALSE)
  spec <- .bootstrap_refit_spec(fit, tuning, analytic_weights)
  X <- fit$X; g <- fit$group; wr <- fit$data_info$weights; n <- nrow(X)
  R <- as.integer(R)
  if (as.double(n) * R > 2e7) stop("Resampling plan exceeds 20 million cells; reduce R or use batches.", call. = FALSE)
  if (scheme %in% c("cluster", "stratified_cluster")) {
    if (is.null(cluster) || length(cluster) != n || anyNA(cluster) || any(!nzchar(as.character(cluster))))
      stop("Provide one nonmissing cluster ID per eligible fit row, in fit$X order.", call. = FALSE)
    if (any(wr$frequency != 1)) stop("Cluster sampling with non-unit frequencies is not defined by this API.", call. = FALSE)
    cluster <- as.character(cluster)
    if (scheme == "stratified_cluster" && any(vapply(split(as.character(g), cluster), function(z) length(unique(z)) != 1L, logical(1))))
      stop("For stratified_cluster each cluster must belong to exactly one group; use cluster for blocks crossing groups.", call. = FALSE)
  } else if (!is.null(cluster)) stop("'cluster' is only accepted for cluster schemes.", call. = FALSE)
  strata <- if (scheme %in% c("stratified", "stratified_cluster")) g else rep("all", n)
  if (parallel && !requireNamespace("future.apply", quietly = TRUE))
    stop("Install future.apply or use parallel=FALSE.", call. = FALSE)
  # Draw the entire plan before dispatching deterministic refits; identical plan
  # and ordering for serial/future execution. Explicit seeds preserve caller RNG.
  draw <- function() .bootstrap_counts(wr$frequency, strata, R, cluster)
  rng_kind <- RNGkind()
  counts <- if (is.null(seed)) draw() else .com_semente(draw(), seed = seed)
  rownames(counts) <- as.character(fit$data_info$rows_used)
  one <- function(b) {
    f <- counts[, b]; msgs <- character()
    total <- sum(f)
    group_n <- vapply(levels(g), function(z) sum(f[g == z]), numeric(1))
    result <- if (any(group_n < 2L)) {
      list(fit = NULL, code = "insufficient_group_frequency", reason = "At least one reference group has fewer than two sampled observations.")
    } else tryCatch({
      fb <- withCallingHandlers(cda(y = X, group = g, method = spec$method,
          engine = spec$engine, prior = spec$prior,
          weights = if (isTRUE(wr$has_analytic_weights)) wr$analytic else NULL,
          frequency = f, n_dims = spec$n_dims, lambda = spec$lambda,
          condition_max = spec$condition_max, tol = spec$tol, na_action = "fail"),
        warning = function(w) { msgs <<- c(msgs, conditionMessage(w)); invokeRestart("muffleWarning") })
      list(fit = fb, code = "ok", reason = "")
    }, error = function(e) list(fit = NULL, code = "fit_error", reason = conditionMessage(e)))
    fb <- result$fit; ok <- !is.null(fb)
    k <- if (ok) ncol(fb$canonical$coefficients) else NA_integer_
    rank <- if (ok) fb$canonical$spectrum$rank else NA_integer_
    if (ok && k < spec$n_dims) { result$code <- "reduced_rank"; result$reason <- "Fewer retained axes than reference; not eligible for full-axis inference." }
    rec <- data.frame(replicate_id = colnames(counts)[b], success = ok,
      full_axes = ok && k == spec$n_dims, status = result$code, reason = result$reason,
      method = if (ok) fb$data_info$method_used else NA_character_,
      n_frequency = total, unique_rows = sum(f > 0), rank = rank, retained = k,
      lambda = if (ok && !is.null(fb$regularization$lambda)) fb$regularization$lambda else NA_real_,
      warnings = paste(unique(msgs), collapse = " | "), stringsAsFactors = FALSE)
    # Attach the reference-row mapping without changing fit-local row positions.
    if (ok) fb$bootstrap_source_rows <- fit$data_info$rows_used[fb$data_info$rows_used]
    list(record = rec, fit = if (keep_fits) fb else NULL,
         spectrum = if (ok) fb$canonical$spectrum else NULL)
  }
  dispatch <- function() if (parallel) future.apply::future_lapply(seq_len(R), one, future.seed = FALSE) else lapply(seq_len(R), one)
  reps <- if (is.null(seed)) dispatch() else .com_semente(dispatch())
  log <- do.call(rbind, lapply(reps, `[[`, "record"))
  fits <- if (keep_fits) stats::setNames(lapply(reps, `[[`, "fit"), log$replicate_id) else NULL
  spectra <- stats::setNames(lapply(reps, `[[`, "spectrum"), log$replicate_id)
  out <- structure(list(schema_version = "05A.1", call = match.call(), reference = fit,
    fit_spec = spec, scheme = scheme, seed = seed, rng_kind = rng_kind,
    plan = list(counts = counts, original_rows = fit$data_info$rows_used,
                original_frequency = wr$frequency, cluster = cluster, strata = strata,
                sampling_unit = if (is.null(cluster)) "independent_frequency_unit" else "cluster"),
    requested_R = R, successful_R = sum(log$success), full_axes_R = sum(log$full_axes),
    failures_R = sum(!log$success), replicate_log = log, fits = fits, spectra = spectra,
    aligned = FALSE, keep_fits = keep_fits, parallel = parallel,
    provenance = list(R_version = R.version.string, package_version = tryCatch(as.character(utils::packageVersion("canonDiscrim")), error = function(e) NA_character_))),
    class = "cda_bootstrap")
  if (out$full_axes_R < R) warning(sprintf("%d/%d refits retained all reference axes; inspect replicate_log before inference.", out$full_axes_R, R), call. = FALSE)
  out
}

print.cda_bootstrap <- function(x, ...) {
  cat("Canonical bootstrap: ", x$scheme, if(isTRUE(x$aligned)) " (alignment diagnostics available)\n" else " (unaligned)\n", sep = "")
  cat("Successful:", x$successful_R, "of", x$requested_R, "| full axes:", x$full_axes_R, "\n")
  print(table(x$replicate_log$status))
  invisible(x)
}
