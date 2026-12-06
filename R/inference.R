#' Test retained canonical dimensions
#'
#' @description
#' Bartlett tests remaining canonical roots sequentially. Label permutation tests ordered roots against the global null, not sequential conditional nulls. `method="bartlett"` uses the common
#' Bartlett chi-square approximation to Wilks' Lambda for discriminant roots.
#' `method="permutation"` permutes group labels, optionally within strata, and
#' recomputes the ordered roots. Permutation is recommended when classical
#' distributional approximations are questionable and the exchangeability
#' scheme matches the design.
#'
#' @param fit A classical `cda_fit` object. Analytic weights are unsupported; permutation requires unweighted rows.
#' @param method `"bartlett"` or `"permutation"`.
#' @param B Number of permutations.
#' @param strata Optional vector defining exchangeability blocks.
#' @param seed Optional random seed.
#' @param parallel Use `future.apply` for permutation replicates when available.
#' @param tol Numerical tolerance.
#' @return A data frame with sequential tests.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#'
#' # Case cda_test_dimensions-01: Classical Bartlett approximation
#' cda_test_dimensions(f,"bartlett")
#'
#' # Case cda_test_dimensions-02: Global-null label permutation; not a conditional root test
#' cda_test_dimensions(f,"permutation",B=19,seed=42)
#'
#' # Case cda_test_dimensions-03: Truncated fit still uses full spectrum
#' cda_test_dimensions(t,"bartlett")
cda_test_dimensions <- function(fit, method = c("bartlett", "permutation"),
                                B = 999, strata = NULL, seed = NULL,
                                parallel = FALSE, tol = 1e-10) {
  stopifnot(inherits(fit, "cda_fit")); method <- match.arg(method)
  if (!identical(fit$data_info$method_used, "classical"))
    stop("Root tests currently require classical CDA; alternative geometries need separate calibration.", call. = FALSE)
  if (isTRUE(fit$data_info$weights$has_analytic_weights))
    stop("Root tests do not yet support analytic weights.", call. = FALSE)
  if (method == "permutation") .require_unweighted(fit, "Label permutation")
  vals <- fit$canonical$dimensions$eigenvalue
  if (anyNA(vals)) stop("Canonical eigenvalues are unavailable for this geometry.", call. = FALSE)
  r <- length(vals); p <- fit$data_info$p; G <- fit$data_info$groups; n <- if (method == "bartlett") fit$data_info$weights$n_for_df else fit$data_info$n
  if (method == "bartlett" && is.null(fit$canonical$spectrum))
    stop("Full spectrum unavailable for this legacy object; refit before Bartlett inference.", call. = FALSE)
  full <- fit$canonical$spectrum$table$eigenvalue %||% vals
  log_wilks <- vapply(seq_len(r), function(k) -sum(log1p(full[k:length(full)])), numeric(1))
  wilks <- exp(log_wilks)
  if (method == "bartlett") {
    # Widely used large-sample approximation for the remaining discriminant roots.
    cfac <- n - 1 - (p + G) / 2
    if (cfac <= 0) stop("Non-positive Bartlett approximation factor.", call. = FALSE)
    chi <- -cfac * log_wilks
    df <- vapply(seq_len(r), function(k) {
      s <- k - 1L
      max(1, (p - s) * (G - 1L - s))
    }, numeric(1))
    pv <- stats::pchisq(chi, df = df, lower.tail = FALSE)
    return(.harmonizar_testes_dimensao(
      dimension = seq_len(r), root = colnames(fit$canonical$coefficients),
      wilks_lambda = wilks, statistic = chi, df = df,
      eigenvalue = NA_real_, valid_permutations = NA_integer_,
      p_value = pv, method = "Bartlett chi-square approximation"))
  }
  if (!is.null(strata) && length(strata) != n) stop("'strata' must have length n.", call. = FALSE)
  obs <- vals
  null <- matrix(NA_real_, B, r)
  X <- fit$X; g <- fit$group
  perm_one <- function(g, strata) {
    if (is.null(strata)) return(sample(g))
    out <- g
    for (s in unique(strata)) {
      idx <- which(strata == s)
      out[idx] <- sample(g[idx])
    }
    factor(out, levels = levels(g))
  }
  one_permutation <- function(b) {
    gp <- perm_one(g, strata)
    if (any(table(gp) < 2L)) return(rep(NA_real_, r))
    mm <- try(.group_moments(X, gp, rep(1, n), n), silent = TRUE)
    if (inherits(mm, "try-error") || .matrix_rank(mm$E, tol) < p) return(rep(NA_real_, r))
    ge <- try(.generalized_cda(mm$E, mm$H, mm$df_within, n_dims = r, tol = tol), silent = TRUE)
    if (inherits(ge, "try-error")) return(rep(NA_real_, r))
    out <- rep(NA_real_, r)
    vv <- ge$values
    out[seq_len(min(r, length(vv)))] <- vv[seq_len(min(r, length(vv)))]
    out
  }
  ## The permutation loop is the only random part; wrapping it keeps the
  ## caller's random stream intact.
  reps <- .com_semente({
    if (isTRUE(parallel) && requireNamespace("future.apply", quietly = TRUE)) {
      future.apply::future_lapply(seq_len(B), one_permutation, future.seed = TRUE)
    } else {
      lapply(seq_len(B), one_permutation)
    }
  }, seed = seed)
  null <- do.call(rbind, reps)
  good <- rowSums(is.finite(null)) > 0
  if (!any(good)) stop("No valid permutation replicate was obtained.", call. = FALSE)
  pv <- vapply(seq_len(r), function(k) {
    z <- null[, k]; z <- z[is.finite(z)]
    if (!length(z)) return(NA_real_)
    (1 + sum(z >= obs[k])) / (1 + length(z))
  }, numeric(1))
  .harmonizar_testes_dimensao(
    dimension = seq_len(r), root = colnames(fit$canonical$coefficients),
    wilks_lambda = NA_real_, statistic = NA_real_, df = NA_real_,
    eigenvalue = obs, p_value = pv,
    valid_permutations = vapply(seq_len(r), function(k) sum(is.finite(null[, k])), integer(1)),
    method = if (is.null(strata)) "unrestricted permutation (global null)" else "stratified permutation (global null)")
}

# Both routes of cda_test_dimensions() return the SAME set of columns, with
# NA where a quantity does not apply to the route. A route-dependent column set
# is a silent trap: code that reads the statistic or the degrees of freedom
# from the Bartlett path gets NULL from the permutation path, with no error,
# and a table that quietly loses its contents.
.harmonizar_testes_dimensao <- function(dimension, root, wilks_lambda,
                                         statistic, df, eigenvalue,
                                         valid_permutations, p_value, method) {
  data.frame(dimension = dimension, root = root,
             wilks_lambda = wilks_lambda, statistic = statistic, df = df,
             eigenvalue = eigenvalue,
             valid_permutations = valid_permutations,
             p_value = p_value, method = method,
             stringsAsFactors = FALSE)
}

#' Pairwise centroid separation tests
#'
#' @description
#' Provides a complementary pairwise test based on each pair's pooled-covariance
#' Mahalanobis separation and the classical two-sample Hotelling T-squared F
#' transformation when it is estimable. The function is intentionally separate from confidence-
#' circle overlap grouping, because overlap of confidence regions is not itself a
#' calibrated multiple-comparison procedure.
#'
#' @param fit A `cda_fit` object.
#' @param p_adjust Multiplicity correction.
#' @return A data frame of pairwise Mahalanobis distances, Hotelling T-squared statistics, and classical p-values when estimable.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_pairwise_centroid_tests-01: Holm correction
#' cda_pairwise_centroid_tests(f,p_adjust="holm")
#'
#' # Case cda_pairwise_centroid_tests-02: Unadjusted pairwise tests
#' cda_pairwise_centroid_tests(f,p_adjust="none")
#'
#' # Case cda_pairwise_centroid_tests-03: Bonferroni for simulated treatment means
#' cda_pairwise_centroid_tests(a,p_adjust="bonferroni")
cda_pairwise_centroid_tests <- function(fit, p_adjust = "holm") {
  stopifnot(inherits(fit, "cda_fit"))
  .require_unweighted(fit, "cda_pairwise_centroid_tests")
  lev <- levels(fit$group); p <- ncol(fit$X)
  if (any(abs(fit$case_weights - 1) > sqrt(.Machine$double.eps))) {
    warning("Pairwise Hotelling tests use the observed rows without analytic/frequency weighting; interpret separately from the weighted CDA fit.", call. = FALSE)
  }
  pairs <- utils::combn(lev, 2, simplify = FALSE)
  ans <- lapply(pairs, function(pr) {
    X1 <- fit$X[fit$group == pr[1], , drop = FALSE]
    X2 <- fit$X[fit$group == pr[2], , drop = FALSE]
    n1 <- nrow(X1); n2 <- nrow(X2)
    d <- colMeans(X1) - colMeans(X2)
    df2 <- n1 + n2 - p - 1
    if (n1 <= 1L || n2 <= 1L || df2 <= 0L) {
      return(data.frame(group1 = pr[1], group2 = pr[2], mahalanobis2 = NA_real_,
                        T2 = NA_real_, F = NA_real_, df1 = p, df2 = df2, p_value = NA_real_))
    }
    S1 <- stats::cov(X1); S2 <- stats::cov(X2)
    Spair <- ((n1 - 1) * S1 + (n2 - 1) * S2) / (n1 + n2 - 2)
    if (.matrix_rank(Spair) < p) {
      return(data.frame(group1 = pr[1], group2 = pr[2], mahalanobis2 = NA_real_,
                        T2 = NA_real_, F = NA_real_, df1 = p, df2 = df2, p_value = NA_real_))
    }
    Sinv <- solve(Spair)
    D2 <- as.numeric(t(d) %*% Sinv %*% d)
    T2 <- (n1 * n2 / (n1 + n2)) * D2
    Fv <- ((n1 + n2 - p - 1) / (p * (n1 + n2 - 2))) * T2
    pv <- stats::pf(Fv, df1 = p, df2 = df2, lower.tail = FALSE)
    data.frame(group1 = pr[1], group2 = pr[2], mahalanobis2 = D2,
               T2 = T2, F = Fv, df1 = p, df2 = df2, p_value = pv)
  })
  out <- do.call(rbind, ans)
  out$p_adjusted <- stats::p.adjust(out$p_value, method = p_adjust)
  rownames(out) <- NULL
  out
}
