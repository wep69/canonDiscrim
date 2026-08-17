`%||%` <- function(x, y) if (is.null(x)) y else x

.stop_if_missing_pkg <- function(pkg, feature = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    msg <- sprintf("Package '%s' is required", pkg)
    if (!is.null(feature)) msg <- paste0(msg, " for ", feature)
    stop(msg, ". Install it and retry.", call. = FALSE)
  }
  invisible(TRUE)
}

.sym <- function(M) (M + t(M)) / 2

.matrix_rank <- function(M, tol = sqrt(.Machine$double.eps)) {
  s <- svd(M, nu = 0, nv = 0)$d
  if (!length(s)) return(0L)
  sum(s > tol * max(s))
}

.condition_number <- function(M, tol = sqrt(.Machine$double.eps)) {
  ev <- eigen(.sym(M), symmetric = TRUE, only.values = TRUE)$values
  ev <- ev[ev > tol * max(abs(ev), 1)]
  if (length(ev) < 2L) return(Inf)
  max(ev) / min(ev)
}

.normalize_prior <- function(prior, groups, counts) {
  g <- length(groups)
  if (is.null(prior) || identical(prior, "sample")) {
    p <- counts / sum(counts)
  } else if (identical(prior, "equal")) {
    p <- rep(1 / g, g)
  } else {
    p <- as.numeric(prior)
    if (length(p) != g) stop("'prior' must have one value per group.", call. = FALSE)
    if (any(!is.finite(p)) || any(p < 0) || sum(p) <= 0) {
      stop("'prior' must be finite, non-negative, and sum to a positive value.", call. = FALSE)
    }
    p <- p / sum(p)
  }
  names(p) <- groups
  p
}

.prepare_formula_data <- function(formula, data, na_action = c("omit", "fail")) {
  na_action <- match.arg(na_action)
  mf <- stats::model.frame(formula, data = data, na.action = stats::na.pass)
  y <- stats::model.response(mf)
  if (is.matrix(y)) stop("Use cda_term() for multivariate-response models.", call. = FALSE)
  if (!is.factor(y)) y <- factor(y)
  tt <- stats::terms(formula, data = data)
  X <- stats::model.matrix(tt, mf)
  if ("(Intercept)" %in% colnames(X)) X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
  if (!ncol(X)) stop("No quantitative predictors were found on the right-hand side.", call. = FALSE)
  if (any(vapply(as.data.frame(X), function(z) !is.numeric(z), logical(1)))) {
    stop("All discriminator variables must be numeric after model-matrix construction.", call. = FALSE)
  }
  ok <- stats::complete.cases(X, y)
  if (!all(ok) && na_action == "fail") stop("Missing values detected and na_action='fail'.", call. = FALSE)
  list(X = X[ok, , drop = FALSE], group = droplevels(y[ok]), rows = which(ok), terms = tt, model_frame = mf[ok, , drop = FALSE])
}

.prepare_xy_data <- function(y = NULL, group = NULL, variables = NULL, data = NULL,
                             na_action = c("omit", "fail")) {
  na_action <- match.arg(na_action)
  if (!is.null(data)) {
    if (is.character(group) && length(group) == 1L) g <- data[[group]] else g <- group
    if (is.null(variables)) stop("Provide 'variables' when using data= and group=.", call. = FALSE)
    X <- as.matrix(data[, variables, drop = FALSE])
  } else {
    X <- as.matrix(y)
    g <- group
  }
  storage.mode(X) <- "double"
  if (is.null(g)) stop("A grouping variable is required.", call. = FALSE)
  g <- factor(g)
  ok <- stats::complete.cases(X, g)
  if (!all(ok) && na_action == "fail") stop("Missing values detected and na_action='fail'.", call. = FALSE)
  X <- X[ok, , drop = FALSE]
  g <- droplevels(g[ok])
  if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
  list(X = X, group = g, rows = which(ok), terms = NULL, model_frame = NULL)
}

.validate_input <- function(X, group) {
  if (!is.matrix(X) || !is.numeric(X)) stop("Predictors must form a numeric matrix.", call. = FALSE)
  if (nrow(X) != length(group)) stop("Predictor rows and group labels have different lengths.", call. = FALSE)
  if (nlevels(group) < 2L) stop("At least two groups are required.", call. = FALSE)
  if (ncol(X) < 1L) stop("At least one quantitative variable is required.", call. = FALSE)
  if (any(!is.finite(X))) stop("Predictor matrix contains non-finite values.", call. = FALSE)
  tab <- table(group)
  if (any(tab < 2L)) stop("Each group must contain at least two observations.", call. = FALSE)
  sds <- apply(X, 2, stats::sd)
  if (any(!is.finite(sds) | sds == 0)) {
    bad <- names(sds)[!is.finite(sds) | sds == 0]
    stop("Zero-variance or invalid variables: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

.resolve_case_weights <- function(n, weights = NULL, frequency = NULL) {
  w <- rep(1, n)
  if (!is.null(weights)) {
    if (length(weights) != n || any(!is.finite(weights)) || any(weights < 0)) {
      stop("'weights' must be non-negative finite values of length n.", call. = FALSE)
    }
    w <- w * weights
  }
  f <- rep(1, n)
  if (!is.null(frequency)) {
    if (length(frequency) != n || any(!is.finite(frequency)) || any(frequency < 0)) {
      stop("'frequency' must be non-negative finite values of length n.", call. = FALSE)
    }
    f <- frequency
    w <- w * f
  }
  if (sum(w) <= 0) stop("Combined case weights sum to zero.", call. = FALSE)
  list(case = w, frequency = f,
       n_for_df = if (is.null(frequency)) n else sum(f),
       has_analytic_weights = !is.null(weights),
       has_frequency = !is.null(frequency))
}

.weighted_colmean <- function(X, w) colSums(X * w) / sum(w)

.group_moments <- function(X, group, w, n_for_df) {
  lev <- levels(group)
  p <- ncol(X)
  overall <- .weighted_colmean(X, w)
  means <- matrix(NA_real_, length(lev), p, dimnames = list(lev, colnames(X)))
  group_weight <- numeric(length(lev)); names(group_weight) <- lev
  group_n <- numeric(length(lev)); names(group_n) <- lev
  E <- matrix(0, p, p, dimnames = list(colnames(X), colnames(X)))
  for (i in seq_along(lev)) {
    idx <- group == lev[i]
    wi <- w[idx]
    Xi <- X[idx, , drop = FALSE]
    mi <- .weighted_colmean(Xi, wi)
    means[i, ] <- mi
    group_weight[i] <- sum(wi)
    group_n[i] <- sum(idx)
    C <- sweep(Xi, 2, mi, "-")
    E <- E + crossprod(C * sqrt(wi), C * sqrt(wi))
  }
  H <- matrix(0, p, p, dimnames = list(colnames(X), colnames(X)))
  for (i in seq_along(lev)) {
    d <- matrix(means[i, ] - overall, ncol = 1)
    H <- H + group_weight[i] * (d %*% t(d))
  }
  df_within <- n_for_df - length(lev)
  if (df_within <= 0) stop("Non-positive within-group degrees of freedom.", call. = FALSE)
  list(overall = overall, means = means, group_weight = group_weight,
       group_n = group_n, E = .sym(E), H = .sym(H), T = .sym(E + H),
       df_within = df_within)
}

.regularize_cov <- function(S, method = c("ridge", "shrinkage"), lambda = NULL,
                            X_within = NULL) {
  method <- match.arg(method)
  if (method == "shrinkage" && requireNamespace("corpcor", quietly = TRUE) && !is.null(X_within)) {
    out <- corpcor::cov.shrink(X_within, verbose = FALSE)
    return(list(S = .sym(out), lambda = attr(out, "lambda") %||% NA_real_, engine = "corpcor::cov.shrink"))
  }
  p <- ncol(S)
  if (is.null(lambda)) lambda <- min(0.25, max(0.01, p / (p + 50)))
  if (!is.numeric(lambda) || length(lambda) != 1L || lambda < 0 || lambda >= 1) {
    stop("'lambda' must be in [0, 1).", call. = FALSE)
  }
  target <- mean(diag(S)) * diag(p)
  list(S = .sym((1 - lambda) * S + lambda * target), lambda = lambda,
       engine = if (method == "shrinkage") "ridge fallback" else "native ridge")
}

.generalized_cda <- function(E, H, df_within, n_dims = NULL, tol = 1e-10) {
  p <- ncol(E)
  rE <- .matrix_rank(E, tol)
  if (rE < p) stop("Within-group SSCP is rank deficient for the requested classical solution.", call. = FALSE)
  ee <- eigen(.sym(E), symmetric = TRUE)
  keep <- ee$values > tol * max(ee$values)
  V <- ee$vectors[, keep, drop = FALSE]
  d <- ee$values[keep]
  Einvhalf <- V %*% diag(1 / sqrt(d), nrow = length(d)) %*% t(V)
  M <- .sym(Einvhalf %*% H %*% Einvhalf)
  em <- eigen(M, symmetric = TRUE)
  vals <- pmax(em$values, 0)
  max_dim <- min(sum(vals > tol), p)
  if (!is.null(n_dims)) max_dim <- min(max_dim, as.integer(n_dims))
  if (max_dim < 1L) stop("No non-zero canonical dimension was found.", call. = FALSE)
  vals <- vals[seq_len(max_dim)]
  U <- em$vectors[, seq_len(max_dim), drop = FALSE]
  A0 <- Einvhalf %*% U
  # Scale so that A' S_pooled A = I, where S_pooled = E / df_within.
  A <- sqrt(df_within) * A0
  colnames(A) <- paste0("Can", seq_len(ncol(A)))
  rownames(A) <- rownames(E)
  list(values = vals, coefficients = A)
}

.compute_structure <- function(X, scores, group) {
  total <- stats::cor(X, scores)
  lev <- levels(group)
  withinX <- X; withinS <- scores
  for (g in lev) {
    idx <- group == g
    withinX[idx, ] <- sweep(X[idx, , drop = FALSE], 2, colMeans(X[idx, , drop = FALSE]), "-")
    withinS[idx, ] <- sweep(scores[idx, , drop = FALSE], 2, colMeans(scores[idx, , drop = FALSE]), "-")
  }
  pooled <- suppressWarnings(stats::cor(withinX, withinS))
  xm <- do.call(rbind, lapply(lev, function(g) colMeans(X[group == g, , drop = FALSE])))
  sm <- do.call(rbind, lapply(lev, function(g) colMeans(scores[group == g, , drop = FALSE])))
  between <- if (nrow(xm) > 2L) suppressWarnings(stats::cor(xm, sm)) else matrix(NA_real_, ncol(X), ncol(scores), dimnames = list(colnames(X), colnames(scores)))
  list(total = total, pooled = pooled, between = between)
}

.align_directions <- function(B, A) {
  k <- min(ncol(B), ncol(A))
  B <- B[, seq_len(k), drop = FALSE]
  A <- A[, seq_len(k), drop = FALSE]
  s <- svd(crossprod(B, A))
  R <- s$u %*% t(s$v)
  B %*% R
}

.principal_angles <- function(A, B) {
  qa <- qr.Q(qr(A)); qb <- qr.Q(qr(B))
  s <- svd(crossprod(qa, qb), nu = 0, nv = 0)$d
  s <- pmin(1, pmax(-1, s))
  acos(s)
}

.audit_add <- function(audit, step, decision, reason = NA_character_, severity = "info") {
  rbind(audit, data.frame(step = step, decision = decision, reason = reason,
                          severity = severity, stringsAsFactors = FALSE))
}
