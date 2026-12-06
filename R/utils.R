`%||%` <- function(x, y) if (is.null(x)) y else x

.stop_if_missing_pkg <- function(pkg, feature = NULL) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    msg <- sprintf("Package '%s' is required", pkg)
    if (!is.null(feature)) msg <- paste0(msg, " for ", feature)
    stop(msg, ". Install it and retry.", call. = FALSE)
  }
  invisible(TRUE)
}

.sym <- function(M) M / 2 + t(M) / 2

.matrix_rank <- function(M, tol = sqrt(.Machine$double.eps)) {
  s <- svd(M, nu = 0, nv = 0)$d
  if (!length(s)) return(0L)
  sum(s > tol * max(s))
}

.condition_number <- function(M, tol = sqrt(.Machine$double.eps)) {
  .sscp_matrix_diagnostic(M, tol)$condition_number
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
  list(X = X[ok, , drop = FALSE], group = droplevels(y[ok]), rows = which(ok), original_n = nrow(mf), terms = tt, model_frame = mf[ok, , drop = FALSE])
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
  if (nrow(X) != length(g)) stop("Predictor rows and group labels have different lengths.", call. = FALSE)
  original_n <- nrow(X)
  g <- factor(g)
  ok <- stats::complete.cases(X, g)
  if (!all(ok) && na_action == "fail") stop("Missing values detected and na_action='fail'.", call. = FALSE)
  X <- X[ok, , drop = FALSE]
  g <- droplevels(g[ok])
  if (is.null(colnames(X))) colnames(X) <- paste0("X", seq_len(ncol(X)))
  list(X = X, group = g, rows = which(ok), original_n = original_n, terms = NULL, model_frame = NULL)
}

.validate_input <- function(X, group, frequency = rep(1, nrow(X))) {
  if (!is.matrix(X) || !is.numeric(X)) stop("Predictors must form a numeric matrix.", call. = FALSE)
  if (nrow(X) != length(group)) stop("Predictor rows and group labels have different lengths.", call. = FALSE)
  if (nlevels(group) < 2L) stop("At least two groups are required.", call. = FALSE)
  if (ncol(X) < 1L) stop("At least one quantitative variable is required.", call. = FALSE)
  if (any(!is.finite(X))) stop("Predictor matrix contains non-finite values.", call. = FALSE)
  tab <- tapply(frequency, group, sum)
  if (any(tab < 2L)) stop("Each group must contain at least two positive-mass observations (counting frequencies).", call. = FALSE)
  sds <- apply(X, 2, stats::sd)
  if (any(!is.finite(sds) | sds == 0)) {
    bad <- names(sds)[!is.finite(sds) | sds == 0]
    stop("Zero-variance or invalid variables: ", paste(bad, collapse = ", "), call. = FALSE)
  }
  invisible(TRUE)
}

# Weight vectors always refer to the original input rows, before NA omission.
.validate_weight_vector <- function(x, n, frequency = FALSE) {
  if (is.null(x)) return(invisible(NULL))
  label <- if (frequency) "frequency" else "weights"
  if (!is.numeric(x) || !is.null(dim(x)) || length(x) != n ||
      any(!is.finite(x)) || any(x < 0))
    stop(sprintf("'%s' must be a non-negative finite numeric vector of original input length.", label), call. = FALSE)
  if (frequency && (any(x != floor(x)) || sum(x) > 2^53 - 1))
    stop("'frequency' must contain exact non-negative integer counts with representable total.", call. = FALSE)
  invisible(NULL)
}

.resolve_case_weights <- function(n, weights = NULL, frequency = NULL) {
  .validate_weight_vector(weights, n); .validate_weight_vector(frequency, n, TRUE)
  a <- if (is.null(weights)) rep(1, n) else as.numeric(weights)
  f <- if (is.null(frequency)) rep(1, n) else as.numeric(frequency)
  w <- a * f
  if (any(!is.finite(w)) || any(a > 0 & f > 0 & w == 0) || !is.finite(sum(w)) || sum(w) <= 0)
    stop("Combined case weights must be finite with positive, representable total mass.", call. = FALSE)
  list(case = w, analytic = a, frequency = f, n_for_df = sum(f[w > 0]),
       has_analytic_weights = !is.null(weights), has_frequency = !is.null(frequency),
       semantics = "frequency replicates; analytic case mass; nominal divisor only")
}

.nonunit_weights <- function(fit) {
  wr <- fit$data_info$weights
  isTRUE(wr$has_analytic_weights) ||
    (isTRUE(wr$has_frequency) && any(wr$frequency != 1)) ||
    any(fit$case_weights != 1)
}

.require_unweighted <- function(fit, feature) {
  if (.nonunit_weights(fit))
    stop(feature, " does not yet support analytic weights or non-unit frequencies; use an explicitly unweighted fit or an appropriate external method.", call. = FALSE)
  invisible(NULL)
}

.weighted_colmean <- function(X, w) colSums(X * w) / sum(w)

.group_moments <- function(X, group, w, n_for_df) {
  lev <- levels(group)
  p <- ncol(X)
  if (!is.matrix(X) || !is.numeric(X) || any(!is.finite(X)) ||
      nrow(X) != length(group) || anyNA(group) || !length(lev) ||
      !is.numeric(w) || length(w) != nrow(X) || any(!is.finite(w)) ||
      any(w < 0) || !is.finite(sum(w)) || sum(w) <= 0) {
    stop("Invalid data or case weights for SSCP computation.", call. = FALSE)
  }
  df_within <- n_for_df - length(lev)
  if (length(df_within) != 1L || !is.finite(df_within) || df_within <= 0)
    stop("Non-positive or invalid nominal within-group degrees of freedom.", call. = FALSE)
  # Normalize the weights before computing the means to avoid needless
  # overflow in weighted sums. Zero-mass rows contribute exactly zero.
  wm <- function(Z, v) colSums(Z * (v / sum(v)))
  overall <- wm(X, w)
  means <- matrix(NA_real_, length(lev), p, dimnames = list(lev, colnames(X)))
  group_weight <- group_n <- stats::setNames(numeric(length(lev)), lev)
  E <- H <- matrix(0, p, p, dimnames = list(colnames(X), colnames(X)))
  for (i in seq_along(lev)) {
    idx <- group == lev[i]
    wi <- w[idx]
    Xi <- X[idx, , drop = FALSE]
    group_weight[i] <- sum(wi)
    group_n[i] <- sum(idx)
    if (group_weight[i] <= 0)
      stop("Group has zero total case weight: ", lev[i], call. = FALSE)
    mi <- wm(Xi, wi)
    means[i, ] <- mi
    C <- sweep(Xi, 2, mi, "-")
    E <- E + crossprod(C * sqrt(wi))
    d <- (mi - overall) * sqrt(group_weight[i])
    H <- H + tcrossprod(d)
  }
  # Compute the total independently: closure is a check, not a definition.
  T <- crossprod(sweep(X, 2, overall, "-") * sqrt(w))
  if (any(!is.finite(E)) || any(!is.finite(H)) || any(!is.finite(T)))
    stop("Non-finite SSCP; inspect numerical scale and weights.", call. = FALSE)
  list(overall = overall, means = means, group_weight = group_weight,
       group_n = group_n, E = .sym(E), H = .sym(H), T = .sym(T),
       df_within = df_within)
}

# Validate dimensions before fitting any backend.
.validate_n_dims <- function(n_dims) {
  if (!is.null(n_dims) && (!is.numeric(n_dims) || length(n_dims) != 1L ||
      !is.finite(n_dims) || n_dims < 1 || n_dims != floor(n_dims)))
    stop("'n_dims' must be NULL or a positive integer.", call. = FALSE)
  invisible(n_dims)
}

.generalized_cda <- function(E, H, df_within, n_dims = NULL, tol = 1e-10) {
  .sscp_tol(tol); .validate_n_dims(n_dims)
  if (!is.numeric(df_within) || length(df_within) != 1L ||
      !is.finite(df_within) || df_within <= 0)
    stop("Invalid within-group divisor.", call. = FALSE)
  de <- .sscp_matrix_diagnostic(E, tol)
  dh <- .sscp_matrix_diagnostic(H, tol)
  if (!identical(dim(E), dim(H))) stop("H and E must have equal dimensions.", call. = FALSE)
  if (!de$positive_definite)
    stop("Within-group SSCP is not numerically positive definite (rank deficient or indefinite).", call. = FALSE)
  if (!dh$positive_semidefinite) stop("H must be symmetric positive semidefinite.", call. = FALSE)
  p <- ncol(E); esc <- max(abs(E)); hsc <- max(abs(H))
  if (hsc == 0) stop("No non-zero canonical dimension was found.", call. = FALSE)
  ee <- eigen(.sym(E / esc), symmetric = TRUE)
  W <- sweep(ee$vectors, 2, sqrt(ee$values), "/")
  M <- .sym(crossprod(W, (H / hsc) %*% W))
  em <- eigen(M, symmetric = TRUE)
  peak <- max(abs(em$values)); cutoff <- tol * peak
  if (any(em$values < -cutoff)) stop("Material negative canonical root.", call. = FALSE)
  keep <- em$values > cutoff
  if (!any(keep)) stop("No non-zero canonical dimension was found.", call. = FALSE)
  # Avoid avoidable overflow in scale ratios; reject nonrepresentable roots.
  roots <- numeric(p)
  roots[keep] <- exp(log(em$values[keep]) + log(hsc) - log(esc))
  if (any(!is.finite(roots[keep]) | roots[keep] <= 0))
    stop("Canonical roots are outside representable numeric range.", call. = FALSE)
  r <- sum(keep); k <- if (is.null(n_dims)) r else min(r, n_dims)
  idx <- seq_len(k)
  A <- (W %*% em$vectors[, idx, drop = FALSE]) * (sqrt(df_within) / sqrt(esc))
  if (any(!is.finite(A))) stop("Non-finite canonical coefficients.", call. = FALSE)
  # Deterministic sign for each simple root; tied axes remain non-unique.
  signs <- vapply(seq_len(k), function(j) if (A[which.max(abs(A[,j])),j] < 0) -1 else 1, numeric(1))
  A <- sweep(A, 2, signs, "*")
  colnames(A) <- paste0("Can", idx); rownames(A) <- rownames(E)
  scaled <- roots / max(roots); share <- scaled / sum(scaled)
  # Diagnostics in the scaled/whitened problem avoid unit-dependent residuals.
  U <- em$vectors[, idx, drop = FALSE]
  res <- M %*% U - sweep(U, 2, em$values[idx], "*")
  gaps <- c((em$values[-p] - em$values[-1L]) / peak, NA_real_)
  spectrum <- data.frame(dimension = seq_len(p), eigenvalue = roots,
                         estimable = keep, retained = seq_len(p) <= k,
                         proportion = share, cumulative = cumsum(share),
                         relative_gap_next = gaps)
  metricA <- A * (sqrt(esc) / sqrt(df_within))
  list(values = roots[idx], coefficients = A,
       spectrum = list(table = spectrum, rank = r, retained = k,
                       retained_share = sum(share[idx]), tolerance = tol,
                       relative_cutoff = tol,
                       normalization_error = max(abs(crossprod(metricA, (E / esc) %*% metricA) - diag(k))),
                       eigen_residual = max(abs(res)) / peak,
                       condition_E = de$condition_number,
                       source = "fitted H/E generalized eigenproblem"))
}

.canonical_dimension_table <- function(ge) {
  v <- ge$values; p <- ge$spectrum$table$proportion[seq_along(v)]
  rsq <- v / (1 + v); q <- (v / max(v)); q <- q / sum(q)
  data.frame(dimension = seq_along(v), name = colnames(ge$coefficients),
             eigenvalue = v, canonical_correlation = sqrt(rsq),
             squared_correlation = rsq, proportion = p, cumulative = cumsum(p),
             proportion_retained = q, cumulative_retained = cumsum(q),
             stringsAsFactors = FALSE)
}

# Weighted correlations, with zero-variance entries undefined (NA).
.weighted_crosscor <- function(X, Y, w) {
  w <- w / sum(w)
  xc <- sweep(X, 2, colSums(X * w), "-") * sqrt(w)
  yc <- sweep(Y, 2, colSums(Y * w), "-") * sqrt(w)
  # Scale columns first to avoid squaring very large/small numbers.
  sx <- apply(abs(xc), 2, max); sy <- apply(abs(yc), 2, max)
  sx[sx == 0] <- 1; sy[sy == 0] <- 1
  xc <- sweep(xc, 2, sx, "/"); yc <- sweep(yc, 2, sy, "/")
  den <- outer(sqrt(colSums(xc^2)), sqrt(colSums(yc^2)))
  out <- crossprod(xc, yc); out[den == 0] <- NA_real_
  out <- out / ifelse(den == 0, 1, den)
  out[] <- pmax(-1, pmin(1, out))
  out
}

.compute_structure <- function(X, scores, group, w = rep(1, nrow(X))) {
  total <- .weighted_crosscor(X, scores, w)
  lev <- levels(group)
  withinX <- X; withinS <- scores
  xm <- matrix(0, length(lev), ncol(X), dimnames = list(lev, colnames(X)))
  sm <- matrix(0, length(lev), ncol(scores), dimnames = list(lev, colnames(scores)))
  mass <- numeric(length(lev))
  for (i in seq_along(lev)) {
    idx <- group == lev[i]; wi <- w[idx]; mass[i] <- sum(wi)
    xm[i,] <- colSums(X[idx, , drop = FALSE] * (wi / mass[i]))
    sm[i,] <- colSums(scores[idx, , drop = FALSE] * (wi / mass[i]))
    withinX[idx, ] <- sweep(X[idx, , drop = FALSE], 2, xm[i,], "-")
    withinS[idx, ] <- sweep(scores[idx, , drop = FALSE], 2, sm[i,], "-")
  }
  list(total = total, pooled = .weighted_crosscor(withinX, withinS, w),
       between = .weighted_crosscor(xm, sm, mass))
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

# ---------------------------------------------------------------------------
# Reproducible seeding that does not disturb the caller.
#
# Every exported function that takes `seed` routes its random part through
# this helper. The reason is a concrete one: a bare set.seed() inside the
# function leaves the global generator in a state the caller did not ask
# for, and that state is determined by the function's own seed rather than
# by the caller's set.seed(). The practical damage is a Monte Carlo loop
# that passes a fixed `seed` returns N identical replicates, with a
# standard deviation of zero and perfect coverage, and none of those
# numbers looks wrong.
#
# The state is saved and restored, including on error, and the helper
# works whether or not .Random.seed existed on entry.
# ---------------------------------------------------------------------------
.com_semente <- function(expr, seed = NULL) {
  tinha <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  antes <- if (tinha) get(".Random.seed", envir = globalenv()) else NULL
  if (!is.null(seed)) set.seed(seed)
  on.exit({
    if (tinha) {
      assign(".Random.seed", antes, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  force(expr)
}

# ---------------------------------------------------------------------------
# Capture output a backend writes straight to stdout.
#
# Some engines print progress with cat() rather than through message(), so
# message = FALSE and warning = FALSE do not touch it and the caller's
# document fills with text that is not a result. The level guard matters:
# if the expression closes the sink itself, a naive sink() in on.exit emits
# "no sink to remove" and replaces a quiet call with a new warning.
# ---------------------------------------------------------------------------
.com_silencioso <- function(expr) {
  tmp <- tempfile()
  n0 <- sink.number()
  on.exit({
    while (sink.number() > n0) sink()
    unlink(tmp)
  }, add = TRUE)
  sink(tmp)
  suppressWarnings(suppressMessages(force(expr)))
}

# ---------------------------------------------------------------------------
# Greedy forward selection on Wilks' lambda.
#
# This replaces klaR::greedy.wilks, which fails as soon as the candidate
# pool holds more than a handful of variables: it builds an intermediate
# model by calling formula() on a character vector longer than one, which
# is an error in current R. The criterion is the same one, computed here
# from the package's own between/within matrices.
#
# At each step the candidate that most reduces Wilks' lambda is taken. It
# is retained while the test that the dimension it adds is zero stays
# significant at `level`; the first variable is always retained, because
# otherwise the procedure can never start. Selection stops when no
# remaining candidate improves the model.
# ---------------------------------------------------------------------------

## Between/within SSCP for a column subset, plus Wilks' lambda and the
## canonical roots of that subset, and the Bartlett test that the LAST
## of those roots is zero.
##
## The Bartlett form is the one cda_test_dimensions() already uses for the
## full model, so the stepwise criterion and the dimension test agree by
## construction instead of by coincidence. The canonical roots come from
## the same whitening the package uses, so the lambda reported here is
## the same quantity cda_test_dimensions() reports.
.wilks_moments <- function(X, group, idx) {
  k <- length(idx)
  if (k < 1L) return(list(lambda = 1, roots = numeric(0), p_last = 1))
  gN <- length(levels(group))
  n  <- length(group)
  E <- matrix(0, k, k); H <- matrix(0, k, k)
  medias <- matrix(NA_real_, gN, k)
  for (i in seq_len(gN)) {
    linhas <- group == levels(group)[i]
    m <- colMeans(X[linhas, idx, drop = FALSE])
    medias[i, ] <- m
    C <- sweep(X[linhas, idx, drop = FALSE], 2, m, "-")
    E <- E + crossprod(C)
  }
  centro <- colMeans(medias)
  for (i in seq_len(gN)) {
    d <- matrix(medias[i, ] - centro, ncol = 1)
    H <- H + sum(group == levels(group)[i]) * (d %*% t(d))
  }
  E <- E + diag(1e-12, k)

  ee <- eigen((E + t(E)) / 2, symmetric = TRUE)
  keep <- ee$values > 1e-10 * max(ee$values)
  if (!any(keep)) return(list(lambda = 1, roots = numeric(0), p_last = 1))
  V <- ee$vectors[, keep, drop = FALSE]
  dv <- ee$values[keep]
  Einv <- V %*% diag(1 / sqrt(dv), nrow = length(dv)) %*% t(V)
  M <- Einv %*% H %*% Einv
  M <- (M + t(M)) / 2
  roots <- pmax(eigen(M, symmetric = TRUE)$values, 0)
  roots <- roots[roots > 1e-10 * max(roots, 1e-300)]
  r <- length(roots)
  if (r == 0L) return(list(lambda = 1, roots = roots, p_last = 1))
  lambda <- prod(1 / (1 + roots))

  ## Bartlett test that the last root is zero, with the same cfac and df
  ## construction cda_test_dimensions() uses.
  cfac <- n - 1 - (k + gN) / 2
  s <- r - 1L
  df <- max(1, (k - s) * (gN - 1L - s))
  lambda_reduzido <- if (r == 1L) 1 else prod(1 / (1 + roots[-r]))
  chi <- -cfac * log(lambda / lambda_reduzido)
  list(lambda = lambda, roots = roots,
       p_last = stats::pchisq(chi, df = df, lower.tail = FALSE))
}

## Ranking over all candidates, retained variables first, in selection
## order. The score is one minus Wilks' lambda of the model AS IT STOOD
## when the variable entered, so the column is monotone along the
## selection order and reads as the criterion's own progress. Variables
## that were tried and rejected carry the score of the trial, which is
## why they sort below the retained ones.
.wilks_greedy <- function(X, group, level = 0.2) {
  X <- as.matrix(X); storage.mode(X) <- "double"
  nms <- colnames(X)
  p <- ncol(X)
  escolhidas <- integer(0)
  restantes <- seq_len(p)
  trilha <- list()

  for (passo in seq_len(p)) {
    if (!length(restantes)) break
    lambdas <- vapply(restantes,
                      function(j) .wilks_moments(X, group, c(escolhidas, j))$lambda,
                      numeric(1))
    melhor <- restantes[which.min(lambdas)]
    ## a candidate that no longer improves the model ends the search
    if (length(escolhidas) &&
        min(lambdas) >= .wilks_moments(X, group, escolhidas)$lambda - 1e-12) {
      trilha[[length(trilha) + 1L]] <- data.frame(
        step = passo, variable = nms[melhor], wilks_lambda = min(lambdas),
        p_value = NA_real_, added = FALSE, stringsAsFactors = FALSE)
      break
    }
    novo <- c(escolhidas, melhor)
    mom <- .wilks_moments(X, group, novo)
    adiciona <- is.na(mom$p_last) || mom$p_last < level
    trilha[[length(trilha) + 1L]] <- data.frame(
      step = passo, variable = nms[melhor],
      wilks_lambda = mom$lambda,
      p_value = mom$p_last, added = adiciona, stringsAsFactors = FALSE)
    if (!adiciona && length(escolhidas)) break
    escolhidas <- novo
    restantes <- setdiff(restantes, melhor)
  }

  trilha <- do.call(rbind, trilha[lengths(trilha) > 0])
  if (is.null(trilha)) {
    return(data.frame(variable = nms, score = rep(0, p),
                      stringsAsFactors = FALSE))
  }
  ## Score = 1 - lambda of the model at the moment of the trial, so the
  ## retained block is strictly decreasing and the rejected one follows.
  ## The score is indexed BY NAME: values repeat across steps, so
  ## setdiff() on the values would scramble the mapping. A variable the
  ## search never reached, which happens when it stops early, falls back
  ## to its univariate score so the ranking covers every candidate.
  score_por_nome <- stats::setNames(1 - trilha$wilks_lambda, trilha$variable)
  var_ord <- c(trilha$variable[trilha$added],
               setdiff(nms, trilha$variable[trilha$added]))
  score_ord <- vapply(var_ord, function(v) {
    vv <- score_por_nome[intersect(names(score_por_nome), v)]
    if (length(vv) == 0L) {
      ## never tried: its univariate separation, the same quantity the
      ## first step would have scored
      return(1 - .wilks_moments(X, group, match(v, nms))$lambda)
    }
    max(vv, na.rm = TRUE)
  }, numeric(1))
  data.frame(variable = var_ord, score = score_ord, stringsAsFactors = FALSE)
}
