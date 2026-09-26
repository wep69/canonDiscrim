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
