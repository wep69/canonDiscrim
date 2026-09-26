#' Fit canonical discriminant analysis
#'
#' @description
#' Fits one-way canonical discriminant analysis (CDA) from a grouping factor and
#' quantitative variables. The native classical solution solves the generalized
#' eigenproblem for the between-group and within-group SSCP matrices. Optional
#' ridge, shrinkage, resistant, and sparse-direction routes are available.
#'
#' @param formula Formula of the form `group ~ x1 + x2 + ...`.
#' @param data Data frame used with `formula`, or with `group` and `variables`.
#' @param y Numeric matrix when using the matrix interface.
#' @param group Grouping factor, or a column name in `data`.
#' @param variables Character vector of quantitative variable names in `data`.
#' @param method One of `"auto"`, `"classical"`, `"ridge"`, `"shrinkage"`,
#'   `"resistant"`, or `"sparse"`.
#' @param engine `"native"` for the package implementation or `"candisc"` to
#'   attach an independently fitted `candisc::candisc()` reference solution to a
#'   classical fit for cross-backend validation.
#' @param prior Classification prior metadata: `"sample"`, `"equal"`, or a
#'   numeric vector. Priors do not change the default descriptive CDA geometry.
#' @param weights Optional non-negative analytic weights.
#' @param frequency Optional frequency weights. Frequency weights affect the
#'   nominal degrees of freedom and confidence-circle sample sizes.
#' @param n_dims Maximum number of retained discriminant dimensions.
#' @param lambda Regularization amount for ridge/shrinkage fallback.
#' @param sparse_stop `sparseLDA::sda()` stop parameter when `method="sparse"`.
#' @param sparse_lambda L2 penalty passed to `sparseLDA::sda()`.
#' @param na_action Missing-value policy, `"omit"` or `"fail"`.
#' @param tol Numerical rank tolerance.
#' @param ... Reserved for extensions.
#'
#' @return An object of class `cda_fit`.
#' @export
#' @examples
#'#' # Classical CDA on iris
#'#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'#'            data = iris)
#'#' print(fit)
#'#'
#'#' # Matrix interface
#'#' fit2 <- cda(y = iris[, 1:4], group = iris$Species)
#'#' print(fit2)
#'#'
#'#' # Ridge fallback for ill-conditioned data
#'#' fit3 <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'#'             data = iris, method = "ridge")
#'#' print(fit3)
cda <- function(formula = NULL, data = NULL, y = NULL, group = NULL,
                variables = NULL,
                method = c("auto", "classical", "ridge", "shrinkage", "resistant", "sparse"),
                engine = c("native", "candisc"), prior = "sample", weights = NULL,
                frequency = NULL, n_dims = NULL, lambda = NULL,
                sparse_stop = NULL, sparse_lambda = 1e-6,
                na_action = c("omit", "fail"), tol = 1e-10, ...) {
  method <- match.arg(method)
  engine <- match.arg(engine)
  na_action <- match.arg(na_action)
  prep <- if (!is.null(formula)) .prepare_formula_data(formula, data, na_action) else
    .prepare_xy_data(y = y, group = group, variables = variables, data = data, na_action = na_action)
  X <- prep$X; g <- prep$group
  .validate_input(X, g)
  n <- nrow(X); p <- ncol(X); G <- nlevels(g)
  if (!is.null(weights)) weights <- weights[prep$rows]
  if (!is.null(frequency)) frequency <- frequency[prep$rows]
  wr <- .resolve_case_weights(n, weights, frequency)
  mom <- .group_moments(X, g, wr$case, wr$n_for_df)
  audit <- data.frame(step = character(), decision = character(), reason = character(), severity = character(), stringsAsFactors = FALSE)
  audit <- .audit_add(audit, "input", "accepted", sprintf("n=%d, p=%d, groups=%d", n, p, G))
  rankE <- .matrix_rank(mom$E, tol)
  condE <- .condition_number(mom$E, tol)

  chosen <- method
  if (method == "auto") {
    if (rankE < p || !is.finite(condE) || condE > 1e8) {
      chosen <- "ridge"
      audit <- .audit_add(audit, "routing", "ridge", "Classical within-group SSCP is singular or severely ill-conditioned.", "warning")
    } else {
      chosen <- "classical"
      audit <- .audit_add(audit, "routing", "classical", "Within-group SSCP is full rank and numerically admissible.")
    }
  }

  if (chosen == "sparse") {
    return(.fit_sparse_cda(X, g, prep, wr, mom, prior, n_dims, sparse_stop,
                           sparse_lambda, audit, match.call()))
  }
  if (chosen == "resistant") {
    return(.fit_resistant_cda(X, g, prep, wr, prior, n_dims, tol, audit, match.call()))
  }

  E_used <- mom$E
  reg <- NULL
  if (chosen %in% c("ridge", "shrinkage")) {
    Xw <- X
    for (lv in levels(g)) {
      idx <- g == lv
      Xw[idx, ] <- sweep(X[idx, , drop = FALSE], 2, mom$means[lv, ], "-")
    }
    S <- mom$E / mom$df_within
    reg <- .regularize_cov(S, method = chosen, lambda = lambda, X_within = Xw)
    E_used <- reg$S * mom$df_within
    audit <- .audit_add(audit, "regularization", chosen,
                        sprintf("Regularized pooled covariance via %s; lambda=%s", reg$engine, format(reg$lambda, digits = 4)), "warning")
  } else if (rankE < p) {
    stop("Classical CDA is not estimable because the within-group SSCP is rank deficient. Use method='ridge', 'shrinkage', 'sparse', or 'auto'.", call. = FALSE)
  }

  ge <- .generalized_cda(E_used, mom$H, mom$df_within, n_dims = n_dims, tol = tol)
  centered <- sweep(X, 2, mom$overall, "-")
  scores <- centered %*% ge$coefficients
  centroids <- rowsum(scores * wr$case, g) / as.numeric(rowsum(matrix(wr$case), g))
  rownames(centroids) <- levels(g)
  structures <- .compute_structure(X, scores, g)
  cancor <- sqrt(ge$values / (1 + ge$values))
  prop <- ge$values / sum(ge$values)
  dims <- data.frame(dimension = seq_along(ge$values),
                     name = colnames(ge$coefficients),
                     eigenvalue = ge$values,
                     canonical_correlation = cancor,
                     squared_correlation = cancor^2,
                     proportion = prop,
                     cumulative = cumsum(prop),
                     stringsAsFactors = FALSE)
  counts <- as.numeric(table(g)); names(counts) <- levels(g)
  pri <- .normalize_prior(prior, levels(g), counts)
  raw_coef <- ge$coefficients
  pooled_sd <- sqrt(diag(E_used / mom$df_within))
  total_sd <- apply(X, 2, stats::sd)
  coef_pooled <- raw_coef * pooled_sd
  coef_total <- raw_coef * total_sd
  out <- list(
    call = match.call(), formula = formula, terms = prep$terms,
    data_info = list(n = n, p = p, groups = G, rows_used = prep$rows,
                     variable_names = colnames(X), group_levels = levels(g),
                     weights = wr, method_requested = method, method_used = chosen,
                     engine = engine, geometry_type = "canonical"),
    X = X, group = g, case_weights = wr$case, prior = pri,
    matrices = list(E = mom$E, E_used = E_used, H = mom$H, T = mom$T,
                    pooled_covariance = E_used / mom$df_within,
                    raw_pooled_covariance = mom$E / mom$df_within,
                    df_within = mom$df_within),
    means = list(overall = mom$overall, groups = mom$means),
    canonical = list(dimensions = dims, coefficients = raw_coef,
                     coefficients_pooled = coef_pooled,
                     coefficients_total = coef_total,
                     structures = structures, scores = scores,
                     centroids = centroids),
    diagnostics = list(rank_E = rankE, condition_E = condE),
    regularization = reg, audit = audit,
    backend_model = NULL, preprocessing = NULL,
    algorithm_version = "cda-native-0.1"
  )
  if (engine == "candisc") {
    if (chosen != "classical") stop("engine='candisc' is currently available only for classical one-way CDA.", call. = FALSE)
    .stop_if_missing_pkg("candisc", "the candisc reference engine")
    dd <- data.frame(.group = g, X, check.names = FALSE)
    vn <- paste0(".v", seq_len(ncol(X)))
    names(dd) <- c(".group", vn)
    ff <- stats::as.formula(paste0("cbind(", paste(vn, collapse=","), ") ~ .group"))
    mm <- stats::lm(ff, data=dd)
    ref <- try(candisc::candisc(mm, term=".group"), silent=TRUE)
    if (inherits(ref,"try-error")) stop("candisc reference engine failed: ", as.character(ref), call.=FALSE)
    out$backend_model <- ref
    out$data_info$engine <- "native+candisc-reference"
    out$audit <- .audit_add(out$audit, "reference engine", "candisc::candisc",
                            "A separate candisc solution was attached for cross-backend validation; native coordinates remain the package's standardized output.")
  }
  class(out) <- "cda_fit"
  out
}

.fit_sparse_cda <- function(X, g, prep, wr, mom, prior, n_dims, sparse_stop,
                            sparse_lambda, audit, call) {
  .stop_if_missing_pkg("sparseLDA", "method='sparse'")
  norm <- sparseLDA::normalize(X)
  Xn <- norm$Xc
  Q <- min(nlevels(g) - 1L, ncol(Xn))
  if (!is.null(n_dims)) Q <- min(Q, as.integer(n_dims))
  if (is.null(sparse_stop)) sparse_stop <- -min(ncol(Xn), max(2L, ceiling(sqrt(ncol(Xn)))))
  ## sparseLDA::sda() draws random starts internally and takes no seed, so
  ## the call is wrapped: the caller's random stream is restored, and the
  ## caller's own set.seed() is what governs reproducibility here.
  sp <- .com_semente(
    sparseLDA::sda(Xn, g, lambda = sparse_lambda, stop = sparse_stop,
                   Q = Q, trace = FALSE))
  beta <- as.matrix(sp$beta)
  if (ncol(beta) > Q) beta <- beta[, seq_len(Q), drop = FALSE]
  colnames(beta) <- paste0("SCan", seq_len(ncol(beta)))
  scores <- Xn %*% beta
  colnames(scores) <- colnames(beta)
  centroids <- rowsum(scores * wr$case, g) / as.numeric(rowsum(matrix(wr$case), g))
  structures <- .compute_structure(X, scores, g)
  dims <- data.frame(dimension = seq_len(ncol(beta)), name = colnames(beta),
                     eigenvalue = NA_real_, canonical_correlation = NA_real_,
                     squared_correlation = NA_real_, proportion = NA_real_, cumulative = NA_real_)
  counts <- as.numeric(table(g)); names(counts) <- levels(g)
  audit <- .audit_add(audit, "sparse geometry", "sparseLDA::sda",
                      "Sparse discriminant directions are not identical to classical canonical roots; classical eigenvalue tests are disabled.", "warning")
  out <- list(call = call, formula = NULL, terms = prep$terms,
              data_info = list(n = nrow(X), p = ncol(X), groups = nlevels(g), rows_used = prep$rows,
                               variable_names = colnames(X), group_levels = levels(g),
                               weights = wr, method_requested = "sparse", method_used = "sparse",
                               engine = "sparseLDA", geometry_type = "sparse_discriminant"),
              X = X, group = g, case_weights = wr$case,
              prior = .normalize_prior(prior, levels(g), counts),
              matrices = list(E = mom$E, E_used = NA, H = mom$H, T = mom$T,
                              pooled_covariance = mom$E / mom$df_within,
                              raw_pooled_covariance = mom$E / mom$df_within,
                              df_within = mom$df_within),
              means = list(overall = mom$overall, groups = mom$means),
              canonical = list(dimensions = dims, coefficients = beta,
                               coefficients_pooled = NA, coefficients_total = NA,
                               structures = structures, scores = scores, centroids = centroids),
              diagnostics = list(rank_E = .matrix_rank(mom$E), condition_E = .condition_number(mom$E)),
              regularization = list(lambda = sparse_lambda, stop = sparse_stop),
              audit = audit, backend_model = sp, preprocessing = norm,
              algorithm_version = "sparseLDA-adapter-0.1")
  class(out) <- "cda_fit"
  out
}

.fit_resistant_cda <- function(X, g, prep, wr, prior, n_dims, tol, audit, call) {
  .stop_if_missing_pkg("MASS", "method='resistant'")
  lev <- levels(g); p <- ncol(X)
  centers <- matrix(NA_real_, length(lev), p, dimnames = list(lev, colnames(X)))
  covs <- vector("list", length(lev)); names(covs) <- lev
  ns <- as.numeric(table(g)); names(ns) <- lev
  for (i in seq_along(lev)) {
    Xi <- X[g == lev[i], , drop = FALSE]
    ## MASS::cov.rob(method = "mve") starts from a random subsample and
    ## takes no seed; wrapping keeps the caller's random stream intact.
    rb <- try(.com_semente(MASS::cov.rob(Xi, method = "mve")), silent = TRUE)
    if (inherits(rb, "try-error")) {
      centers[i, ] <- apply(Xi, 2, stats::median)
      covs[[i]] <- stats::cov(Xi)
    } else {
      centers[i, ] <- rb$center
      covs[[i]] <- rb$cov
    }
  }
  dfw <- nrow(X) - length(lev)
  Sp <- Reduce(`+`, Map(function(S, n) (n - 1) * S, covs, ns)) / dfw
  overall <- colSums(centers * ns) / sum(ns)
  H <- matrix(0, p, p)
  for (i in seq_along(lev)) {
    d <- matrix(centers[i, ] - overall, ncol = 1)
    H <- H + ns[i] * d %*% t(d)
  }
  dimnames(H) <- list(colnames(X), colnames(X)); dimnames(Sp) <- dimnames(H)
  E <- Sp * dfw
  if (.matrix_rank(E, tol) < p) {
    rg <- .regularize_cov(Sp, "ridge", lambda = 0.05)
    Sp <- rg$S; E <- Sp * dfw
    audit <- .audit_add(audit, "resistant covariance", "regularized", "Robust pooled covariance was rank deficient; a 0.05 ridge was added.", "warning")
  }
  ge <- .generalized_cda(E, H, dfw, n_dims, tol)
  scores <- sweep(X, 2, overall, "-") %*% ge$coefficients
  centroids <- do.call(rbind, lapply(lev, function(z) colMeans(scores[g == z, , drop = FALSE])))
  rownames(centroids) <- lev
  structures <- .compute_structure(X, scores, g)
  vals <- ge$values; cancor <- sqrt(vals / (1 + vals)); prop <- vals / sum(vals)
  dims <- data.frame(dimension = seq_along(vals), name = colnames(ge$coefficients), eigenvalue = vals,
                     canonical_correlation = cancor, squared_correlation = cancor^2,
                     proportion = prop, cumulative = cumsum(prop))
  counts <- as.numeric(table(g)); names(counts) <- lev
  audit <- .audit_add(audit, "resistant geometry", "MASS::cov.rob", "Robust group location/covariance sensitivity analysis; classical inferential p-values should not be reused.", "warning")
  out <- list(call = call, formula = NULL, terms = prep$terms,
              data_info = list(n = nrow(X), p = p, groups = length(lev), rows_used = prep$rows,
                               variable_names = colnames(X), group_levels = lev, weights = wr,
                               method_requested = "resistant", method_used = "resistant",
                               engine = "MASS::cov.rob", geometry_type = "resistant_canonical"),
              X = X, group = g, case_weights = wr$case,
              prior = .normalize_prior(prior, lev, counts),
              matrices = list(E = E, E_used = E, H = H, T = E + H,
                              pooled_covariance = Sp, raw_pooled_covariance = Sp,
                              df_within = dfw),
              means = list(overall = overall, groups = centers),
              canonical = list(dimensions = dims, coefficients = ge$coefficients,
                               coefficients_pooled = ge$coefficients * sqrt(diag(Sp)),
                               coefficients_total = ge$coefficients * apply(X, 2, stats::sd),
                               structures = structures, scores = scores, centroids = centroids),
              diagnostics = list(rank_E = .matrix_rank(E), condition_E = .condition_number(E)),
              regularization = NULL, audit = audit, backend_model = NULL, preprocessing = NULL,
              algorithm_version = "resistant-cda-0.1")
  class(out) <- "cda_fit"
  out
}

#' @export
print.cda_fit <- function(x, ...) {
  cat("canonDiscrim canonical discriminant fit\n")
  cat("Method:", x$data_info$method_used, " | n =", x$data_info$n,
      " p =", x$data_info$p, " groups =", x$data_info$groups, "\n")
  print(x$canonical$dimensions, row.names = FALSE)
  invisible(x)
}

#' @export
summary.cda_fit <- function(object, style = c("standard", "sas"), ...) {
  style <- match.arg(style)
  if (style == "sas") {
    out <- list(
      style = "sas", call = object$call, data_info = object$data_info,
      dimensions = object$canonical$dimensions,
      raw_coefficients = object$canonical$coefficients,
      pooled_standardized_coefficients = object$canonical$coefficients_pooled,
      total_standardized_coefficients = object$canonical$coefficients_total,
      total_structure = object$canonical$structures$total,
      pooled_structure = object$canonical$structures$pooled,
      between_structure = object$canonical$structures$between,
      centroids = object$canonical$centroids,
      mahalanobis_distances = as.matrix(cda_distances(object)),
      audit = object$audit
    )
  } else {
    out <- list(style = "standard", call = object$call, data_info = object$data_info,
                dimensions = object$canonical$dimensions,
                centroids = object$canonical$centroids,
                diagnostics = cda_diagnose(object), audit = object$audit)
  }
  class(out) <- "summary.cda_fit"
  out
}

#' @export
print.summary.cda_fit <- function(x, ...) {
  if (identical(x$style, "sas")) {
    cat("Canonical Discriminant Analysis - CANDISC-oriented summary\n\n")
    cat("Canonical roots and correlations:\n")
    print(x$dimensions, row.names = FALSE)
    cat("\nRaw canonical coefficients:\n"); print(x$raw_coefficients)
    cat("\nPooled within-class standardized coefficients:\n"); print(x$pooled_standardized_coefficients)
    cat("\nTotal standardized coefficients:\n"); print(x$total_standardized_coefficients)
    cat("\nTotal canonical structure:\n"); print(x$total_structure)
    cat("\nPooled within-class canonical structure:\n"); print(x$pooled_structure)
    cat("\nBetween-group canonical structure:\n"); print(x$between_structure)
    cat("\nCanonical group centroids:\n"); print(x$centroids)
    cat("\nMahalanobis distances among group centroids:\n"); print(x$mahalanobis_distances)
  } else {
    cat("Summary of canonDiscrim fit\n\n")
    print(x$dimensions, row.names = FALSE)
    cat("\nGroup centroids:\n")
    print(x$centroids)
    cat("\nDiagnostics:\n")
    print(x$diagnostics)
  }
  invisible(x)
}

#' @export
coef.cda_fit <- function(object, type = c("raw", "pooled", "total"), ...) {
  type <- match.arg(type)
  switch(type,
         raw = object$canonical$coefficients,
         pooled = object$canonical$coefficients_pooled,
         total = object$canonical$coefficients_total)
}

#' Extract canonical dimensions
#' @param fit A `cda_fit` object.
#' @return A data frame of canonical roots and derived quantities.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' d <- cda_dimensions(fit)
#' print(d)
#'
#' # Eigenvalues and canonical correlations
#' d[, c("eigenvalue", "canonical_correlation", "proportion")]
#'
#' # Cumulative discrimination
#' sum(d$proportion)
cda_dimensions <- function(fit) {
  stopifnot(inherits(fit, "cda_fit")); fit$canonical$dimensions
}

#' @rdname cda_dimensions
#' @export
cda_eigen <- function(fit) cda_dimensions(fit)

#' Extract canonical scores
#' @param fit A `cda_fit` object.
#' @param include_group Include the grouping factor.
#' @return A data frame.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' s <- cda_scores(fit)
#' head(s)
#'
#' # Scores by group
#' aggregate(s, list(Group = fit$group), mean)
#'
#' # Dimensions of the score matrix
#' dim(s)
cda_scores <- function(fit, include_group = TRUE) {
  stopifnot(inherits(fit, "cda_fit"))
  out <- as.data.frame(fit$canonical$scores)
  if (include_group) out$.group <- fit$group
  out
}

#' Extract canonical centroids
#' @param fit A `cda_fit` object.
#' @return A data frame of group centroids.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' cda_centroids(fit)
#'
#' # Centroids in the first canonical dimension
#' cda_centroids(fit)[, 1, drop = FALSE]
#'
#' # Verify: centroids equal group means of scores
#' s <- cda_scores(fit)
#' s_num <- s[, grep("^Can", names(s)), drop = FALSE]
#' do.call(rbind, lapply(levels(fit$group), function(g)
#'   colMeans(s_num[fit$group == g, , drop = FALSE])))
cda_centroids <- function(fit) {
  stopifnot(inherits(fit, "cda_fit"))
  data.frame(group = rownames(fit$canonical$centroids), fit$canonical$centroids,
             row.names = NULL, check.names = FALSE)
}

#' Extract canonical structure correlations
#' @param fit A `cda_fit` object.
#' @param type One of `"total"`, `"pooled"`, or `"between"`.
#' @return A matrix.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' cda_structure(fit)
#'
#' # Structure correlations for the first dimension
#' str1 <- cda_structure(fit)[, 1]
#' sort(abs(str1), decreasing = TRUE)
#'
#' # Variables with highest absolute structure
#' which.max(abs(str1))
cda_structure <- function(fit, type = c("total", "pooled", "between")) {
  stopifnot(inherits(fit, "cda_fit")); type <- match.arg(type)
  fit$canonical$structures[[type]]
}

#' Extract SSCP and covariance matrices
#' @param fit A `cda_fit` object.
#' @return A named list.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' M <- cda_matrices(fit)
#' names(M)
#'
#' # Total SSCP equals between plus within
#' all.equal(M$T, M$E + M$H, check.attributes = FALSE)
#'
#' # Within-group matrix dimensions
#' dim(M$E)
cda_matrices <- function(fit) { stopifnot(inherits(fit, "cda_fit")); fit$matrices }

#' Add canonical scores to the analysis data
#' @param fit A `cda_fit` object.
#' @return A data frame containing predictors, group, and canonical coordinates.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' aug <- augment_cda(fit)
#' head(aug)
#'
#' # Augmented data includes scores and group
#' names(aug)
#'
#' # Number of augmented rows equals original
#' nrow(aug) == nrow(iris)
augment_cda <- function(fit) {
  stopifnot(inherits(fit, "cda_fit"))
  data.frame(as.data.frame(fit$X), .group = fit$group, as.data.frame(fit$canonical$scores), check.names = FALSE)
}
