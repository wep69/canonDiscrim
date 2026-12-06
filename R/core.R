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
#' @param weights Optional non-negative analytic weights on original input rows.
#' @param frequency Optional non-negative integer replication counts on original input rows. Frequency weights affect the
#'   nominal degrees of freedom and confidence-circle sample sizes.
#' @param n_dims Maximum number of retained discriminant dimensions.
#' @param lambda Fixed convex regularization intensity in [0,1]; NULL uses numerical conditioning with a heuristic floor.
#' @param condition_max Numerical target condition number for automatic regularization; in target-whitened units, not prediction-risk tuning.
#' @param sparse_stop `sparseLDA::sda()` stop parameter when `method="sparse"`.
#' @param sparse_lambda L2 penalty passed to `sparseLDA::sda()`.
#' @param na_action Missing-value policy, `"omit"` or `"fail"`.
#' @param tol Numerical rank tolerance.
#' @param ... Reserved for extensions.
#'
#' @details Weights and frequencies refer to original rows. Frequencies represent
#' independent replication counts, not precision or survey weights. Zero-case-mass
#' rows are removed and recorded. Analytic weights define descriptive mass and do
#' not authorize classical inference. Between-group structure weights group means
#' by group mass. Native ridge and diagonal shrinkage support descriptive case weights. Sparse, resistant and candisc reference
#' routes are not supported in this phase.
#' @return An object of class `cda_fit`.
#' @export
#' @examples
#' # Case cda-01: Classical formula interface
#' f <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,data=iris)
#' summary(f)
#'
#' # Case cda-02: One retained direction in a matrix interface
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' cda_dimensions(t)
#'
#' # Case cda-03: Regularize exact collinearity
#' X <- cbind(iris[,1:4],duplicate=iris$Petal.Length)
#' f <- cda(y=X,group=iris$Species,method="ridge",lambda=.2)
#' cda_regularization(f)
cda <- function(formula = NULL, data = NULL, y = NULL, group = NULL,
                variables = NULL,
                method = c("auto", "classical", "ridge", "shrinkage", "resistant", "sparse"),
                engine = c("native", "candisc"), prior = "sample", weights = NULL,
                frequency = NULL, n_dims = NULL, lambda = NULL,
                sparse_stop = NULL, sparse_lambda = 1e-6,
                na_action = c("omit", "fail"), tol = 1e-10, ..., condition_max = 1e6) {
  method <- match.arg(method)
  engine <- match.arg(engine)
  na_action <- match.arg(na_action)
  .sscp_tol(tol); .validate_n_dims(n_dims)
  if (!is.null(lambda) && (!is.numeric(lambda) || length(lambda)!=1L || !is.finite(lambda) || lambda<0 || lambda>1)) stop("Invalid lambda; use a finite number in [0, 1].", call.=FALSE)
  prep <- if (!is.null(formula)) .prepare_formula_data(formula, data, na_action) else
    .prepare_xy_data(y = y, group = group, variables = variables, data = data, na_action = na_action)
  .validate_weight_vector(weights, prep$original_n)
  .validate_weight_vector(frequency, prep$original_n, TRUE)
  if (!is.null(weights)) weights <- weights[prep$rows]
  if (!is.null(frequency)) frequency <- frequency[prep$rows]
  X <- prep$X; g <- prep$group
  wr <- .resolve_case_weights(nrow(X), weights, frequency)
  positive <- wr$case > 0
  if (any(tapply(wr$case, g, sum) == 0)) stop("Group has zero total case weight.", call. = FALSE)
  omitted_zero <- prep$rows[!positive]
  if (!all(positive)) {
    X <- X[positive, , drop = FALSE]; g <- droplevels(g[positive])
    prep$rows <- prep$rows[positive]
    for (nm in c("case", "analytic", "frequency")) wr[[nm]] <- wr[[nm]][positive]
  }
  wr$rows_zero_mass <- omitted_zero
  wr$n_for_df <- sum(wr$frequency)
  .validate_input(X, g, wr$frequency)
  n <- nrow(X); p <- ncol(X); G <- nlevels(g)
  weighted <- wr$has_analytic_weights || any(wr$frequency != 1)
  if (weighted && (method %in% c("sparse", "resistant") || engine == "candisc"))
    stop("Requested backend does not yet support analytic weights or non-unit frequencies.", call. = FALSE)
  mom <- .group_moments(X, g, wr$case, wr$n_for_df)
  audit <- data.frame(step = character(), decision = character(), reason = character(), severity = character(), stringsAsFactors = FALSE)
  audit <- .audit_add(audit, "input", "accepted", sprintf("n=%d, p=%d, groups=%d", n, p, G))
  if (length(omitted_zero)) audit <- .audit_add(audit, "weights", "zero-mass rows excluded", paste(length(omitted_zero), "rows"))
  rankE <- .matrix_rank(mom$E, tol)
  condE <- .condition_number(mom$E, tol)

  chosen <- method
  if (method == "auto") {
    if (rankE < p || !is.finite(condE) || condE > min(1e8, 1/(10*tol))) {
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
    S <- mom$E / mom$df_within
    reg <- .regularize_cov(S, method = chosen, lambda = lambda,
                           condition_max = condition_max, tol = tol)
    E_used <- reg$S * mom$df_within
    audit <- .audit_add(audit, "regularization", chosen,
                        sprintf("Regularized pooled covariance via %s; lambda=%s", reg$engine, format(reg$lambda, digits = 4)), "warning")
  } else if (rankE < p) {
    stop("Classical CDA is not estimable because the within-group SSCP is rank deficient. Use method='ridge', 'shrinkage', 'sparse', or 'auto'.", call. = FALSE)
  }

  ge <- .generalized_cda(E_used, mom$H, mom$df_within, n_dims = n_dims, tol = tol)
  centered <- sweep(X, 2, mom$overall, "-")
  scores <- centered %*% ge$coefficients
  centroids <- sweep(mom$means, 2, mom$overall, "-") %*% ge$coefficients
  structures <- .compute_structure(X, scores, g, wr$case)
  dims <- .canonical_dimension_table(ge)
  counts <- mom$group_weight
  pri <- .normalize_prior(prior, levels(g), counts)
  raw_coef <- ge$coefficients
  pooled_sd <- sqrt(diag(E_used / mom$df_within))
  total_sd <- sqrt(diag(mom$T) / (wr$n_for_df - 1))
  coef_pooled <- raw_coef * pooled_sd
  coef_total <- raw_coef * total_sd
  out <- list(
    call = match.call(), formula = formula, terms = prep$terms,
    data_info = list(n = n, n_frequency = wr$n_for_df, p = p, groups = G, rows_used = prep$rows,
                     variable_names = colnames(X), group_levels = levels(g),
                     weights = wr, method_requested = method, method_used = chosen,
                     engine = engine, geometry_type = "canonical"),
    X = X, group = g, case_weights = wr$case, prior = pri,
    matrices = list(E = mom$E, E_used = E_used, H = mom$H, T = mom$T,
                    pooled_covariance = E_used / mom$df_within,
                    raw_pooled_covariance = mom$E / mom$df_within,
                    df_within = mom$df_within),
    means = list(overall = mom$overall, groups = mom$means),
    canonical = list(dimensions = dims, spectrum = ge$spectrum, coefficients = raw_coef,
                     coefficients_pooled = coef_pooled,
                     coefficients_total = coef_total,
                     structures = structures, scores = scores,
                     centroids = centroids),
    diagnostics = list(rank_E = rankE, condition_E = condE),
    regularization = reg, audit = audit,
    backend_model = NULL, preprocessing = NULL,
    algorithm_version = "cda-native-0.2D"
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
  out$sscp <- .build_sscp(out, moments = mom)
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
  out$sscp <- .build_sscp(out, moments = mom)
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
  E_estimated <- E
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
  dims <- .canonical_dimension_table(ge)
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
              canonical = list(dimensions = dims, spectrum = ge$spectrum, coefficients = ge$coefficients,
                               coefficients_pooled = ge$coefficients * sqrt(diag(Sp)),
                               coefficients_total = ge$coefficients * apply(X, 2, stats::sd),
                               structures = structures, scores = scores, centroids = centroids),
              diagnostics = list(rank_E = .matrix_rank(E), condition_E = .condition_number(E)),
              regularization = NULL, audit = audit, backend_model = NULL, preprocessing = NULL,
              algorithm_version = "resistant-cda-0.2B")
  class(out) <- "cda_fit"
  out$sscp <- .build_sscp(out, estimated_error = E_estimated)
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
#' @return A data frame of retained roots and derived quantities. In new H/E fits,
#' proportion and cumulative use the full numerical spectrum; proportion_retained
#' and cumulative_retained use only retained roots. Legacy objects retain old semantics.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' m <- lm(cbind(Sepal.Length,Sepal.Width) ~ Species + Petal.Length,data=iris)
#' h <- cda_term(m,"Species",reference=FALSE)
#'
#' # Case cda_dimensions-01: Full one-way canonical spectrum retained
#' cda_dimensions(f)
#'
#' # Case cda_dimensions-02: One retained axis; proportion uses full spectrum
#' cda_dimensions(t)
#'
#' # Case cda_dimensions-03: Conditional multivariate hypothesis
#' cda_dimensions(h)
#'
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' m <- lm(cbind(Sepal.Length,Sepal.Width) ~ Species + Petal.Length,data=iris)
#' h <- cda_term(m,"Species",reference=FALSE)
#'
#' # Case cda_eigen-01: Full one-way canonical spectrum retained
#' cda_eigen(f)
#'
#' # Case cda_eigen-02: One retained axis; proportion uses full spectrum
#' cda_eigen(t)
#'
#' # Case cda_eigen-03: Conditional multivariate hypothesis
#' cda_eigen(h)
cda_dimensions <- function(fit) {
  stopifnot(inherits(fit, c("cda_fit","cda_term_fit"))); if (is.null(fit$canonical$dimensions)) stop("Refit legacy term object.",call.=FALSE); fit$canonical$dimensions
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
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' m <- lm(cbind(Sepal.Length,Sepal.Width) ~ Species + Petal.Length,data=iris)
#' h <- cda_term(m,"Species",reference=FALSE)
#'
#' # Case cda_scores-01: Scores and group labels
#' head(cda_scores(f))
#'
#' # Case cda_scores-02: One-axis numeric scores without labels
#' head(cda_scores(t,include_group=FALSE))
#'
#' # Case cda_scores-03: Scores of a conditional hypothesis
#' head(cda_scores(h))
cda_scores <- function(fit, include_group = TRUE) {
  stopifnot(inherits(fit, c("cda_fit","cda_term_fit")))
  out <- as.data.frame(fit$canonical$scores)
  if (include_group && inherits(fit,"cda_fit")) out$.group <- fit$group
  out
}

#' Extract canonical centroids
#' @param fit A `cda_fit` object.
#' @return A data frame of group centroids.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_centroids-01: Two-dimensional group centroids
#' cda_centroids(f)
#'
#' # Case cda_centroids-02: One-dimensional projection
#' cda_centroids(t)
#'
#' # Case cda_centroids-03: Simulated treatment centroids
#' cda_centroids(a)
cda_centroids <- function(fit) {
  stopifnot(inherits(fit, "cda_fit"))
  data.frame(group = rownames(fit$canonical$centroids), fit$canonical$centroids,
             row.names = NULL, check.names = FALSE)
}

#' Extract canonical structure correlations
#' @param fit A `cda_fit` or native `cda_term_fit` object.
#' @details For term fits total uses global T, pooled uses residual E, and
#' between uses selected H, not raw group means.
#' @param type One of `"total"`, `"pooled"`, or `"between"`.
#' @return A matrix.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' m <- lm(cbind(Sepal.Length,Sepal.Width) ~ Species + Petal.Length,data=iris)
#' h <- cda_term(m,"Species",reference=FALSE)
#'
#' # Case cda_structure-01: Total association
#' cda_structure(f,"total")
#'
#' # Case cda_structure-02: Within-group association in regularized fit
#' cda_structure(r,"pooled")
#'
#' # Case cda_structure-03: Selected hypothesis association
#' cda_structure(h,"between")
cda_structure <- function(fit, type = c("total", "pooled", "between")) {
  type <- match.arg(type)
  if (inherits(fit,"cda_term_fit")) {
    g <- .importance_geometry(fit)
    m <- switch(type,total="total",pooled="within",between="between")
    return(.importance_components(g$mats[[m]],g$A)$correlation)
  }
  stopifnot(inherits(fit,"cda_fit")); fit$canonical$structures[[type]]
}

#' Extract SSCP and covariance matrices
#' @param fit A `cda_fit` object.
#' @return A named list.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' m <- lm(cbind(Sepal.Length,Sepal.Width) ~ Species + Petal.Length,data=iris)
#' h <- cda_term(m,"Species",reference=FALSE)
#'
#' # Case cda_matrices-01: Observed one-way decomposition
#' M <- cda_matrices(f)
#' all.equal(M$T,M$H+M$E)
#'
#' # Case cda_matrices-02: Fitted residual scatter in ridge
#' cda_matrices(r)$E_used
#'
#' # Case cda_matrices-03: Selected effect H, not global model H
#' cda_matrices(h)$H
cda_matrices <- function(fit) { stopifnot(inherits(fit, c("cda_fit","cda_term_fit"))); if (is.null(fit$matrices)) stop("Refit legacy term object.",call.=FALSE); fit$matrices }

#' Add canonical scores to the analysis data
#' @param fit A `cda_fit` object.
#' @return A data frame containing predictors, group, and canonical coordinates.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' t <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case augment_cda-01: Attach all retained canonical coordinates
#' head(augment_cda(f))
#'
#' # Case augment_cda-02: Attach only the retained first axis
#' names(augment_cda(t))
#'
#' # Case augment_cda-03: Simulated treatment observations with coordinates
#' head(augment_cda(a))
augment_cda <- function(fit) {
  stopifnot(inherits(fit, "cda_fit"))
  data.frame(as.data.frame(fit$X), .group = fit$group, as.data.frame(fit$canonical$scores), check.names = FALSE)
}
