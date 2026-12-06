#' Fit a discriminant classifier linked to a CDA workflow
#'
#' @description
#' Fits a predictive discriminant model using an established backend. Classification
#' is kept distinct from descriptive canonical decomposition. Methods include Fisher
#' LDA, QDA, Friedman regularized discriminant analysis, shrinkage discriminant
#' analysis, sparse discriminant analysis, high-dimensional regularized DA, and
#' Gaussian-mixture discriminant analysis.
#'
#' @param fit A `cda_fit` object.
#' @param method Classification method: `"lda"`, `"qda"`, `"rda"`, `"shrinkage"`,
#'   `"sparse"`, `"highdim"`, or `"mixture"`.
#' @param prior `"fit"`, `"sample"`, `"equal"`, or a numeric prior vector. Priors
#'   are used only by backends that support class priors in the requested form.
#' @param ... Additional arguments passed to the selected backend.
#' @return A `cda_classifier` object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_classify-01: Linear classifier with equal class priors
#' if (requireNamespace("MASS",quietly=TRUE)) {
#'   cl <- cda_classify(f,method="lda",prior="equal")
#'   predict(cl,iris[1:3,1:4])
#' }
#'
#' # Case cda_classify-02: Quadratic classifier; class-specific covariance
#' if (requireNamespace("MASS",quietly=TRUE)) {
#'   cl <- cda_classify(f,method="qda",prior="sample")
#'   predict(cl,iris[51:53,1:4],type="posterior")
#' }
#'
#' # Case cda_classify-03: Linear classifier on simulated agronomic responses
#' if (requireNamespace("MASS",quietly=TRUE)) {
#'   cl <- cda_classify(a,method="lda")
#'   predict(cl,d[1:3,-1,drop=FALSE])
#' }
cda_classify <- function(fit,
                         method = c("lda", "qda", "rda", "shrinkage", "sparse", "highdim", "mixture"),
                         prior = c("fit", "sample", "equal"), ...) {
  stopifnot(inherits(fit, "cda_fit"))
  .require_unweighted(fit, "cda_classify")
  method <- match.arg(method)
  dots <- list(...)
  levels_g <- levels(fit$group)
  counts <- as.numeric(table(fit$group)); names(counts) <- levels_g
  if (is.numeric(prior)) {
    pri <- .normalize_prior(prior, levels_g, counts)
  } else {
    prior <- match.arg(prior)
    pri <- if (prior == "fit") fit$prior else .normalize_prior(prior, levels_g, counts)
  }
  X <- fit$X; g <- fit$group
  model <- switch(method,
    lda = {
      .stop_if_missing_pkg("MASS", "LDA classification")
      do.call(MASS::lda, c(list(x = X, grouping = g, prior = pri), dots))
    },
    qda = {
      .stop_if_missing_pkg("MASS", "QDA classification")
      do.call(MASS::qda, c(list(x = X, grouping = g, prior = pri), dots))
    },
    rda = {
      .stop_if_missing_pkg("klaR", "regularized discriminant analysis")
      # klaR::rda uses regularization parameters gamma and lambda and can tune
      # internally by cross-validation when requested. That internal
      # cross-validation draws random folds and the backend takes no seed, so
      # the call is wrapped to leave the caller's random stream intact.
      .com_semente(do.call(klaR::rda,
                            c(list(x = X, grouping = g, prior = pri), dots)))
    },
    shrinkage = {
      .stop_if_missing_pkg("sda", "shrinkage discriminant analysis")
      do.call(sda::sda, c(list(Xtrain = X, L = g), dots))
    },
    sparse = {
      .stop_if_missing_pkg("sparseLDA", "sparse discriminant analysis")
      norm <- sparseLDA::normalize(X)
      Q <- min(nlevels(g) - 1L, ncol(X))
      if (is.null(dots$Q)) dots$Q <- Q
      if (is.null(dots$lambda)) dots$lambda <- 1e-6
      if (is.null(dots$stop)) dots$stop <- -min(ncol(X), max(2L, ceiling(sqrt(ncol(X)))))
      ## sparseLDA::sda() draws random starts and takes no seed.
      sp <- .com_semente(do.call(sparseLDA::sda, c(list(x = norm$Xc, y = g), dots)))
      attr(sp, "canonDiscrim_normalize") <- norm
      sp
    },
    highdim = {
      .stop_if_missing_pkg("sparsediscrim", "high-dimensional discriminant analysis")
      # rda_high_dim is designed for regularized high-dimensional covariance
      # estimation. Additional tuning arguments are forwarded unchanged.
      do.call(sparsediscrim::rda_high_dim, c(list(x = X, y = g, prior = pri), dots))
    },
    mixture = {
      .stop_if_missing_pkg("mclust", "Gaussian-mixture discriminant analysis")
      # In MclustDA, `prior` is a model prior, not a simple class-probability
      # vector. We therefore do not silently forward the class priors above.
      #
      # mclust::MclustDA() resolves mclustBIC through the SEARCH PATH rather
      # than through its own namespace, so calling it with `::` alone fails
      # with "could not find function mclustBIC". The package therefore has
      # to be attached for the duration of the call, and detached again on
      # exit, including on error, so the caller's search path is unchanged.
      tem_mclust <- "package:mclust" %in% search()
      if (!tem_mclust) {
        suppressPackageStartupMessages(attachNamespace("mclust"))
        on.exit(try(detach("package:mclust", character.only = TRUE),
                    silent = TRUE), add = TRUE)
      }
      do.call(mclust::MclustDA, c(list(data = X, class = g), dots))
    }
  )
  out <- list(call = match.call(), method = method, model = model,
              variable_names = colnames(X), levels = levels_g, prior = pri,
              training = list(X = X, group = g), source_fit = fit,
              audit = data.frame(
                step = "classification", decision = method,
                reason = "Predictive discrimination fitted separately from descriptive canonical geometry.",
                severity = "info", stringsAsFactors = FALSE))
  class(out) <- "cda_classifier"
  out
}

#' @export
print.cda_classifier <- function(x, ...) {
  cat("canonDiscrim classifier\n")
  cat("Method:", x$method, " | classes:", paste(x$levels, collapse = ", "), "\n")
  invisible(x)
}

.as_prediction <- function(pred, levels_g) {
  cls <- NULL; post <- NULL
  if (is.factor(pred) || is.character(pred)) cls <- factor(pred, levels = levels_g)
  if (is.list(pred)) {
    cls <- pred$class %||% pred$classification %||% pred$predicted %||% pred$y
    post <- pred$posterior %||% pred$posteriors %||% pred$z
  }
  if (is.matrix(pred) && is.numeric(pred)) {
    post <- pred
    cls <- factor(colnames(post)[max.col(post, ties.method = "first")], levels = levels_g)
  }
  if (!is.null(cls)) cls <- factor(as.character(cls), levels = levels_g)
  if (!is.null(post)) {
    post <- as.matrix(post)
    if (is.null(colnames(post)) && ncol(post) == length(levels_g)) colnames(post) <- levels_g
  }
  list(class = cls, posterior = post, raw = pred)
}

#' Predict from a `cda_classifier`
#'
#' @param object A `cda_classifier` object.
#' @param newdata Data frame or numeric matrix with the training variables.
#' @param type `"class"`, `"posterior"`, or `"all"`.
#' @param ... Passed to the backend prediction method.
#' @return Predicted classes, posterior probabilities, or both.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' clf <- cda_classify(fit, method = "lda")
#'
#' # Predict class for new observations
#' pred <- predict(clf, iris[1:3, 1:4])
#' pred
#'
#' # Posterior probabilities
#' pred2 <- predict(clf, iris[1:3, 1:4], type = "posterior")
#' pred2
#'
#' # Predicted classes match actual
#' table(Truth = iris$Species[1:3], Predicted = pred)
predict.cda_classifier <- function(object, newdata, type = c("class", "posterior", "all"), ...) {
  type <- match.arg(type)
  X <- as.matrix(newdata[, object$variable_names, drop = FALSE])
  storage.mode(X) <- "double"
  m <- object$method
  pred <- switch(m,
    lda = stats::predict(object$model, X, ...),
    qda = stats::predict(object$model, X, ...),
    rda = stats::predict(object$model, X, ...),
    shrinkage = stats::predict(object$model, X, ...),
    sparse = {
      norm <- attr(object$model, "canonDiscrim_normalize")
      Xc <- sparseLDA::normalizetest(X, norm)
      stats::predict(object$model, Xc, ...)
    },
    highdim = stats::predict(object$model, X, type = "prob", ...),
    mixture = stats::predict(object$model, newdata = X, ...)
  )
  ans <- .as_prediction(pred, object$levels)
  if (type == "class") return(ans$class)
  if (type == "posterior") return(ans$posterior)
  ans[c("class", "posterior")]
}

.stratified_folds <- function(g, v = 5L, repeats = 1L, seed = NULL) {
  ## Wrapped so the caller's random stream survives the call.
  .com_semente({
  g <- factor(g); n <- length(g); v <- as.integer(v)
  if (v >= n) {
    return(lapply(seq_len(n), function(i) list("repeat" = 1L, fold = i,
                                               assessment = i,
                                               analysis = setdiff(seq_len(n), i))))
  }
  min_class <- min(table(g))
  if (min_class < 2L) stop("Each class needs at least two observations for resampling.", call. = FALSE)
  v <- max(2L, min(v, as.integer(min_class)))
  out <- vector("list", v * repeats); k <- 0L
  for (r in seq_len(repeats)) {
    fold_id <- integer(n)
    for (lv in levels(g)) {
      idx <- sample(which(g == lv))
      fold_id[idx] <- rep(seq_len(v), length.out = length(idx))
    }
    for (j in seq_len(v)) {
      k <- k + 1L
      out[[k]] <- list("repeat" = r, fold = j, assessment = which(fold_id == j),
                       analysis = which(fold_id != j))
    }
  }
  out
  }, seed = seed)
}

.multiclass_metrics <- function(truth, estimate, posterior = NULL, levels_g = levels(truth), eps = 1e-15) {
  truth <- factor(truth, levels = levels_g); estimate <- factor(estimate, levels = levels_g)
  cm <- table(truth, estimate)
  acc <- sum(diag(cm)) / sum(cm)
  recall <- vapply(seq_along(levels_g), function(i) {
    den <- sum(cm[i, ]); if (den == 0) NA_real_ else cm[i, i] / den
  }, numeric(1))
  precision <- vapply(seq_along(levels_g), function(i) {
    den <- sum(cm[, i]); if (den == 0) NA_real_ else cm[i, i] / den
  }, numeric(1))
  f1 <- 2 * precision * recall / (precision + recall)
  out <- c(accuracy = acc, balanced_accuracy = mean(recall, na.rm = TRUE),
           macro_f1 = mean(f1, na.rm = TRUE))
  if (!is.null(posterior)) {
    P <- as.matrix(posterior)
    if (!all(levels_g %in% colnames(P))) {
      out <- c(out, log_loss = NA_real_, brier = NA_real_)
    } else {
      P <- P[, levels_g, drop = FALSE]
      P <- pmax(pmin(P, 1 - eps), eps)
      ind <- cbind(seq_along(truth), match(truth, levels_g))
      ll <- -mean(log(P[ind]))
      Y <- matrix(0, nrow(P), ncol(P)); Y[ind] <- 1
      br <- mean(rowSums((P - Y)^2))
      out <- c(out, log_loss = ll, brier = br)
    }
  }
  list(metrics = out, confusion = cm)
}

#' Validate a discriminant classifier by stratified resampling
#'
#' @description
#' Performs out-of-sample validation while fitting every classifier inside each
#' training fold. This prevents the most common leakage error in predictive
#' discrimination. For tuning-intensive backends, pass backend controls through
#' `...`; they are executed independently inside each analysis fold.
#'
#' @param fit A `cda_fit` object.
#' @param method Method passed to `cda_classify()`.
#' @param v Number of folds. Set `v = n` for leave-one-out style folds.
#' @param repeats Number of repeated v-fold partitions.
#' @param seed Reproducibility seed.
#' @param prior Classification prior specification.
#' @param parallel Use `future.apply` to evaluate resampling folds in parallel when available.
#' @param ... Additional backend arguments passed through `cda_classify()`.
#' @return A `cda_validation` object with fold and aggregate metrics.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_validate-01: Three-fold LDA without tuning
#' if (requireNamespace("MASS",quietly=TRUE)) cda_validate(f,method="lda",v=3,seed=7)$summary
#'
#' # Case cda_validate-02: Repeated quadratic classification
#' if (requireNamespace("MASS",quietly=TRUE)) cda_validate(f,method="qda",v=3,repeats=2,seed=7)$summary
#'
#' # Case cda_validate-03: Simulated treatments with equal class priors
#' if (requireNamespace("MASS",quietly=TRUE)) cda_validate(a,method="lda",v=3,prior="equal",seed=8)$summary
cda_validate <- function(fit, method = "lda", v = 5L, repeats = 1L,
                         seed = 1234, prior = "fit", parallel = FALSE, ...) {
  stopifnot(inherits(fit, "cda_fit"))
  .require_unweighted(fit, "cda_validate")
  folds <- .stratified_folds(fit$group, v = v, repeats = repeats, seed = seed)
  one_fold <- function(i) {
    f <- folds[[i]]; tr <- f$analysis; te <- f$assessment
    train <- try(cda(y = fit$X[tr, , drop = FALSE], group = droplevels(fit$group[tr]),
                     method = "auto", prior = if (is.numeric(fit$prior)) fit$prior else "sample"),
                 silent = TRUE)
    if (inherits(train, "try-error")) {
      row <- data.frame("repeat" = f[["repeat"]], fold = f$fold, accuracy = NA,
                        balanced_accuracy = NA, macro_f1 = NA, log_loss = NA, brier = NA,
                        error = as.character(train), stringsAsFactors = FALSE)
      return(list(row = row, pred = NULL))
    }
    clf <- try(cda_classify(train, method = method, prior = prior, ...), silent = TRUE)
    if (inherits(clf, "try-error")) {
      row <- data.frame("repeat" = f[["repeat"]], fold = f$fold, accuracy = NA,
                        balanced_accuracy = NA, macro_f1 = NA, log_loss = NA, brier = NA,
                        error = as.character(clf), stringsAsFactors = FALSE)
      return(list(row = row, pred = NULL))
    }
    pr <- try(stats::predict(clf, as.data.frame(fit$X[te, , drop = FALSE]), type = "all"), silent = TRUE)
    if (inherits(pr, "try-error") || is.null(pr$class)) {
      row <- data.frame("repeat" = f[["repeat"]], fold = f$fold, accuracy = NA,
                        balanced_accuracy = NA, macro_f1 = NA, log_loss = NA, brier = NA,
                        error = as.character(pr), stringsAsFactors = FALSE)
      return(list(row = row, pred = NULL))
    }
    met <- .multiclass_metrics(fit$group[te], pr$class, pr$posterior, levels(fit$group))$metrics
    row <- data.frame("repeat" = f[["repeat"]], fold = f$fold,
                      accuracy = unname(met["accuracy"]),
                      balanced_accuracy = unname(met["balanced_accuracy"]),
                      macro_f1 = unname(met["macro_f1"]),
                      log_loss = if ("log_loss" %in% names(met)) unname(met["log_loss"]) else NA_real_,
                      brier = if ("brier" %in% names(met)) unname(met["brier"]) else NA_real_,
                      error = NA_character_, stringsAsFactors = FALSE)
    pred <- data.frame(row = te, truth = fit$group[te], estimate = pr$class,
                       "repeat" = f[["repeat"]], fold = f$fold)
    list(row = row, pred = pred)
  }
  ## The per-fold fitting is the only random part; wrapping it keeps the
  ## caller's random stream intact.
  res <- .com_semente({
    if (isTRUE(parallel) && requireNamespace("future.apply", quietly = TRUE)) {
      future.apply::future_lapply(seq_along(folds), one_fold, future.seed = TRUE)
    } else {
      lapply(seq_along(folds), one_fold)
    }
  }, seed = if (is.null(seed)) NULL else seed + 1L)
  rows <- lapply(res, function(z) z$row)
  preds <- lapply(res, function(z) z$pred)
  fold_metrics <- do.call(rbind, rows)
  ## A fold that fails leaves NA in the metrics, and mean(..., na.rm = TRUE)
  ## then divides by fewer folds. When every fold of a metric fails the
  ## result is NaN, which looks like a number. The failure was already
  ## recorded in the `error` column; saying so out loud is what stops the
  ## NaN from being read as evidence.
  n_falhas <- sum(!is.na(fold_metrics$error))
  if (n_falhas > 0L) {
    aviso <- sprintf("%d of %d folds failed and were dropped from the metric means; the causes are in the 'error' column of $folds. Metrics that are NaN had no successful fold at all.", n_falhas, nrow(fold_metrics))
    warning(aviso, call. = FALSE)
  } else {
    aviso <- ""
  }
  cols <- c("accuracy", "balanced_accuracy", "macro_f1", "log_loss", "brier")
  sm <- data.frame(metric = cols,
                   mean = vapply(cols, function(z) mean(fold_metrics[[z]], na.rm = TRUE), numeric(1)),
                   sd = vapply(cols, function(z) stats::sd(fold_metrics[[z]], na.rm = TRUE), numeric(1)),
                   row.names = NULL)
  out <- list(call = match.call(), method = method, folds = fold_metrics,
              predictions = do.call(rbind, Filter(Negate(is.null), preds)), summary = sm,
              seed = seed, v = v, repeats = repeats, n_failed_folds = n_falhas,
              note = paste(c("All classifier fitting was performed within analysis folds; apparent training accuracy is not reported as validation evidence.",
                             aviso), collapse = " "))
  class(out) <- "cda_validation"
  out
}

#' @export
print.cda_validation <- function(x, ...) {
  cat("Out-of-sample discriminant validation\n")
  cat("Method:", x$method, " | folds:", x$v, " | repeats:", x$repeats, "\n")
  print(x$summary, row.names = FALSE)
  invisible(x)
}
