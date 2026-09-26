#' Rank or select variables for discriminant workflows
#'
#' @description
#' Provides interpretation-oriented structure ranking, shrinkage CAT-score ranking,
#' greedy forward selection on Wilks' lambda, and bootstrap-stability ranking.
#' Selection for predictive use must be repeated inside resampling; this function
#' does not convert a full-data ranking into unbiased predictive evidence.
#'
#' @param fit A `cda_fit` object.
#' @param method `"structure"`, `"cat"`, `"stepwise"`, or `"stability"`.
#' @param top Optional number of top-ranked variables to retain.
#' @param level Entry level for the Wilks' lambda criterion of stepwise selection.
#' @param stability Optional `cda_stability` object.
#' @param R Bootstrap replicates when stability ranking is requested.
#' @param seed Reproducibility seed.
#' @param ... Additional backend arguments.
#' @return A `cda_selection` object.
#' @export
#' @examples
#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'            data = iris)
#' cda_select(fit, method = "structure")
#'
#' # Greedy forward selection on Wilks' lambda
#' cda_select(fit, method = "stepwise")
#'
#' # Every method ranks Petal.Length first for iris
#' s1 <- cda_select(fit, method = "structure")
#' s2 <- cda_select(fit, method = "stepwise")
#' s1$variable[1] == s2$variable[1]
cda_select <- function(fit, method = c("structure", "cat", "stepwise", "stability"),
                       top = NULL, level = 0.20, stability = NULL, R = 499,
                       seed = 1234, ...) {
  stopifnot(inherits(fit, "cda_fit")); method <- match.arg(method)
  vars <- colnames(fit$X)
  ranking <- switch(method,
    structure = {
      S <- cda_structure(fit, "pooled")
      score <- rowSums(S^2, na.rm = TRUE)
      data.frame(variable = rownames(S), score = score, criterion = "sum_squared_pooled_structure")
    },
    cat = {
      .stop_if_missing_pkg("sda", "CAT-score feature ranking")
      ## sda::sda.ranking() writes its progress with cat() to stdout, not
      ## through message(), so message = FALSE and warning = FALSE do not
      ## suppress it. The sink has a level guard, because a nested sink
      ## already closed inside the call would otherwise make the on.exit
      ## cleanup warn "no sink to remove".
      rr <- .com_silencioso(
        do.call(sda::sda.ranking, c(list(Xtrain = fit$X, L = fit$group), list(...))))
      rr <- as.matrix(rr)
      if (!"score" %in% colnames(rr)) stop("Could not identify CAT summary scores in sda::sda.ranking() output.", call. = FALSE)
      idx <- if ("idx" %in% colnames(rr)) as.integer(rr[,"idx"]) else seq_len(nrow(rr))
      data.frame(variable = vars[idx], score = as.numeric(rr[,"score"]), criterion = "CAT_score")
    },
    stepwise = {
      ## Greedy forward selection on Wilks' lambda, computed from this
      ## package's own matrices. klaR::greedy.wilks used to back this
      ## branch, but it fails on candidate pools larger than a handful of
      ## variables because it builds an intermediate model by calling
      ## formula() on a character vector longer than one.
      rk <- .wilks_greedy(fit$X, fit$group, level = level)
      rk$criterion <- "wilks_greedy_forward"
      rk
    },
    stability = {
      if (is.null(stability)) stability <- cda_stability(fit, R = R, seed = seed)
      A <- stability$replicates$coefficients
      ref <- fit$canonical$coefficients
      # Root-mean-square coefficient magnitude across aligned bootstrap replicates.
      score <- vapply(seq_len(nrow(ref)), function(j) sqrt(mean(A[, j, ]^2, na.rm = TRUE)), numeric(1))
      data.frame(variable = rownames(ref), score = score, criterion = "bootstrap_rms_coefficient")
    }
  )
  ranking <- ranking[order(ranking$score, decreasing = TRUE, na.last = TRUE), , drop = FALSE]
  ranking$rank <- seq_len(nrow(ranking))
  if (is.null(top)) top <- nrow(ranking)
  selected <- utils::head(ranking$variable, max(1L, min(as.integer(top), nrow(ranking))))
  out <- list(method = method, ranking = ranking, selected = selected,
              note = if (method == "stepwise")
                "Stepwise Wilks selection is provided for SAS-like legacy compatibility and is not the default recommendation."
              else "For predictive modeling, feature selection must occur inside each resampling fold.")
  class(out) <- "cda_selection"
  out
}

#' @export
print.cda_selection <- function(x, ...) {
  cat("Variable ranking/selection\nMethod:", x$method, "\n")
  print(x$ranking, row.names = FALSE)
  cat("\nSelected:", paste(x$selected, collapse = ", "), "\n")
  invisible(x)
}
