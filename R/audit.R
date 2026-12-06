#' Audit a canonical discriminant workflow
#'
#' @description
#' Collects routing decisions, diagnostics, capability information, method metadata,
#' and reproducibility information into one auditable object.
#'
#' @param fit A `cda_fit` object.
#' @param diagnostics Recompute diagnostics when `TRUE`.
#' @return A `cda_audit` object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case cda_audit-01: Classical fit with diagnostics
#' cda_audit(f)
#'
#' # Case cda_audit-02: Regularized fit without diagnostic recomputation
#' cda_audit(r,diagnostics=FALSE)$decisions
#'
#' # Case cda_audit-03: Record provenance of simulated agricultural fit
#' cda_audit(a,diagnostics=FALSE)$data_info
cda_audit <- function(fit, diagnostics=TRUE) {
  stopifnot(inherits(fit,"cda_fit"))
  dg <- if (isTRUE(diagnostics)) try(cda_diagnose(fit),silent=TRUE) else NULL
  out <- list(
    package_version=tryCatch(as.character(utils::packageVersion("canonDiscrim")),error=function(e)"source-tree"),
    algorithm_version=fit$algorithm_version,
    call=fit$call,
    method_requested=fit$data_info$method_requested,
    method_used=fit$data_info$method_used,
    geometry_type=fit$data_info$geometry_type,
    data_info=fit$data_info,
    decisions=fit$audit,
    diagnostics=dg,
    capabilities=cda_capabilities(),
    R=R.version.string,
    platform=R.version$platform,
    timestamp=Sys.time())
  class(out)<-"cda_audit"; out
}

#' @export
print.cda_audit <- function(x,...) {
  cat("canonDiscrim audit trail\n")
  cat("Algorithm:",x$algorithm_version," | method:",x$method_used," | geometry:",x$geometry_type,"\n\n")
  print(x$decisions,row.names=FALSE)
  invisible(x)
}
