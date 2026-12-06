.align_vector_sign <- function(reference, candidate) {
  if (sum(reference*candidate,na.rm=TRUE) < 0) -candidate else candidate
}

#' Compare canonDiscrim output with exported SAS PROC CANDISC results
#'
#' @description
#' Provides sign-aware numerical comparison against SAS CSV exports. Because SAS
#' `OUT=` and `OUTSTAT=` layouts vary with options and releases, the function
#' detects canonical score columns (`Can1`, `Can2`, ...) and compares them when an
#' observation-level `OUT=` export is supplied. It also returns imported OUTSTAT
#' content for explicit audit rather than guessing undocumented row semantics.
#'
#' @param fit A `cda_fit` object.
#' @param sas_out Path to CSV exported from SAS `OUT=`.
#' @param sas_outstat Optional CSV exported from SAS `OUTSTAT=`.
#' @param tolerance Maximum absolute difference for a PASS result.
#' @return A `cda_sas_comparison` object.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#'
#' # Case compare_sas_candisc-01: No imported file; manual mapping status
#' compare_sas_candisc(f)$comparison
#'
#' # Case compare_sas_candisc-02: Synthetic same-score CSV; not external SAS output
#' p <- tempfile(fileext=".csv")
#' write.csv(cda_scores(f,include_group=FALSE),p,row.names=FALSE)
#' compare_sas_candisc(f,sas_out=p)$comparison
#'
#' # Case compare_sas_candisc-03: Synthetic sign reversal; test sign alignment
#' q <- tempfile(fileext=".csv")
#' write.csv(-cda_scores(f,include_group=FALSE),q,row.names=FALSE)
#' compare_sas_candisc(f,sas_out=q,tolerance=1e-5)$comparison
compare_sas_candisc <- function(fit, sas_out=NULL, sas_outstat=NULL, tolerance=1e-6) {
  stopifnot(inherits(fit,"cda_fit"))
  results <- data.frame(quantity=character(),dimension=character(),max_abs_difference=numeric(),status=character())
  imported <- list()
  if (!is.null(sas_out)) {
    so <- utils::read.csv(sas_out,check.names=FALSE); imported$out <- so
    can <- grep("^Can[0-9]+$",names(so),value=TRUE,ignore.case=TRUE)
    k <- min(length(can),ncol(fit$canonical$scores),nrow(so)==nrow(fit$canonical$scores) * ncol(fit$canonical$scores))
    if (length(can) && nrow(so)==nrow(fit$canonical$scores)) {
      k <- min(length(can),ncol(fit$canonical$scores))
      for (j in seq_len(k)) {
        r <- fit$canonical$scores[,j]; s <- as.numeric(so[[can[j]]]); s <- .align_vector_sign(r,s)
        dif <- max(abs(r-s),na.rm=TRUE)
        results <- rbind(results,data.frame(quantity="canonical_scores",dimension=paste0("Can",j),
                                             max_abs_difference=dif,status=if(dif<=tolerance)"PASS" else "REVIEW"))
      }
    }
  }
  if (!is.null(sas_outstat)) imported$outstat <- utils::read.csv(sas_outstat,check.names=FALSE)
  if (!nrow(results)) results <- data.frame(quantity="none_detected",dimension=NA_character_,
                                             max_abs_difference=NA_real_,status="MANUAL_MAPPING_REQUIRED")
  out <- list(comparison=results, imported=imported, tolerance=tolerance,
              note="Eigenvector signs are arbitrary. Score comparisons are sign-aligned before numerical differences are computed; tied/near-tied roots require subspace comparison rather than column-wise equality.")
  class(out)<-"cda_sas_comparison"; out
}

#' @export
print.cda_sas_comparison <- function(x,...) {
  cat("SAS PROC CANDISC numerical comparison\n")
  print(x$comparison,row.names=FALSE)
  cat("\n",x$note,"\n",sep="")
  invisible(x)
}
