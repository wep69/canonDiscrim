# 08E: static, dependency-light audit report; not a refitting procedure.
.report_escape <- function(x) {
  x <- as.character(x); x[is.na(x)] <- "NA"
  x <- gsub("&", "&amp;", x, fixed=TRUE)
  x <- gsub("<", "&lt;", x, fixed=TRUE)
  x <- gsub(">", "&gt;", x, fixed=TRUE)
  x <- gsub('"', "&quot;", x, fixed=TRUE)
  gsub("'", "&#39;", x, fixed=TRUE)
}
.report_table <- function(x, limit) {
  if (!ncol(x)) return("<p>No table columns available.</p>")
  n <- min(nrow(x),limit)
  header <- paste0("<th scope='col'>",.report_escape(names(x)),"</th>",collapse="")
  rows <- vapply(seq_len(n),function(i) paste0("<tr>",paste0("<td>",.report_escape(vapply(x,function(z) as.character(z[i]),character(1))),"</td>",collapse=""),"</tr>"),character(1))
  paste0("<p>", n, " of ",nrow(x)," rows displayed; complete CSV accompanies this table.</p><div class='scroll'><table><thead><tr>",header,"</tr></thead><tbody>",paste(rows,collapse="\n"),"</tbody></table></div>")
}
#' Export a self-contained audit report and complete summary tables
#' @param x Native CDA, agricultural fit, or nested predictive validation object.
#' @param directory New output directory; an existing path is never overwritten.
#' @param methods Contribution families passed to the native importance or agricultural summary engine.
#' @param bootstrap Optional bootstrap from exactly the reference one-way fit.
#' @param title Plain-text report title.
#' @param max_rows Maximum rows displayed per HTML table; CSVs retain all rows.
#' @return Invisibly a list of paths, table names and section status ledger.
#' @details Exports summary tables only, not raw observations, scores, predictions or serialized fit objects. CSV files containing labels should be imported as text in spreadsheet programs. Bootstrap intervals are pointwise, conditional on usable replicates, and not coverage-certified. Agricultural inference is not automatically run. Failed sections are recorded. HTML uses no external assets. No existing directory is modified.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_report_bundle-01: Classical DRC report
#' cda_report_bundle(f,tempfile(),methods="drc")
#' a <- cda_agri_design(iris,names(iris)[1:4],"Species")
#' # Case cda_report_bundle-02: Agricultural loss report
#' cda_report_bundle(a,tempfile(),methods="loss")
#' v <- cda_nested_validate(iris[,1:4],iris$Species,outer=3,inner=2)
#' # Case cda_report_bundle-03: Nested validation report
#' cda_report_bundle(v,tempfile())
cda_report_bundle <- function(x,directory,methods=c("coefficients","structure","drc","loss"),bootstrap=NULL,title="Canonical discrimination audit",max_rows=100L) {
  if(!is.character(directory)||length(directory)!=1L||is.na(directory)||!nzchar(directory)||file.exists(directory)) stop("Choose a new output directory.",call.=FALSE)
  if(!is.character(title)||length(title)!=1L||is.na(title)) stop("Use a single report title.",call.=FALSE)
  if(!is.numeric(max_rows)||length(max_rows)!=1L||!is.finite(max_rows)||max_rows<1||max_rows!=floor(max_rows)) stop("max_rows must be a positive integer.",call.=FALSE)
  route<-if(inherits(x,c("cda_fit","cda_term_fit"))) "canonical" else if(inherits(x,c("cda_agri_fit","cda_agri_strata","cda_agri_covfit"))) "agricultural" else if(inherits(x,"cda_nested_validation")) "predictive" else stop("Unsupported report object.",call.=FALSE)
  if(!is.null(bootstrap)&&(route!="canonical"||!inherits(bootstrap,"cda_bootstrap")||!identical(x,bootstrap$reference))) stop("Bootstrap must match the reference canonical fit.",call.=FALSE)
  parent<-dirname(directory); if(!dir.exists(parent)) stop("Output parent directory must exist.",call.=FALSE)
  stage<-tempfile(".cda-report-",tmpdir=parent); if(!dir.create(stage)) stop("Could not create report staging directory.",call.=FALSE)
  on.exit(unlink(stage,recursive=TRUE),add=TRUE)
  tabs<-list(); ledger<-list()
  section<-function(name,expr) {
    z<-tryCatch(force(expr),error=function(e)e)
    status<-if(inherits(z,"error")) "failed" else if(is.null(z)) "not_available" else if(!is.data.frame(z)) "unsupported_table" else "ok"
    ledger[[length(ledger)+1L]]<<-data.frame(section=name,status=status,reason=if(inherits(z,"error")) conditionMessage(z) else if(status=="unsupported_table") "Expected data frame" else "",stringsAsFactors=FALSE)
    if(status=="ok") tabs[[name]]<<-z
    invisible(z)
  }
  if(route=="canonical") {
    section("dimensions",cda_dimensions(x)); section("matrix_diagnostics",cda_matrix_diagnostics(x)$matrices)
    section("importance",cda_importance(x,methods=methods))
    if(!is.null(bootstrap)) section("bootstrap_intervals",cda_importance(x,methods=methods,bootstrap=bootstrap))
  } else if(route=="agricultural") {
    a<-tryCatch(cda_agri_summary(x,methods=methods,inference="none"),error=function(e)e)
    if(inherits(a,"error")) section("agricultural_summary",stop(conditionMessage(a))) else {
      section("effects",a$effects); section("importance",a$importance)
      # Means object can contain covariance arrays; do not flatten or serialize.
      if(is.data.frame(a$means)) section("adjusted_means",a$means) else if(is.list(a$means)) {
        for(nm in intersect(names(a$means),c("grid","means","table","centroids"))) if(is.data.frame(a$means[[nm]])) section(paste0("adjusted_",nm),a$means[[nm]])
      }
    }
  } else {
    section("performance",x$summary); section("candidate_choices",x$choices); section("inner_results",x$inner_results)
  }
  tabs$section_status<-do.call(rbind,ledger)
  tabs$metadata<-data.frame(field=c("route","package_version","R_version","created_utc","interpretation"),value=c(route,as.character(utils::packageVersion("canonDiscrim")),R.version.string,format(Sys.time(),tz="UTC",usetz=TRUE),"Descriptive canonical measures and predictive performance are distinct. Pointwise bootstrap coverage is not certified. No automatic significance claim."))
  for(nm in names(tabs)) utils::write.csv(tabs[[nm]],file.path(stage,paste0(nm,".csv")),row.names=FALSE,na="",fileEncoding="UTF-8")
  html<-c("<!doctype html><html lang='en'><head><meta charset='utf-8'><meta name='viewport' content='width=device-width,initial-scale=1'>",paste0("<title>",.report_escape(title),"</title>"),"<style>body{font:16px system-ui,sans-serif;max-width:1100px;margin:2rem auto;padding:0 1rem;color:#183045}h1,h2{line-height:1.25}table{border-collapse:collapse;font-size:13px}th,td{padding:7px 10px;border-bottom:1px solid #ccd5de;text-align:left;white-space:nowrap}th{background:#eef2f6}.scroll{overflow:auto}p{line-height:1.5}section{margin:2rem 0}</style></head><body>",paste0("<h1>",.report_escape(title),"</h1>"),"<p>Audit export. Values are not pooled across estimands or error strata. Bootstrap intervals are pointwise and coverage is not certified. Failed sections are retained in the ledger. Complete summary CSVs are supplied alongside the report.</p>")
  for(nm in c("metadata","section_status",setdiff(names(tabs),c("metadata","section_status")))) html<-c(html,paste0("<section><h2>",.report_escape(gsub("_"," ",nm,fixed=TRUE)),"</h2>"),.report_table(tabs[[nm]],max_rows),"</section>")
  writeLines(c(html,"</body></html>"),file.path(stage,"index.html"),useBytes=TRUE)
  writeLines(utils::capture.output(utils::sessionInfo()),file.path(stage,"sessionInfo.txt"),useBytes=TRUE)
  paths<-list.files(stage,full.names=TRUE); sums<-tools::md5sum(paths)
  writeLines(paste(unname(sums),basename(names(sums))),file.path(stage,"MD5SUMS.txt"))
  if(file.exists(directory)||!file.rename(stage,directory)) stop("Could not publish report directory; no existing output overwritten.",call.=FALSE)
  invisible(list(directory=normalizePath(directory),html=normalizePath(file.path(directory,"index.html")),tables=names(tabs),status=tabs$section_status))
}
