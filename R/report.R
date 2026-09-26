#' Create a reproducible CDA report
#'
#' @description
#' Writes an English R Markdown analysis report containing data dimensions, MANOVA,
#' canonical roots, centroids, diagnostics, confidence-circle grouping, and audit
#' metadata. Rendering is optional and requires `rmarkdown` plus the appropriate
#' document toolchain.
#'
#' @param fit A `cda_fit` object.
#' @param file Output `.Rmd` file.
#' @param output One of `"rmd"`, `"html"`, `"docx"`, or `"pdf"`.
#' @param title Report title.
#' @param render Render immediately when `output != "rmd"`.
#' @param confidence Add chi-square confidence-circle grouping.
#' @param level Confidence level.
#' @return Invisibly, the created source path or rendered document path.
#' @export
#' @examples
#'#' fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width,
#'#'            data = iris)
#'#' \dontrun{
#'#'   report <- cda_report(fit, output = "html")
#'#'   browseURL(report)
#'#' }
#'#'
#'#' # Report file path
#'#' \dontrun{
#'#'   report <- cda_report(fit, output = "html")
#'#'   file.exists(report)
#'#' }
#'#'
#'#' # Report includes MANOVA, diagnostics, and visualization
#'#' \dontrun{
#'#'   cda_report(fit, output = "html")
#'#' }
cda_report <- function(fit, file="canonDiscrim_report.Rmd",
                       output=c("rmd","html","docx","pdf"),
                       title="Canonical Discriminant Analysis Report", render=FALSE,
                       confidence=TRUE, level=0.95) {
  stopifnot(inherits(fit,"cda_fit")); output <- match.arg(output)
  ## The document written here is always R Markdown. Only `render = TRUE`
  ## turns it into html, docx or pdf. Saying so up front is cheaper than
  ## handing back a file called "report.pdf" that is R Markdown source and
  ## fails when opened.
  if (!isTRUE(render) && !identical(output, "rmd")) {
    warning(sprintf("output = '%s' with render = FALSE writes R Markdown source; the file is not %s. Use output = 'rmd' for the source, or render = TRUE to produce %s.", output, output, output), call. = FALSE)
  }
  dir.create(dirname(normalizePath(file,mustWork=FALSE)),recursive=TRUE,showWarnings=FALSE)
  savefile <- paste0(file,".fit.rds"); saveRDS(fit,savefile)
  ## The serialised fit only exists so the Rmd can render itself. When
  ## no render happens, leaving it beside the source is detritus.
  if (!isTRUE(render)) on.exit(unlink(savefile), add = TRUE)
  fmt <- switch(output,html="html_document",docx="word_document",pdf="pdf_document",rmd="html_document")
  txt <- c(
    "---", paste0("title: \"",gsub('"','\\\\"',title),"\""), "output:", paste0("  ",fmt,":"), "    toc: true", "---", "",
    "```{r setup, include=FALSE}", "knitr::opts_chunk$set(echo=TRUE, warning=TRUE, message=FALSE)", "library(canonDiscrim)",
    paste0("fit <- readRDS(\"",basename(savefile),"\")"), "```", "",
    "# Analysis specification", "", "```{r}", "print(fit)", "cda_audit(fit)", "```", "",
    "# MANOVA", "", "```{r}", "cda_manova(fit, test='Pillai')", "```", "",
    "# Canonical dimensions", "", "```{r}", "cda_dimensions(fit)", "cda_test_dimensions(fit, method='bartlett')", "```", "",
    "# Canonical centroids and structures", "", "```{r}", "cda_centroids(fit)", "cda_structure(fit, 'pooled')", "```", "",
    "# Diagnostics", "", "```{r}", "cda_diagnose(fit)", "```", "",
    "# Canonical map", "", "```{r fig.width=7, fig.height=6}",
    if (confidence) paste0("plot(fit, confidence='chi-square', confidence_level=",level,", show_groups=TRUE)") else "plot(fit)", "```", "",
    if (confidence) "# Confidence-circle treatment/grouping" else "", if (confidence) "" else "",
    if (confidence) "```{r}" else "", if (confidence) paste0("cda_confidence_groups(fit, level=",level,")") else "", if (confidence) "```" else "", "",
    "# Interpretation note", "", "Canonical confidence-circle overlap is descriptive. It is not a calibrated multiple-comparison significance test. Use formal pairwise procedures separately when pairwise inferential claims are required.", "",
    "# Reproducibility", "", "```{r}", "sessionInfo()", "```"
  )
  writeLines(txt,file,useBytes=TRUE)
  if (output=="rmd" || !isTRUE(render)) return(invisible(normalizePath(file,mustWork=FALSE)))
  .stop_if_missing_pkg("rmarkdown","report rendering")
  rendered <- rmarkdown::render(file,output_format=fmt,quiet=TRUE)
  invisible(rendered)
}
