# Run with Rscript tools/run_local_01C.R [--contracts]
# Requires a working directory at the package source root; no dependency installation.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(file.exists("DESCRIPTION"), dir.exists("tests/testthat"))
if (!requireNamespace("testthat", quietly=TRUE)) stop("Install testthat >= 3.0.0 first.")
if (utils::packageVersion("testthat") < "3.0.0") stop("testthat >= 3.0.0 required.")
if (!requireNamespace("ggplot2", quietly=TRUE)) stop("Install ggplot2 first.")
for (f in c(list.files("R", "[.]R$", full.names=TRUE), list.files("tests", "[.]R$", recursive=TRUE, full.names=TRUE), list.files("tools", "[.]R$", full.names=TRUE))) parse(file=f)
lib <- tempfile("canonDiscrim-01C-library-"); dir.create(lib)
# A fresh library prevents testing an older installed version accidentally.
.libPaths(c(lib,.libPaths()))
utils::install.packages(normalizePath("."), repos=NULL,type="source",lib=lib)
if (!file.exists(file.path(lib,"canonDiscrim","DESCRIPTION"))) stop("Source install failed.")
library(canonDiscrim,lib.loc=lib)
expected_version <- unname(read.dcf("DESCRIPTION", fields="Version")[1L, 1L])
stopifnot(as.character(utils::packageVersion("canonDiscrim")) == expected_version)
print(sessionInfo())
if ("--contracts" %in% args) {
  testthat::test_file("tools/pending_scientific_contracts.R", reporter="stop")
} else {
  testthat::test_dir("tests/testthat", reporter="stop", stop_on_failure=TRUE, load_package="installed", package="canonDiscrim")
}
# Keep temporary library for the lifetime of this process; OS temp cleanup applies.
