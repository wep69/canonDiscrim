\name{cda_report_bundle}
\alias{cda_report_bundle}
\title{Export a self-contained audit report and complete summary tables}
\usage{cda_report_bundle(x, directory, methods = c("coefficients", "structure", "drc", "loss"),
  bootstrap = NULL, title = "Canonical discrimination audit", max_rows = 100L)}
\arguments{
\item{x}{Native CDA, agricultural fit, or nested predictive validation object.}
\item{directory}{New output directory with an existing parent. Never overwritten.}
\item{methods}{Contribution families.}
\item{bootstrap}{Optional bootstrap matching the original canonical fit.}
\item{title}{Plain-text report title.}
\item{max_rows}{Maximum rows shown per HTML table.}
}
\value{Invisibly a list of paths, table names and section status ledger.}
\description{Exports HTML without external assets, complete summary CSVs, section status, session information and MD5 checksums.}
\details{Raw data and serialized fits are not exported. Labels and summary results can still be sensitive. Agricultural inference is not automatically run. Import label columns as text in spreadsheet software. Bootstrap coverage is not certified.}
\examples{
f <- cda(y=iris[,1:4],group=iris$Species)
# Case cda_report_bundle-01: Classical DRC report
cda_report_bundle(f,tempfile(),methods="drc")
a <- cda_agri_design(iris,names(iris)[1:4],"Species")
# Case cda_report_bundle-02: Agricultural loss report
cda_report_bundle(a,tempfile(),methods="loss")
v <- cda_nested_validate(iris[,1:4],iris$Species,outer=3,inner=2)
# Case cda_report_bundle-03: Nested validation report
cda_report_bundle(v,tempfile())
}
