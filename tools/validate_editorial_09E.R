# Local validation only. Run from the extracted source directory.
# A disposable copy protects the original man/ and NAMESPACE.
args <- commandArgs(trailingOnly=TRUE)
root <- normalizePath(if(length(args)) args[[1L]] else ".",mustWork=TRUE)
stopifnot(file.exists(file.path(root,"DESCRIPTION")))
required <- c("roxygen2")
if (!all(vapply(required,requireNamespace,logical(1),quietly=TRUE)))
  stop("Install roxygen2 and the package dependencies before the audit.")
public <- read.csv(file.path(root,"inst/metadata/contracts/api_registry.csv"),check.names=FALSE)[["function"]]
scan_rd <- function(dir) {
  fs <- list.files(dir,pattern="\\.Rd$",full.names=TRUE)
  result <- lapply(fs,function(f) {
    obj <- tools::parse_Rd(f)
    s <- readLines(f,warn=FALSE,encoding="UTF-8")
    aliases <- sub("^.*\\\\alias\\{([^}]+)\\}.*$","\\1",grep("\\\\alias\\{",s,value=TRUE))
    cases <- regmatches(s,regexpr("# Case [A-Za-z0-9_.-]+-[0-9]+:",s))
    list(file=basename(f),aliases=aliases,cases=sort(cases))
  })
  list(aliases=sort(unique(unlist(lapply(result,`[[`,"aliases")))),
       cases=sort(unlist(lapply(result,`[[`,"cases"))),records=result)
}
base <- scan_rd(file.path(root,"man"))
stopifnot(all(public %in% base$aliases), length(base$cases)==313L)
copy_parent <- tempfile("canonDiscrim_roxygen_audit_");dir.create(copy_parent)
stopifnot(file.copy(root,copy_parent,recursive=TRUE))
copy <- file.path(copy_parent,basename(root));stopifnot(dir.exists(copy))
# Remove generated manuals in the disposable copy only, so missing tags cannot
# be masked by old .Rd files. Retain internal/non-public topics for inspection.
for (rec in base$records) if (any(rec$aliases %in% public)) unlink(file.path(copy,"man",rec$file))
roxygen2::roxygenise(copy,roclets="rd")
new <- scan_rd(file.path(copy,"man"))
missing <- setdiff(public,new$aliases); changed <- setdiff(base$cases,new$cases)
added <- setdiff(new$cases,base$cases)
cat("Disposable copy:",copy,"\n")
cat("Missing public aliases:",paste(missing,collapse=", "),"\n")
cat("Missing case IDs:",paste(changed,collapse=", "),"\n")
cat("Added case IDs:",paste(added,collapse=", "),"\n")
# Exact case labels are a necessary but not sufficient regeneration check.
stopifnot(!length(missing),!length(changed),!length(added),length(new$cases)==length(base$cases))
cat("Alias and case checks passed. Compare signatures, arguments, values, cross-references, and examples manually before replacing man/.\n")
print(sessionInfo())
