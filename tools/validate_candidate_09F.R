# Executed by run_validation_09F.py from a disposable source copy.
args <- commandArgs(TRUE)
stopifnot(length(args)==2L)
mode <- args[1L]; out <- args[2L]
expected <- unname(read.dcf('DESCRIPTION',fields='Version')[1,1])
if (mode=='preflight') {
  stopifnot(getRversion()>='4.2.0')
  desc <- read.dcf('DESCRIPTION')[1,]
  deps <- function(field) trimws(sub(' *\\(.*$','',strsplit(desc[[field]],',',fixed=TRUE)[[1]]))
  packages <- unique(c(deps('Imports'),deps('Suggests'),'roxygen2','emmeans'))
  installed <- vapply(packages,requireNamespace,logical(1),quietly=TRUE)
  versions <- vapply(packages,function(p) if(requireNamespace(p,quietly=TRUE)) as.character(packageVersion(p)) else NA_character_,character(1))
  write.csv(data.frame(package=packages,installed=installed,version=versions,required=packages %in% c(deps('Imports'),'testthat')),file.path(out,'dependencies.csv'),row.names=FALSE)
  writeLines(c(capture.output(sessionInfo()),capture.output(Sys.which(c('make','gcc','pandoc','pdflatex')))),file.path(out,'session_preflight.txt'))
  stopifnot(all(installed[packages %in% c(deps('Imports'),'testthat')]),packageVersion('testthat')>='3.0.0')
  for(f in c(list.files('R','[.]R$',full.names=TRUE),list.files('tests','[.]R$',recursive=TRUE,full.names=TRUE),list.files('tools','[.]R$',full.names=TRUE))) parse(file=f)
  for(f in list.files('man','[.]Rd$',full.names=TRUE)) tools::parse_Rd(f)
} else {
  library(canonDiscrim)
  stopifnot(as.character(packageVersion('canonDiscrim'))==expected,
            normalizePath(find.package('canonDiscrim'))==normalizePath(file.path(Sys.getenv('R_LIBS_USER'),'canonDiscrim')))
  if(mode=='tests') {
    testthat::test_dir('tests/testthat',reporter='stop',stop_on_failure=TRUE,load_package='installed',package='canonDiscrim')
  } else if(mode=='contracts') {
    testthat::test_file('tools/pending_scientific_contracts.R',reporter='stop')
  } else if(mode=='identity') {
    stopifnot(length(getNamespaceExports('canonDiscrim'))>=104L)
    writeLines(capture.output(sessionInfo()),file.path(out,'session_installed.txt'))
  } else stop('Unknown mode')
}
cat('STAGE_COMPLETED\n')
