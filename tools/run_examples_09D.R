# Run from the extracted package root: Rscript tools/run_examples_09D.R [--extended] [--slow]
# Separate R processes for help topics, fresh library, no browser launches.
args <- commandArgs(trailingOnly=TRUE)
if (!all(args %in% c("--extended", "--slow"))) stop("Unknown option.")
if (!file.exists("DESCRIPTION") || !dir.exists("man")) stop("Run from the extracted package root.")
root <- normalizePath(".", winslash="/")
expected <- unname(read.dcf("DESCRIPTION", fields="Version")[1,1])
inv <- read.csv("inst/metadata/phase09/09D/example_inventory.csv", stringsAsFactors=FALSE)
if (!requireNamespace("ggplot2", quietly=TRUE)) stop("Install ggplot2 and its dependencies first.")
lib <- tempfile("canonDiscrim-09D-library-"); dir.create(lib)
.libPaths(c(lib,.libPaths()))
# Keep logs outside the package source and refuse accidental overwriting.
out <- file.path(dirname(root), paste0("canonDiscrim_09D_example_logs_",format(Sys.time(),"%Y%m%d_%H%M%S")))
if (!dir.create(out)) stop("Could not create a new log directory.")
utils::install.packages(root, repos=NULL, type="source", lib=lib)
stopifnot(as.character(utils::packageVersion("canonDiscrim", lib.loc=lib))==expected)
for (f in list.files("R", "[.]R$", full.names=TRUE)) parse(file=f)
for (f in list.files("man", "[.]Rd$", full.names=TRUE)) tools::parse_Rd(f)
# The child uses the actual installed help database, not a second manually written suite.
child <- file.path(out,"run_topic.R")
writeLines(c(
  'a <- commandArgs(trailingOnly=TRUE)',
  '.libPaths(c(a[1], .libPaths()))',
  'library(canonDiscrim,lib.loc=a[1])',
  'stopifnot(as.character(packageVersion("canonDiscrim"))==a[2])',
  'set.seed(2026)',
  'grDevices::pdf(a[5])',
  'tryCatch({',
  '  lines <- utils::example(a[3],package="canonDiscrim",character.only=TRUE,give.lines=TRUE)',
  '  stopifnot(length(lines)>0L)',
  '  utils::example(a[3],package="canonDiscrim",character.only=TRUE,ask=FALSE,echo=TRUE,run.dontrun=a[4]=="slow",run.donttest=a[6]=="extended")',
  '}, finally=grDevices::dev.off())',
  'cat("\\nTOPIC_COMPLETED\\n")'),child)
slow_topics <- c("cda_agri_covariance","cda_agri_covariance_test","cda_agri_covariance_cda","cda_agri_temporal")
exe <- file.path(R.home("bin"),if (.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
results <- vector("list",length(unique(inv$topic)))
for (i in seq_along(results)) {
  topic <- unique(inv$topic)[i]; a <- inv[inv$topic==topic,,drop=FALSE]
  deps <- unique(unlist(strsplit(a$topic_optional_dependencies[nzchar(a$topic_optional_dependencies)],";",fixed=TRUE)))
  missing <- deps[!vapply(deps,requireNamespace,logical(1),quietly=TRUE)]
  slow <- topic %in% slow_topics && "--slow" %in% args
  extended <- "--extended" %in% args
  # For guarded topics, missing optional libraries prevent a false positive.
  eligible <- a$mode %in% c("automatic","conditional_dependency") | (slow & a$mode=="manual") | (extended & a$mode=="extended")
  status <- "not_run"; exitcode <- NA_integer_; start <- Sys.time(); note <- ""
  log <- file.path(out,paste0(topic,".log")); pdf <- file.path(out,paste0(topic,".pdf"))
  if (length(missing)) { status <- "missing_optional_dependency"; note <- paste(missing,collapse=";") }
  else if (!any(eligible)) { status <- "manual_or_extended_only"; note <- "No enabled examples; launch examples are never run automatically." }
  else {
    cmd <- c("--vanilla",shQuote(child),shQuote(lib),shQuote(expected),shQuote(topic),if(slow) "slow" else "default",shQuote(pdf),if(extended) "extended" else "default")
    exitcode <- tryCatch(system2(exe,cmd,stdout=log,stderr=log,timeout=if(slow) 1800L else 300L),error=function(e) {note <<- conditionMessage(e); 1L})
    done <- file.exists(log) && any(grepl("^TOPIC_COMPLETED$",readLines(log,warn=FALSE)))
    status <- if (identical(as.integer(exitcode),0L)&&done) "topic_completed" else if (exitcode==124L) "timeout" else "topic_failed"
    note <- paste(note,"Topic completion is not a per-case scientific test. Inspect warnings, guarded graphics devices and internal failure ledgers.")
  }
  results[[i]] <- data.frame(topic=topic,documented=nrow(a),enabled=sum(eligible),not_enabled=sum(!eligible),status=status,exit_code=exitcode,seconds=as.numeric(difftime(Sys.time(),start,units="secs")),note=note)
  write.csv(do.call(rbind,results[seq_len(i)]),file.path(out,"topic_results.csv"),row.names=FALSE)
  message(topic,": ",status)
}
writeLines(capture.output(sessionInfo()),file.path(out,"sessionInfo.txt"))
cat("Logs:",out,"\n")
if(any(vapply(results,function(x)x$status %in% c("topic_failed","timeout"),logical(1)))) quit(status=1L)
