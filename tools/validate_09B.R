# Execute in extracted source directory after installing this exact version.
# Build/render all normal vignette chunks; eval=FALSE examples remain explicit.
stopifnot(dir.exists("vignettes"),requireNamespace("rmarkdown",quietly=TRUE))
stopifnot(as.character(utils::packageVersion("canonDiscrim"))==unname(read.dcf("DESCRIPTION",fields="Version")[1,1]))
out <- file.path(getwd(),"local_vignette_render"); dir.create(out,showWarnings=FALSE)
paths <- list.files("vignettes",pattern="^v[0-9][0-9].*\\.Rmd$",full.names=TRUE)
result <- lapply(paths,function(p) {
  e<-tryCatch({rmarkdown::render(p,output_dir=out,quiet=TRUE,envir=new.env(parent=globalenv())); ""},error=function(e) conditionMessage(e))
  data.frame(vignette=basename(p),status=if(nzchar(e)) "failed" else "rendered_normal_chunks",error=e)
})
ledger<-do.call(rbind,result); utils::write.csv(ledger,file.path(out,"render_ledger.csv"),row.names=FALSE); print(ledger)
# Parse all R code in source chunks, including eval=FALSE, without evaluating them.
for(p in paths) {
  s<-readLines(p,warn=FALSE); starts<-grep("^```\\{r",s)
  for(i in starts) {end<-which(seq_along(s)>i & grepl("^```\\s*$",s))[1]; if(is.na(end)) stop("Unclosed chunk in ",p); if(end>i+1L) parse(text=s[seq.int(i+1L,end-1L)])}
}
print(sessionInfo()); if(any(ledger$status=="failed")) stop("Some vignettes failed; inspect render_ledger.csv")
