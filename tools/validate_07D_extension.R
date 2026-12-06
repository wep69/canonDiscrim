# Independent fixture comparisons. Run after installing version 0.6.0.9005.
library(canonDiscrim)
stopifnot(as.character(utils::packageVersion("canonDiscrim"))==Sys.getenv("CANONDISCRIM_EXPECTED_VERSION", unset="0.6.0.9005"))
loc<-system.file("metadata","phase07","07D_extension",package="canonDiscrim",mustWork=TRUE)
read<-function(n) utils::read.csv(file.path(loc,n),stringsAsFactors=FALSE)
d<-read("synthetic_splitplot.csv"); d3<-read("synthetic_splitsplit.csv"); dm<-read("synthetic_mixed.csv")
fits<-list(split_RCBD=cda_agri_splitplot(d,c("y","v"),"A","B","unit","block"),
           repeated_RCBD=cda_agri_repeated(d,c("y","v"),"A","B","unit","block"),
           split_CRD=cda_agri_splitplot(d,c("y","v"),"A","B","unit"),
           split_split_RCBD=cda_agri_splitsplit(d3,c("y","v"),"A","B","C","unit","subunit","block"))
ref<-read("strata_reference.csv")
check<-function(a,b,tol=1e-8) stopifnot(isTRUE(all.equal(unname(a),unname(b),tolerance=tol,check.attributes=FALSE)))
for(i in seq_len(nrow(ref))) {
  row<-ref[i,]; fit<-fits[[row$design]]; h<-fit$effects[[row$effect]]
  test<-cda_agri_stratum_test(fit,row$effect)
  check(c(h$hdf,h$df,nrow(h$E)),as.numeric(unlist(row[c("hypothesis_df","residual_df","response_dimension")])))
  check(c(test$value,test$F,test$df1,test$df2,test$p_value),as.numeric(unlist(row[c("Pillai","F","df1","df2","p_value")])))
  # Explicit eigenvalues of E^{-1/2} H E^{-1/2} from native CDA, independent criterion construction.
  can<-cda_agri_stratum_cda(fit,row$effect)
  root<-can$canonical$eigenvalues
  check(c(sum(root/(1+root)),exp(-sum(log1p(root))),sum(root),max(root)),as.numeric(unlist(row[c("Pillai","Wilks","HL","Roy")])))
  cat("PASS",row$design,row$effect,"\n")
}
Y<-as.matrix(dm[c("y","v")]); X<-as.matrix(dm[c("intercept","treatment","covariate")]); L<-c(intercept=0,treatment=1,covariate=0)
m<-cda_agri_mixed(Y,X,L,dm$cluster)
check(m$variance_components$ratio,1.3614115258843091,1e-5)
V<-diag(nrow(dm))+.8*outer(dm$cluster,dm$cluster,"==")
g<-cda_agri_gls(Y,X,L,V); known<-cda_agri_mixed(Y,X,L,dm$cluster,.8)
check(g$effects$contrast$H,known$effects$contrast$H);check(g$effects$contrast$E,known$effects$contrast$E)
check(cda_agri_stratum_test(g,"contrast")$value,cda_agri_stratum_test(known,"contrast")$value)
cat("PASS REML and known GLS fixture\n"); print(sessionInfo())
