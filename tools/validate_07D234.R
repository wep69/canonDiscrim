# Run after installing the candidate. This script is not executed in the build environment.
library(canonDiscrim)
stopifnot(as.character(utils::packageVersion("canonDiscrim"))==Sys.getenv("CANONDISCRIM_EXPECTED_VERSION", unset="0.6.0.9008"))
loc<-system.file("metadata","phase07","07D234",package="canonDiscrim",mustWork=TRUE)
read<-function(n) utils::read.csv(file.path(loc,n),stringsAsFactors=FALSE)
prep<-function(n) {d<-read(n);list(d=d,Y=as.matrix(d[c("y","v")]),X=cbind(intercept=1,treatment=d$treatment,time=d$time),L=c(intercept=0,treatment=1,time=0))}
z<-prep("nonseparable_data.csv"); K<-outer(z$d$unit,z$d$unit,"==")*1
f<-cda_agri_covariance(z$Y,z$X,z$L,list(intercept=K,slope=K*outer(z$d$time,z$d$time)),maxit=1000)
z2<-prep("irregular_temporal_data.csv"); t<-cda_agri_temporal(z2$Y,z2$X,z2$L,z2$d$unit,z2$d$time,FALSE,maxit=1000)
ref<-read("covariance_reference.csv")
# Compare objective first (parameters may differ near a boundary). Numerical
# tolerance is a provisional cross-optimizer diagnostic, not calibration.
for(nm in c("nonseparable","temporal")) {
  a<-if(nm=="nonseparable") f else t; r<-ref[ref$model==nm,]; get<-function(q) r$value[match(q,r$quantity)]
  cat(nm,"objective R/Python:",a$fit$objective,get("objective_standardized"),"\n")
  stopifnot(abs(a$fit$objective-get("objective_standardized"))<.05)
  cat(nm,"Wald R/Python:",a$fit$wald,get("wald"),"\n")
  stopifnot(abs(a$fit$wald-get("wald"))<.1*max(1,get("wald")))
  print(a$fit$starts); print(a$fit$min_scaled_component_eigenvalue); print(a$fit$boundary)
  if(nm=="temporal") print(c(R=a$fit$range,Python=get("range")))
}
# Small smoke runs, not inferentially adequate B. Failure ledger is expected.
a<-cda_agri_covariance_test(f,B=9,seed=73); print(a$ledger);print(a$p_bounds)
b<-cda_agri_bootstrap(f,B=9,seed=74); print(b); print(b$replicate_log)
d<-read("complex_splitplot_data.csv"); s<-cda_agri_splitplot(d,c("y","v","w"),"A","B","unit","block")
b2<-cda_agri_bootstrap(s,"A",B=199,seed=75,resample_blocks=TRUE)
r<-cda_agri_bootstrap_importance(b2,methods=c("drc","loss","shapley")); print(r$intervals); print(table(r$importance$alignment$axes$status))
# NumPy and R RNG differ. Compare qualitative behavior, not per-draw numbers.
utils::write.csv(r$intervals,"R_complex_importance.csv",row.names=FALSE)
print(sessionInfo())
