# Run after installing source. R RNG is different from NumPy; compare distributions, not draws.
library(canonDiscrim)
stopifnot(as.character(packageVersion("canonDiscrim"))==Sys.getenv("CANONDISCRIM_EXPECTED_VERSION", unset="0.7.0.9001"))
args<-commandArgs(TRUE); N<-if(length(args)) as.integer(args[1]) else 100L
stopifnot(is.finite(N),N>=1L); set.seed(705081)
rows<-list(); k<-0L
for(nb in c(6L,12L)) for(rho in c(0,2)) for(cor in c(.2,.9)) for(delta in c(0,.7)) for(i in seq_len(N)) {
 d<-expand.grid(B=c(-1,1),A=c(-1,1),block=seq_len(nb)); d$unit<-interaction(d$block,d$A,drop=TRUE)
 U<-chol(matrix(c(1,cor,cor,1),2)); e<-matrix(rnorm(nrow(d)*2),nrow(d),2)%*%U; u<-matrix(rnorm(nlevels(d$unit)*2),nlevels(d$unit),2)%*%U*sqrt(rho); Y<-e+u[as.integer(d$unit),]+delta*outer(d$A,c(1,.3));d$y<-Y[,1];d$v<-Y[,2]
 ans<-tryCatch({s<-cda_agri_splitplot(d,c("y","v"),"A","B","unit","block"); cda_agri_stratum_test(s,"A")$p_value},error=function(e)NA_real_)
 k<-k+1L; rows[[k]]<-data.frame(nb,rho,cor,delta,replicate=i,p_value=ans)
}
raw<-do.call(rbind,rows); write.csv(raw,"R_splitplot_calibration.csv",row.names=FALSE)
print(aggregate(p_value~nb+rho+cor+delta,raw,function(v)mean(v<.05),na.action=na.pass)); print(sum(!is.finite(raw$p_value)))
a<-cda_agri_design(iris,names(iris)[1:4],"Species"); print(cda_agri_summary(a,inference="classical")$effects)
for(lam in c(.05,.4,1)) {
 f<-cda_highdim(iris[,1:4],iris$Species,lambda=lam); g<-cda(y=scale(iris[,1:4]),group=iris$Species,method="ridge",lambda=lam)
 stopifnot(isTRUE(all.equal(f$eigenvalues,g$canonical$dimensions$eigenvalue,tolerance=1e-7)))
}
print(sessionInfo())
