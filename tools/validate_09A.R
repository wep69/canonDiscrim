# Run after installing this exact source archive. Optional adapters are reported,
# not silently counted as passed. Numerical assertions are separate from timings.
library(canonDiscrim)
args <- commandArgs(trailingOnly=TRUE); output <- if(length(args)) args[1] else "benchmark_R.csv"
rows <- list(); record <- function(scenario,comparison,expr,optional=NULL) {
  start <- proc.time()[3]; error <- ""; delta <- NA_real_
  if(!is.null(optional)&&!requireNamespace(optional,quietly=TRUE)) {status <- "not_installed"; error <- optional} else {
    z <- tryCatch(force(expr),error=function(e)e)
    if(inherits(z,"error")) {status <- "failed"; error <- conditionMessage(z)} else {delta <- as.numeric(z); status <- if(length(delta)==1L&&is.finite(delta)&&delta<1e-6) "passed" else "failed"}
  }
  rows[[length(rows)+1L]] <<- data.frame(scenario,comparison,status,delta=if(length(delta)==1L) delta else NA_real_,seconds=unname(proc.time()[3]-start),error)
}
crit <- function(H,E) { r <- eigen(solve(E,H),only.values=TRUE)$values; r <- pmax(Re(r),0); c(Pillai=sum(r/(1+r)),Wilks=prod(1/(1+r)),`Hotelling-Lawley`=sum(r),Roy=max(r)) }
set.seed(20261205); cases <- list(iris=iris)
for(k in c(2,3,4)) {n <- c(20,25,30,35)[seq_len(k)]; g <- factor(rep(seq_len(k),n)); Z <- matrix(rnorm(sum(n)*4),ncol=4); Z <- sweep(Z,1,as.integer(g),"+"); colnames(Z)<-paste0("x",1:4); cases[[paste0("unbalanced_",k)]]<-data.frame(Z,Species=g)}
for(nm in names(cases)) {
 d<-cases[[nm]]; X<-as.matrix(d[,1:4]); g<-d$Species; f<-cda(y=X,group=g,method="classical"); ss<-cda_sscp(f)$observed; model<-stats::manova(X~g)
 vals<-crit(ss$H,ss$E)
 record(nm,"stats::summary.manova",max(abs(vals-vapply(names(vals),function(k) summary(model,test=k)$stats[1,2],numeric(1)))))
 record(nm,"MASS::lda standardized coefficient subspace",{a<-f$canonical$coefficients; b<-MASS::lda(X,g)$scaling; U<-qr.Q(qr(a)); V<-qr.Q(qr(b)); max(abs(tcrossprod(U)-tcrossprod(V)))},"MASS")
 record(nm,"candisc squared canonical correlations",{m<-stats::lm(X~g); r<-candisc::candisc(m,term="g"); max(abs(sort(r$canrsq,decreasing=TRUE)[seq_len(nrow(cda_dimensions(f)))]-cda_dimensions(f)$squared_correlation))},"candisc")
 record(nm,"biotools absolute Singh fractions",{s<-cda_singh(f); b<-biotools::singh(f$means$groups,ss$E/ss$nominal_df_within); max(abs(s$absolute_fraction-as.numeric(b[2,s$variable])))},"biotools")
 record(nm,"DRC conservation and magnitude bound",{a<-cda_drc(f); p<-subset(a,method_id=="parallel_drc"&metric_id=="total"); t<-subset(a,method_id=="total_drc"&metric_id=="total"); max(abs(tapply(p$estimate,p$dimension,sum)-1),pmax(0,abs(p$estimate)-t$estimate))})
 record(nm,"Shapley efficiency and commonality allocation",{s<-cda_shapley(f); co<-cda_commonality(f); max(abs(sum(s$estimate)-s$full_value[1]),abs(co$variables$allocated-s$estimate))})
}
result<-do.call(rbind,rows); utils::write.csv(result,output,row.names=FALSE); print(result); print(sessionInfo()); if(any(result$status=="failed")) stop("Benchmark failure; inspect CSV.")
