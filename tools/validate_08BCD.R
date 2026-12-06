library(canonDiscrim)
X <- as.matrix(iris[,1:4]); g <- iris$Species
f <- cda_predictive_fit(X,g,lambda=.2)
Z <- scale(X); M <- rowsum(Z,g)/as.numeric(table(g)); W <- Z-M[as.integer(g),]; S <- crossprod(W)/(nrow(X)-nlevels(g)); S <- .8*S+.2*mean(diag(S))*diag(4)
B <- solve(S,t(M)); L <- sweep(Z%*%B,2,-.5*colSums(t(M)*B)+log(f$prior),"+"); P <- exp(L-apply(L,1,max)); P <- P/rowSums(P)
stopifnot(max(abs(cda_predictive_predict(f,X)$posterior-P))<1e-9)
u <- rep(1:75,each=2); v <- cda_nested_validate(X,g,units=u,outer=3,inner=2,seed=77)
for(k in seq_len(3)) {tr<-which(v$plan$outer!=k); te<-which(v$plan$outer==k); stopifnot(!length(intersect(u[tr],u[te]))); for(h in seq_len(2)) stopifnot(!length(intersect(u[tr][v$plan$inner[[k]]==h],u[tr][v$plan$inner[[k]]!=h]))) }
stopifnot(all(v$summary$n_predicted==150)); print(v$summary); write.csv(v$summary,"R_nested_reference.csv",row.names=FALSE)
if(requireNamespace("shiny",quietly=TRUE)&&requireNamespace("plotly",quietly=TRUE)) stopifnot(inherits(cda_workbench(),"shiny.appobj"))
print(sessionInfo())
