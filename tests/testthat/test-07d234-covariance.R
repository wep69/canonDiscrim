.cov_fixture07 <- function(nm) {
  d<-utils::read.csv(system.file("metadata","phase07","07D234",nm,package="canonDiscrim",mustWork=TRUE))
  list(d=d,Y=as.matrix(d[c("y","v")]),X=cbind(intercept=1,treatment=d$treatment,time=d$time),L=c(intercept=0,treatment=1,time=0))
}
test_that("nonseparable covariance components reconstruct the marginal covariance", {
  z<-.cov_fixture07("nonseparable_data.csv"); K<-outer(z$d$unit,z$d$unit,"==")*1
  f<-cda_agri_covariance(z$Y,z$X,z$L,list(intercept=K,slope=K*outer(z$d$time,z$d$time)),maxit=1000)
  G<-f$fit$components; V<-kronecker(G$residual,diag(nrow(z$Y)))+kronecker(G$intercept,K)+kronecker(G$slope,K*outer(z$d$time,z$d$time))
  expect_equal(unname(f$fit$covariance),unname(V),tolerance=1e-7)
  expect_true(all(vapply(G,function(g)min(eigen(g,symmetric=TRUE)$values)>0,logical(1))))
  D<-kronecker(diag(2),z$X); C<-solve(crossprod(D,solve(V,D))); b<-C%*%crossprod(D,solve(V,as.vector(z$Y)))
  expect_equal(as.vector(f$fit$coef),as.vector(b),tolerance=1e-7)
  expect_equal(unname(f$fit$cov_coef),unname(C),tolerance=1e-7)
  c<-cda_agri_covariance_cda(f); expect_identical(c$complex_design$route,"nonseparable_descriptive")
  expect_true(all(grepl("not Wald",cda_importance(c,"drc")$estimand,fixed=TRUE)))
})
test_that("confounded and invalid kernels are rejected", {
  z<-.cov_fixture07("nonseparable_data.csv"); K<-outer(z$d$unit,z$d$unit,"==")*1
  expect_error(cda_agri_covariance(z$Y,z$X,z$L,list(a=K,b=K)),"confounded")
  expect_error(cda_agri_covariance(z$Y,z$X,z$L,list(a=-K)),"positive semidefinite")
  expect_error(cda_agri_covariance(z$Y,z$X,z$L,list(residual=K)),"reserved")
  z$Y[1,1]<-NA_real_; expect_error(cda_agri_covariance(z$Y,z$X,z$L),"Complete numeric")
})
test_that("temporal covariance preserves observed irregular occasions", {
  z<-.cov_fixture07("irregular_temporal_data.csv")
  f<-cda_agri_temporal(z$Y,z$X,z$L,z$d$unit,z$d$time,FALSE,maxit=1000)
  expect_equal(f$fit$n,nrow(z$d)); expect_true(f$fit$range>=f$temporal$bounds[1]&&f$fit$range<=f$temporal$bounds[2])
  K<-exp(-f$temporal$distance/f$fit$range)*f$temporal$same
  expect_equal(diag(K),rep(1,nrow(z$d)));expect_true(all(K[!f$temporal$same]==0))
  expect_equal(unname(f$fit$covariance),unname(kronecker(f$fit$components$residual,diag(nrow(z$d)))+kronecker(f$fit$components$temporal,K)),tolerance=1e-7)
  t<-z$d$time;t[2]<-t[1];expect_error(cda_agri_temporal(z$Y,z$X,z$L,z$d$unit,t,FALSE),"unique")
})
test_that("null parametric simulation retains its failure accounting and RNG", {
  z<-.cov_fixture07("nonseparable_data.csv");f<-cda_agri_covariance(z$Y,z$X,z$L,maxit=1000,starts=1)
  set.seed(123);before<-.Random.seed;a<-cda_agri_covariance_test(f,B=3,seed=11)
  expect_identical(.Random.seed,before);expect_equal(nrow(a$ledger),3);expect_true(a$p_bounds[1]<=a$p_bounds[2]);expect_equal(a$null_fit$q,ncol(z$X)-1)
  if(all(a$ledger$valid)) expect_equal(a$p_value,(1+sum(a$ledger$value>=a$observed))/4) else expect_true(is.na(a$p_value))
})
test_that("whole-block bootstrap preserves the complex-design estimand", {
  d<-utils::read.csv(system.file("metadata","phase07","07D234","complex_splitplot_data.csv",package="canonDiscrim",mustWork=TRUE))
  s<-cda_agri_splitplot(d,c("y","v","w"),"A","B","unit","block")
  expect_error(cda_agri_bootstrap(s,"A",B=3),"population-of-blocks")
  b<-cda_agri_bootstrap(s,"A",B=19,seed=3,resample_blocks=TRUE)
  expect_equal(nrow(b$replicate_log),19);expect_equal(length(b$fits),19)
  for(i in b$plan$index) expect_equal(length(i),length(s$profiles$ids))
  a<-cda_agri_bootstrap_importance(b,methods=c("drc","loss"),min_valid=3,min_tail=1,level=.8)
  expect_true(all(a$intervals$R_valid<=19));expect_equal(a$importance$requested_R,19)
  expect_error(cda_agri_bootstrap_importance(b,methods="singh"),"Centroid-only")
  expect_error(cda_bootstrap_centroids(b),"one-way")
  expect_identical(cda_bootstrap_align(b)$schema_version,"07D.4")
})
test_that("full-model GLS and mixed parametric routes return term refits", {
  z<-.cov_fixture07("nonseparable_data.csv");K<-outer(z$d$unit,z$d$unit,"==")*1
  g<-cda_agri_gls(z$Y,z$X,z$L,diag(nrow(z$Y))+.5*K)
  m<-cda_agri_mixed(z$Y,z$X,z$L,z$d$unit,variance_ratio=.5)
  for(f in list(g,m)) {
    b<-cda_agri_bootstrap(f,B=3,seed=11);expect_equal(b$requested_R,3);expect_true(all(vapply(b$fits,function(x)is.null(x)||inherits(x,"cda_term_fit"),logical(1))))
  }
})
