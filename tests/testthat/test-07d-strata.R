.strata_fixture07d <- function() {
  set.seed(707); d<-expand.grid(A=letters[1:3],B=1:3,block=1:8)
  d$unit<-interaction(d$block,d$A,drop=TRUE)
  d$y<-as.integer(factor(d$A))+d$B+rnorm(nrow(d))
  d$v<-as.integer(factor(d$A))*d$B+rnorm(nrow(d))
  d
}
.mixed_fixture07d <- function() {
  set.seed(708); cl<-rep(1:16,each=3); X<-cbind(intercept=1,treatment=rep(rep(0:1,each=8),each=3))
  Y<-cbind(y=X[,2]+rnorm(48),v=2*X[,2]+rnorm(48))+matrix(rnorm(32),16,2)[cl,]
  list(Y=Y,X=X,L=c(intercept=0,treatment=1),cl=cl)
}
test_that("split-plot df and SSCP match independent aov strata for each response", {
  d<-.strata_fixture07d(); f<-cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
  expect_equal(f$effects$A$df,14); expect_equal(f$effects$B$df,42)
  expect_equal(vapply(f$effects,`[[`,numeric(1),"hdf"),c(A=2,B=2,`A:B`=4))
  # Single-response sums of squares from aov with whole-plot errors.
  d$B<-factor(d$B); d$block<-factor(d$block)
  a<-summary(stats::aov(y~A*B+Error(block/unit),data=d))
  tabs<-lapply(a,function(z)z[[1L]]); whole<-tabs[[which(vapply(tabs,function(t) any(trimws(rownames(t))=="A"),logical(1)))]]
  sub<-tabs[[which(vapply(tabs,function(t) any(trimws(rownames(t))=="A:B"),logical(1)))]]
  expect_equal(unname(f$effects$A$H[1,1]),unname(whole[which(trimws(rownames(whole))=="A"),"Sum Sq"]),tolerance=1e-8)
  expect_equal(unname(f$effects$A$E[1,1]),unname(whole[which(trimws(rownames(whole))=="Residuals"),"Sum Sq"]),tolerance=1e-8)
  expect_equal(unname(f$effects$B$E[1,1]),unname(sub[which(trimws(rownames(sub))=="Residuals"),"Sum Sq"]),tolerance=1e-8)
})
test_that("profiles reject missing occasions, mixed roles and incomplete blocks", {
  d<-.strata_fixture07d()
  expect_error(cda_agri_splitplot(d[-1,],c("y","v"),"A","B","unit","block"),"complete profile")
  expect_error(cda_agri_repeated(d,c("y","v"),"A","B","block","block"),"overlapping")
  expect_error(cda_agri_splitplot(d[d$unit!=d$unit[1],],c("y","v"),"A","B","unit","block"),"Complete blocks")
})
test_that("repeated measures use independent profiles and expanded responses", {
  d<-.strata_fixture07d(); f<-cda_agri_repeated(d,c("y","v"),"A","B","unit","block")
  expect_equal(f$effects$time$df,14); expect_equal(nrow(f$effects$time$E),4)
  expect_equal(f$effects$time$hdf,1); expect_equal(f$effects[["between:time"]]$hdf,2)
  expect_error(cda_agri_stratum_test(f,"time","randomization",randomized=TRUE),"split-plot")
  z<-cda_agri_stratum_test(f,"time"); expect_true(z$p_value>=0&&z$p_value<=1)
})
test_that("complex CDA uses stratum H/E and blocks ordinary inference", {
  d<-.strata_fixture07d(); s<-cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
  f<-cda_agri_stratum_cda(s,"A"); expect_equal(cda_sscp(f)$observed$E,s$effects$A$E)
  expect_true(is.na(cda_matrix_diagnostics(f)$closure_ok))
  expect_true(nrow(cda_importance(f,"drc"))>0)
  expect_error(cda_agri_test(f),"stratum_test")
  expect_true(inherits(cda_matrix_plot(f),"ggplot"))
})
test_that("known random-intercept ratio equals dense GLS", {
  d<-.mixed_fixture07d(); m<-cda_agri_mixed(d$Y,d$X,d$L,d$cl,.7)
  V<-diag(nrow(d$Y))+.7*outer(d$cl,d$cl,"==")
  g<-cda_agri_gls(d$Y,d$X,d$L,V)
  expect_equal(m$effects$contrast$H,g$effects$contrast$H,tolerance=1e-8)
  expect_equal(m$effects$contrast$E,g$effects$contrast$E,tolerance=1e-8)
  expect_equal(cda_agri_stratum_test(m,"contrast")$p_value,cda_agri_stratum_test(g,"contrast")$p_value,tolerance=1e-8)
  expect_error(cda_agri_gls(d$Y,d$X,d$L,-V),"positive-definite")
})
test_that("REML ratio is nonnegative and requires refitted null bootstrap", {
  d<-.mixed_fixture07d(); m<-cda_agri_mixed(d$Y,d$X,d$L,d$cl)
  expect_true(m$variance_components$ratio>=0)
  expect_error(cda_agri_stratum_test(m,"contrast","gaussian",B=9),"refitted")
  z<-cda_agri_stratum_test(m,"contrast","parametric",B=9,seed=42)
  expect_length(z$null_draws,9); expect_equal(z$p_value,(1+z$exceedances)/10)
  expect_true(z$null_fit$rho>=0)
})
test_that("split randomization preserves profiles and RNG, forbids interaction-only test", {
  d<-.strata_fixture07d(); s<-cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
  before<-.Random.seed
  expect_error(cda_agri_stratum_test(s,"A","randomization",B=9),"confirmation")
  expect_error(cda_agri_stratum_test(s,"A:B","randomization",B=9,randomized=TRUE),"Only A or B")
  z<-cda_agri_stratum_test(s,"B","randomization",B=9,seed=33,randomized=TRUE)
  expect_identical(.Random.seed,before); expect_equal(z$p_value,(1+z$exceedances)/10)
  expect_equal(z$null_draws,cda_agri_stratum_test(s,"B","randomization",B=9,seed=33,randomized=TRUE)$null_draws)
})
test_that("block bootstrap preserves complete blocks and records every attempt", {
  d<-.strata_fixture07d(); s<-cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
  expect_error(cda_agri_strata_bootstrap(s,"A",B=9),"population-of-blocks")
  z<-cda_agri_strata_bootstrap(s,"A",B=9,seed=2,resample_blocks=TRUE)
  expect_equal(nrow(z$ledger),9); expect_equal(z$valid,sum(z$ledger$valid))
  for(r in z$replicates) { expect_length(r$index,24); expect_equal(as.integer(table(s$profiles$A[r$index])),rep(8L,3)) }
})
test_that("unblocked profile bootstrap samples whole units within treatment", {
  d<-.strata_fixture07d(); r<-cda_agri_repeated(d,c("y","v"),"A","B","unit")
  z<-cda_agri_strata_bootstrap(r,"time",B=9,seed=3)
  for(b in z$replicates) expect_equal(as.integer(table(r$profiles$A[b$index])),rep(8L,3))
  expect_equal(length(z$draws),9)
})
test_that("random intercept variance cannot be estimated after absorbing all clusters", {
  d<-.mixed_fixture07d(); X<-stats::model.matrix(~factor(d$cl)); L<-setNames(c(0,1,rep(0,ncol(X)-2)),colnames(X))
  expect_error(cda_agri_mixed(d$Y,X,L,d$cl),"not identifiable")
})
test_that("three nested strata have correct degrees of freedom and match aov", {
  set.seed(709); d<-expand.grid(A=1:2,B=1:2,C=1:3,block=1:8)
  d$unit<-interaction(d$block,d$A,drop=TRUE); d$subunit<-interaction(d$unit,d$B,drop=TRUE)
  d$y<-d$A+d$B+d$C+rnorm(nrow(d)); d$v<-d$A*d$C+rnorm(nrow(d))
  s<-cda_agri_splitsplit(d,c("y","v"),"A","B","C","unit","subunit","block")
  expect_equal(vapply(s$effects,`[[`,numeric(1),"df"),c(A=7,B=14,`A:B`=14,C=56,`A:C`=56,`B:C`=56,`A:B:C`=56))
  expect_equal(vapply(s$effects,`[[`,numeric(1),"hdf"),c(A=1,B=1,`A:B`=1,C=2,`A:C`=2,`B:C`=2,`A:B:C`=2))
  d[c("A","B","C","block")]<-lapply(d[c("A","B","C","block")],factor)
  a<-summary(stats::aov(y~A*B*C+Error(block/unit/subunit),data=d)); tabs<-lapply(a,function(z)z[[1L]])
  for(nm in c("A","B","C")) {
    t<-tabs[[which(vapply(tabs,function(z)any(trimws(rownames(z))==nm),logical(1)))]]
    expect_equal(unname(s$effects[[nm]]$H[1,1]),unname(t[which(trimws(rownames(t))==nm),"Sum Sq"]),tolerance=1e-8)
    expect_equal(unname(s$effects[[nm]]$E[1,1]),unname(t[which(trimws(rownames(t))=="Residuals"),"Sum Sq"]),tolerance=1e-8)
  }
  expect_equal(cda_agri_stratum_test(s,"C","randomization",B=9,seed=1,randomized=TRUE)$B,9)
  expect_equal(length(cda_agri_strata_bootstrap(s,"C",B=9,seed=2,resample_blocks=TRUE)$draws),9)
})
