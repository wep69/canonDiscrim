test_that("agricultural summary preserves effect identity and explicit inference", {
  a <- cda_agri_design(iris,names(iris)[1:4],"Species")
  s <- cda_agri_summary(a,methods="drc",inference="classical",adjust="holm")
  expect_identical(s$effects$effect,"Species")
  expect_equal(s$effects$p_value,cda_agri_test(cda_agri_term(a,"Species"))$p_value)
  expect_equal(s$effects$p_adjusted,s$effects$p_value)
  expect_true(all(s$importance$effect=="Species"))
  expect_error(cda_agri_summary(a,effects="missing"),"effect")
})
test_that("summary handles strata without substituting a common residual", {
  set.seed(71); d<-expand.grid(A=letters[1:3],B=1:2,block=1:8)
  d$unit<-interaction(d$block,d$A,drop=TRUE); d$y<-as.integer(factor(d$A))+rnorm(nrow(d)); d$v<-d$B+rnorm(nrow(d))
  a<-cda_agri_splitplot(d,c("y","v"),"A","B","unit","block")
  s<-cda_agri_summary(a,methods="drc",inference="classical")
  expect_equal(s$effects$effect,names(a$effects))
  expect_equal(s$effects$stratum,unname(vapply(a$effects,`[[`,character(1),"stratum")))
  expect_null(s$means)
})
test_that("thin ridge agrees with dense ridge on the same standardized geometry", {
  y<-as.matrix(iris[,1:4]); z<-scale(y); g<-iris$Species
  for(lam in c(.05,.4,1)) {
    f<-cda_highdim(y,g,lambda=lam)
    d<-cda(y=z,group=g,method="ridge",lambda=lam)
    expect_equal(f$eigenvalues,d$canonical$dimensions$eigenvalue,tolerance=1e-7)
    expect_lt(f$diagnostics$normalization_error,1e-7)
    expect_lt(f$diagnostics$relative_eigen_residual,1e-7)
    expect_equal(unname(cda_highdim_scores(f,y)),unname(f$scores),tolerance=1e-7)
  }
})
test_that("high-dimensional fit permits p greater than n and named screening", {
  set.seed(7); y<-matrix(rnorm(30*120),30,120,dimnames=list(NULL,paste0("v",1:120)))
  g<-factor(rep(c("z","a","b"),each=10),levels=c("z","a","b"))
  f<-cda_highdim(y,g); expect_equal(nrow(f$coefficients),120)
  expect_lt(f$diagnostics$relative_eigen_residual,1e-7)
  s<-cda_highdim(y,g,screen=10); expect_equal(length(s$selected),10)
  expect_equal(unname(cda_highdim_scores(s,y[,120:1])),unname(s$scores),tolerance=1e-7)
  expect_error(cda_highdim(y,g,lambda=0),"lambda")
  expect_error(cda_highdim_scores(s,y[,setdiff(colnames(y),s$selected[1])]),"selected")
})
