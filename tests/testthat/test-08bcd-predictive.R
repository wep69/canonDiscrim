test_that("native ridge probabilities equal dense pooled covariance solution", {
  X<-as.matrix(iris[,1:4]); g<-iris$Species; f<-cda_predictive_fit(X,g,lambda=.2)
  Z<-scale(X); M<-rowsum(Z,g)/as.numeric(table(g)); W<-Z-M[as.integer(g),]; S<-crossprod(W)/(nrow(X)-nlevels(g)); S<-.8*S+.2*mean(diag(S))*diag(4)
  B<-solve(S,t(M)); L<-sweep(Z%*%B,2,-.5*colSums(t(M)*B)+log(f$prior),"+"); P<-exp(L-apply(L,1,max)); P<-P/rowSums(P)
  expect_equal(unname(cda_predictive_predict(f,X)$posterior),unname(P),tolerance=1e-9)
  expect_equal(cda_predictive_predict(f,X[,4:1])$posterior,cda_predictive_predict(f,X)$posterior)
})
test_that("alternative classifiers give finite normalized prediction scores", {
  for(m in c("qda","sparse_centroid","resistant_centroid","kernel")) {
    f<-cda_predictive_fit(iris[,1:4],iris$Species,method=m); p<-cda_predictive_predict(f,iris[1:5,1:4])$posterior
    expect_true(all(is.finite(p))); expect_equal(rowSums(p),rep(1,5),ignore_attr=TRUE)
  }
  f<-cda_predictive_fit(iris[,1:4],iris$Species,method="sparse_centroid",threshold=1e3,prior="equal")
  expect_length(f$active,0); expect_equal(as.numeric(cda_predictive_predict(f,iris[1,1:4])$posterior),rep(1/3,3))
})
test_that("one-feature and high-dimensional native fits work", {
  set.seed(32); X<-matrix(rnorm(30*120),30,120,dimnames=list(NULL,paste0("v",1:120))); g<-rep(1:3,each=10)
  f<-cda_predictive_fit(X,g,screen=1); expect_length(f$selected,1); expect_equal(dim(cda_predictive_predict(f,X)$posterior),c(30L,3L))
  f<-cda_predictive_fit(X,g); expect_equal(dim(f$linear),c(120L,3L))
})
test_that("nested grouped folds keep units separate and record complete predictions", {
  X<-iris[,1:4]; g<-iris$Species; u<-rep(1:75,each=2); grid<-list(list(method="ridge",lambda=.1,screen=2),list(method="ridge",lambda=.5),list(method="kernel"))
  set.seed(7); before<-.Random.seed; a<-cda_nested_validate(X,g,grid,outer=3,inner=2,units=u,seed=3); expect_identical(.Random.seed,before)
  expect_equal(a$summary$n_predicted,rep(150,3)); expect_true(all(is.finite(a$summary$accuracy)))
  for(k in 1:3){tr<-which(a$plan$outer!=k); te<-which(a$plan$outer==k); expect_length(intersect(u[tr],u[te]),0); for(h in 1:2) expect_length(intersect(u[tr][a$plan$inner[[k]]==h],u[tr][a$plan$inner[[k]]!=h]),0)}
  expect_identical(a$plan,cda_nested_validate(X,g,grid,outer=3,inner=2,units=u,seed=3)$plan)
})
test_that("infeasible candidates withhold metrics rather than discard predictions", {
  a<-cda_nested_validate(iris[,1:4],iris$Species,list(list(method="ridge",screen=99),list(method="kernel")),outer=3,inner=2)
  expect_true(is.na(a$summary$accuracy[a$summary$track=="ridge"])); expect_equal(a$summary$n_predicted[a$summary$track=="ridge"],0)
  expect_true(all(nzchar(a$inner_results$error[a$inner_results$method=="ridge"])))
  expect_error(cda_nested_validate(iris[,1:4],iris$Species,outer=3,units=rep(1,150)),"Fewer independent")
})
test_that("workbench app can be constructed without browser", {
  skip_if_not_installed("shiny"); skip_if_not_installed("plotly")
  expect_s3_class(cda_workbench(),"shiny.appobj")
})
