test_that("pairwise signed distances conserve and match Mahalanobis", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  a <- cda_mahalanobis(f)
  for(id in unique(a$pair_id)) {
    z <- a[a$pair_id==id,]; d <- f$means$groups[z$group1[1],]-f$means$groups[z$group2[1],]
    expect_equal(sum(z$contribution),as.numeric(crossprod(d,solve(f$matrices$raw_pooled_covariance,d))))
    expect_equal(sum(z$fraction),1)
  }
})
test_that("Singh aggregates equal centroid pairs", {
  f <- cda(y=iris[,1:4],group=iris$Species); a <- cda_mahalanobis(f); s <- cda_singh(f)
  expect_equal(s$contribution,as.numeric(tapply(a$contribution,a$variable,sum)[s$variable]))
  expect_equal(sum(s$fraction),1)
  expect_equal(sum(s$absolute_fraction),1)
  expect_true(any(s$fraction<0))
  expect_true(all(s$absolute_fraction>=0))
  if(requireNamespace("biotools",quietly=TRUE)) {
    b <- biotools::singh(f$means$groups,cov=f$matrices$raw_pooled_covariance)
    expect_equal(s$absolute_contribution,as.numeric(b[1,s$variable]),tolerance=1e-7)
    expect_equal(s$absolute_fraction,as.numeric(b[2,s$variable]),tolerance=1e-7)
  }
})
test_that("frequency expansion and measurement units preserve classical distance attribution", {
  w <- rep(1:3,length.out=nrow(iris)); ix <- rep(seq_len(nrow(iris)),w)
  f <- cda(y=iris[,1:4],group=iris$Species,frequency=w)
  g <- cda(y=iris[ix,1:4],group=iris$Species[ix]); h <- cda(y=sweep(as.matrix(iris[,1:4]),2,c(2,.5,3,7),"*"),group=iris$Species,frequency=w)
  expect_equal(cda_singh(f)$fraction,cda_singh(g)$fraction,tolerance=1e-7)
  expect_equal(cda_singh(f)$fraction,cda_singh(h)$fraction,tolerance=1e-7)
})
test_that("fixed deletion uses complete spectrum independent of retained roots", {
  f <- cda(y=iris[,1:4],group=iris$Species); g <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
  a <- cda_discrimination_loss(f)
  expect_equal(a,cda_discrimination_loss(g))
  expect_true(all(a$estimate>=0)); expect_true(all(na.omit(a$partial_lambda)<=1))
})
test_that("classical deletion agrees with independent refits", {
  f <- cda(y=iris[,1:4],group=iris$Species); a <- cda_discrimination_loss(f)
  for(j in 1:4) {
    g <- cda(y=iris[,setdiff(1:4,j)],group=iris$Species)
    r <- cda_spectral(g)$table$eigenvalue
    expected <- c(sum(log1p(r)),sum(r/(1+r)),sum(r),max(r))
    expect_equal(a$reduced[a$variable==names(iris)[j]],expected,tolerance=1e-7)
  }
})
test_that("univariate empty subset and singular observed covariance have explicit behavior", {
  f <- cda(y=iris[,1,drop=FALSE],group=iris$Species)
  expect_true(all(cda_discrimination_loss(f)$reduced==0))
  x <- cbind(iris[,1:4],duplicate=iris$Petal.Length)
  r <- cda(y=x,group=iris$Species,method="ridge",lambda=.2)
  expect_error(cda_mahalanobis(r,"observed"),"positive definite")
  expect_true(all(is.finite(cda_discrimination_loss(r)$estimate)))
})
test_that("term geometry allows loss but not centroid distances", {
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
  f <- cda_term(m,"Species",reference=FALSE)
  expect_error(cda_singh(f),"one-way")
  expect_true(nrow(cda_discrimination_loss(f))==8)
  expect_false(any(cda_importance(f)$method_id=="singh"))
})
test_that("integrated tables retain keys and explicit uncertainty absence", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  a <- cda_importance(f,c("singh","mahalanobis","loss","drc"))
  expect_true(all(is.na(a$lower))); expect_true(all(is.na(a$bootstrap_id)))
  expect_true(all(c("singh","mahalanobis_signed","wilks_partial","total_drc") %in% a$method_id))
  w <- cda_importance_compare(a,"estimate"); expect_equal(nrow(w$table),4L)
  expect_equal(nrow(w$pair_dictionary),3L)
  expect_error(cda_importance_compare(rbind(a,a)),"Duplicate")
  expect_error(cda_importance(f,bootstrap=list()),"cda_bootstrap object")
})
