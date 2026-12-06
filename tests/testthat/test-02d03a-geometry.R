test_that("02D fixed lambda is respected and precision inverts fitted covariance", {
  for (m in c("ridge","shrinkage")) {
    f <- cda(y=iris[,1:4],group=iris$Species,method=m,lambda=.35)
    r <- cda_regularization(f,precision=TRUE)
    expect_equal(r$lambda,.35)
    expect_equal(r$S,.65*r$observed_covariance+.35*r$target,tolerance=1e-10)
    expect_lt(r$inverse_residual,1e-8)
    expect_equal(f$matrices$E_used,r$S*f$matrices$df_within)
  }
})
test_that("02D singular covariance is regularized and automatic cap recorded", {
  x <- cbind(iris[,1:4],duplicate=iris$Petal.Length)
  for (m in c("ridge","shrinkage")) {
    f <- cda(y=x,group=iris$Species,method=m,condition_max=20)
    r <- cda_regularization(f)
    expect_true(r$target_condition_met)
    expect_true(r$fitted_diagnostics$positive_definite)
    expect_lte(r$condition_target_metric,20+1e-7)
    expect_error(cda(y=x,group=iris$Species,method=m,lambda=0),"positive definite")
  }
})
test_that("02D frequency shrinkage matches expanded observations", {
  x <- as.matrix(iris[,1:4]); g <- iris$Species; f <- rep(c(1,2,3),50)
  ii <- rep(seq_len(nrow(x)),f)
  a <- cda(y=x,group=g,frequency=f,method="shrinkage",lambda=.3)
  b <- cda(y=x[ii,],group=g[ii],method="shrinkage",lambda=.3)
  expect_equal(a$matrices,b$matrices,tolerance=1e-8)
  expect_equal(cda_dimensions(a),cda_dimensions(b),tolerance=1e-8)
})
test_that("02D invalid tuning and alternative bootstrap are rejected", {
  expect_error(cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=NA_real_),"lambda")
  expect_error(cda(y=iris[,1:4],group=iris$Species,method="ridge",condition_max=1),"condition_max")
  a <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
  expect_error(cda_stability(a,R=3),"classical CDA")
})
test_that("02E one-way term matches classical H/E and spectrum", {
  a <- cda(y=iris[,1:4],group=iris$Species,method="classical")
  m <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Length,Petal.Width)~Species,data=iris)
  b <- cda_term(m,"Species",reference=FALSE)
  expect_s3_class(b,"cda_term_fit")
  expect_equal(cda_matrices(a)$H,cda_matrices(b)$H,tolerance=1e-8)
  expect_equal(cda_matrices(a)$E,cda_matrices(b)$E,tolerance=1e-8)
  expect_equal(cda_dimensions(a),cda_dimensions(b),tolerance=1e-8)
  expect_true(cda_matrix_diagnostics(b)$closure_ok)
  expect_equal(nrow(cda_scores(b)),nrow(iris))
})
test_that("02E adjusted term closes with full model H only", {
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
  f <- cda_term(m,"Species",reference=FALSE)
  o <- cda_sscp(f)$observed
  expect_equal(o$T,o$H_model+o$E,tolerance=1e-8)
  expect_false(isTRUE(all.equal(o$T,o$H+o$E)))
  expect_true(cda_matrix_diagnostics(f)$hypothesis_rank_ok)
  expect_true(cda_matrix_diagnostics(f)$closure_ok)
  expect_error(cda_centroids(f))
})
test_that("02E coefficient contrasts agree with conditional type III", {
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
  a <- cda_term(m,"Species",type="III",reference=FALSE)
  L <- diag(4)[2:3,,drop=FALSE]; colnames(L) <- rownames(coef(m))
  b <- cda_contrast(m,L)
  expect_equal(cda_matrices(a)$H,cda_matrices(b)$H,tolerance=1e-8)
  expect_equal(cda_dimensions(a),cda_dimensions(b),tolerance=1e-8)
  expect_error(cda_contrast(m,rbind(L[1,],L[1,])),"independent")
  expect_error(cda_contrast(m,unname(L)),"named")
})
test_that("02E interaction and block adjustment retain full-model residuals", {
  set.seed(42); d <- expand.grid(A=factor(1:3),B=factor(1:2),block=factor(1:5))
  d$y1 <- as.numeric(d$A)+rnorm(nrow(d)); d$y2 <- as.numeric(d$B)+rnorm(nrow(d))
  m <- lm(cbind(y1,y2)~block+A*B,data=d)
  a <- cda_term(m,"A",type="II",reference=FALSE)
  b <- cda_term(m,"A:B",type="III",reference=FALSE)
  expect_equal(cda_matrices(a)$E,crossprod(residuals(m)),tolerance=1e-8)
  expect_equal(cda_matrices(a)$E,cda_matrices(b)$E)
  expect_equal(a$hypothesis$df,2L)
  expect_equal(b$hypothesis$df,2L)
})
test_that("02E unsupported models reject weights and aliased designs", {
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species,data=iris,weights=rep(1,150))
  expect_error(cda_term(m,"Species"),"unweighted")
  d <- transform(iris,z=Petal.Length)
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Petal.Length+z,data=d)
  expect_error(cda_term(m,"z"),"Rank-deficient")
})
test_that("02E native term geometry agrees with car hypothesis SSCP", {
  skip_if_not_installed("car")
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
  for (ty in c("II","III")) {
    ref <- car::Anova(m,type=ty)
    a <- cda_term(m,"Species",type=ty,reference=FALSE)
    expect_equal(unname(cda_matrices(a)$H),unname(ref$SSP[["Species"]]),tolerance=1e-7)
  }
})
test_that("03A coefficient table preserves signs and separates metrics", {
  f <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.4)
  t <- cda_coefficients(f)
  expect_equal(nrow(t),4*4*2)
  expect_equal(t$estimate[t$type=="raw"],as.numeric(coef(f)))
  expect_equal(t$estimate[t$type=="pooled_fitted"],as.numeric(coef(f,type="pooled")))
  expect_false(isTRUE(all.equal(t$estimate[t$type=="pooled_fitted"],t$estimate[t$type=="pooled_observed"])))
  expect_true(any(t$estimate<0))
  expect_equal(t$absolute,abs(t$estimate))
})
test_that("03A classical standardized magnitudes are unit-equivariant", {
  x <- as.matrix(iris[,1:4]); g <- iris$Species
  a <- cda(y=x,group=g); b <- cda(y=sweep(x,2,c(10,.2,3,2),"*"),group=g)
  for (ty in c("pooled_observed","total")) {
    expect_equal(cda_coefficients(a,ty)$absolute,cda_coefficients(b,ty)$absolute,tolerance=1e-7)
  }
})
test_that("03A term and one-way coefficient tables match on one-way design", {
  m <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Length,Petal.Width)~Species,data=iris)
  a <- cda_term(m,"Species",reference=FALSE)
  b <- cda(y=iris[,1:4],group=iris$Species)
  expect_equal(cda_coefficients(a,"total")$absolute,cda_coefficients(b,"total")$absolute,tolerance=1e-7)
  expect_equal(as.numeric(coef(a,type="pooled")),cda_coefficients(a,"pooled_fitted")$estimate)
})
