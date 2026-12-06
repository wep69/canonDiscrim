.agri_fixture07 <- function() {
  set.seed(63)
  d <- expand.grid(A=c("a","b","c"),B=c("low","high"),block=letters[1:8])
  d$y <- 2*as.integer(factor(d$A)) + as.integer(factor(d$block)) + rnorm(nrow(d))
  d$v <- as.integer(factor(d$B))*as.integer(factor(d$A)) + rnorm(nrow(d))
  d$unit <- seq_len(nrow(d)); d
}
test_that("CRD saturated adjusted means equal raw cell means", {
  a <- cda_agri_design(iris,names(iris)[1:4],"Species")
  m <- cda_agri_means(a)
  expect_equal(unname(m$mean_matrix),unname(as.matrix(aggregate(iris[,1:4],list(iris$Species),mean)[,-1])),tolerance=1e-10)
  expect_equal(unname(diag(m$covariance_multiplier)),rep(1/50,3),tolerance=1e-10)
  expect_true(all(m$means$lower<m$means$estimate & m$means$upper>m$means$estimate))
})
test_that("RCBD adjusted means and projected centroids share the fitted origin", {
  d <- .agri_fixture07(); a <- cda_agri_design(d,c("y","v"),c("A","B"),"RCBD",block="block",unit="unit")
  t <- cda_agri_term(a,"A"); m <- cda_agri_means(a,t)
  expect_equal(m$centroids,sweep(m$mean_matrix,2,colMeans(t$X),"-")%*%t$canonical$coefficients)
  expect_equal(unname(diag(m$covariance_multiplier)),rep(1/8,6),tolerance=1e-10)
  expect_error(cda_agri_means(a,cda_agri_term(cda_agri_design(transform(d,y=y+1),c("y","v"),c("A","B"),"RCBD",block="block"),"A")),"identical")
})
test_that("named contrast equals a direct Wald SSCP and is scale invariant", {
  a <- cda_agri_design(iris,names(iris)[1:4],"Species"); m <- cda_agri_means(a)
  w <- setNames(c(1,-1,0),m$grid$cell_id)
  f <- cda_agri_contrast(a,w); h <- crossprod(t(w)%*%m$mean_matrix)/as.numeric(t(w)%*%m$covariance_multiplier%*%w)
  expect_equal(unname(f$matrices$H),unname(h),tolerance=1e-9)
  expect_equal(cda_agri_contrast(a,10*w)$matrices$H,f$matrices$H,tolerance=1e-9)
  expect_error(cda_agri_contrast(a,w+1),"sum to zero")
})
test_that("unequal-dose polynomial contrasts are orthogonal and joint", {
  a <- cda_agri_design(iris,names(iris)[1:4],"Species")
  s <- c(setosa=0,versicolor=2,virginica=5)
  f <- cda_agri_trend(a,"Species",s,1:2); C <- f$agriculture$weights
  expect_equal(unname(rowSums(C)),c(0,0),tolerance=1e-10)
  expect_equal(unname(C%*%t(C)),diag(2),tolerance=1e-10)
  expect_equal(f$matrices$H,cda_agri_term(a,1)$matrices$H,tolerance=1e-9)
  expect_error(cda_agri_trend(a,"Species",s*0),"distinct")
})
test_that("classical Pillai matches R MANOVA in the one-way case", {
  a <- cda_agri_design(iris,names(iris)[1:4],"Species")
  z <- cda_agri_test(a); ref <- summary(stats::manova(as.matrix(iris[,1:4])~Species,data=iris),test="Pillai")$stats[1,]
  expect_equal(z$value,unname(ref["Pillai"]),tolerance=1e-9)
  expect_equal(z$F,unname(ref["approx F"]),tolerance=1e-9)
  expect_equal(z$p_value,unname(ref["Pr(>F)"]),tolerance=1e-9)
  expect_equal(cda_agri_test(cda_agri_term(a,1))$value,z$value,tolerance=1e-9)
})
test_that("null simulation has deterministic seeds and valid p-values", {
  a <- cda_agri_design(iris,names(iris)[1:4],"Species"); set.seed(99); before <- .Random.seed
  z <- cda_agri_test(a,"gaussian","Wilks",B=19,seed=7)
  expect_identical(.Random.seed,before)
  expect_equal(z$null_draws,cda_agri_test(a,"gaussian","Wilks",B=19,seed=7)$null_draws)
  expect_equal(z$p_value,(1+z$exceedances)/20)
  expect_equal(z$value,exp(-z$test_value))
})
test_that("randomization is global and explicitly confirmed", {
  d <- .agri_fixture07(); a <- cda_agri_design(d,c("y","v"),c("A","B"),"RCBD",block="block")
  expect_error(cda_agri_test(a,"randomization",B=9),"Confirm")
  expect_error(cda_agri_test(cda_agri_term(a,"A"),"randomization",B=9,randomized=TRUE),"global")
  z <- cda_agri_test(a,"randomization",B=19,seed=2,randomized=TRUE)
  expect_length(z$null_draws,19); expect_equal(z$p_value,(1+z$exceedances)/20)
})
test_that("factor marginal means weight cells equally and propagate covariance", {
  d <- .agri_fixture07(); a <- cda_agri_design(d,c("y","v"),c("A","B"),"RCBD",block="block")
  f <- cda_agri_means(a); m <- cda_agri_means(a,by="A")
  expect_equal(nrow(m$mean_matrix),3)
  for(i in seq_len(nrow(m$grid))) {
    ix <- as.character(f$grid$treatment_1)==as.character(m$grid$treatment_1[i])
    expect_equal(unname(m$mean_matrix[i,]),unname(colMeans(f$mean_matrix[ix,,drop=FALSE])))
  }
  expect_equal(unname(diag(m$covariance_multiplier)),rep(1/16,3),tolerance=1e-10)
  expect_equal(unname(cda_agri_means(a,by=character())$mean_matrix[1,]),unname(colMeans(f$mean_matrix)))
})
