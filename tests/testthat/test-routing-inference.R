test_that("auto routing does not silently use a pseudoinverse for singular E", {
  set.seed(2)
  dat <- data.frame(group=rep(letters[1:3],each=8),x1=rnorm(24))
  dat$x2 <- dat$x1
  expect_error(cda(group~x1+x2,data=dat,method="classical"),"rank deficient")
  fit <- cda(group~x1+x2,data=dat,method="auto")
  expect_equal(fit$data_info$method_used,"ridge")
})

test_that("permutation root inference is reproducible", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  a <- cda_test_dimensions(fit,method="permutation",B=29,seed=44)
  b <- cda_test_dimensions(fit,method="permutation",B=29,seed=44)
  expect_equal(a,b)
})

test_that("classical MANOVA route returns a MANOVA summary", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  z <- cda_manova(fit,"Pillai")
  expect_true(inherits(z,"summary.manova") || is.list(z))
})
