test_that("02B: full spectrum and truncated proportions agree", {
  a <- cda(y=iris[,1:4],group=iris$Species,method="classical")
  b <- cda(y=iris[,1:4],group=iris$Species,method="classical",n_dims=1)
  s <- cda_spectral(b); d <- cda_dimensions(b)
  expect_equal(s$table$eigenvalue,cda_spectral(a)$table$eigenvalue)
  expect_equal(s$rank,2); expect_equal(s$retained,1)
  expect_equal(nrow(s$table),4); expect_equal(sum(s$table$proportion),1)
  expect_equal(d$proportion,cda_dimensions(a)$proportion[1]); expect_equal(d$proportion_retained,1)
  expect_lt(s$retained_share,1); expect_lt(s$normalization_error,1e-8); expect_lt(s$eigen_residual,1e-8)
  expect_equal(cda_test_dimensions(b)$wilks_lambda,cda_test_dimensions(a)$wilks_lambda[1])
})
test_that("02B: small positive roots are retained relative to the leading root", {
  ge <- canonDiscrim:::.generalized_cda(diag(2),diag(c(1e-14,2e-15)),10)
  expect_equal(ge$values/c(1e-14,2e-15),c(1,1),tolerance=1e-10)
})
test_that("02B: scalar problem and scaled scatter agree", {
  f <- canonDiscrim:::.generalized_cda
  a <- f(matrix(2),matrix(3),5); b <- f(matrix(2e-100),matrix(3e-100),5)
  expect_equal(a$values,b$values); expect_equal(a$values,1.5)
  expect_equal(a$spectrum$rank,1)
  expect_lt(b$spectrum$normalization_error,1e-10)
})
test_that("02B: invalid spectra and options are explicitly rejected", {
  f <- canonDiscrim:::.generalized_cda
  expect_error(f(diag(c(1,-1)),diag(2),10),"positive definite")
  expect_error(f(diag(2),diag(c(1,-1)),10),"positive semidefinite")
  expect_error(f(diag(2),matrix(0,2,2),10),"No non-zero")
  expect_error(f(diag(2),diag(2),10,n_dims=1.5),"positive integer")
  expect_error(f(diag(2),diag(2),10,tol=0),"tol")
  expect_error(cda_spectral(list()),"unavailable")
})
test_that("02B: repeated roots are marked by a zero relative gap", {
  a <- canonDiscrim:::.generalized_cda(diag(3),diag(c(2,2,0)),20)
  expect_equal(a$spectrum$table$relative_gap_next[1],0)
  expect_equal(a$spectrum$rank,2)
})
