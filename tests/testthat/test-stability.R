test_that("bootstrap stability aligns coefficients and centroids", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  st <- cda_stability(fit,R=19,seed=81)
  expect_s3_class(st,"cda_stability")
  expect_gt(st$valid_R,0)
  expect_equal(dim(st$replicates$coefficients)[2:3],dim(fit$canonical$coefficients))
  expect_true(all(is.finite(cda_subspace_stability(st)$median)))
})
