test_that("classical CDA satisfies root/correlation and standardization identities", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  d <- cda_dimensions(fit)
  expect_equal(nrow(d), 2L)
  expect_equal(d$eigenvalue, d$squared_correlation/(1-d$squared_correlation), tolerance=1e-7)
  A <- coef(fit,"raw"); S <- fit$matrices$pooled_covariance
  expect_equal(unname(crossprod(A,S %*% A)), diag(ncol(A)), tolerance=1e-7)
})

test_that("canonical centroids equal group score means", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  z <- fit$canonical$scores
  mm <- do.call(rbind,lapply(levels(fit$group),function(g) colMeans(z[fit$group==g,,drop=FALSE])))
  rownames(mm) <- levels(fit$group)
  expect_equal(mm,fit$canonical$centroids,tolerance=1e-10)
})

test_that("matrix extraction and Mahalanobis distances are coherent", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  M <- cda_matrices(fit)
  expect_equal(M$T,M$E+M$H,tolerance=1e-8)
  D <- as.matrix(cda_distances(fit))
  expect_equal(D,t(D),tolerance=1e-12)
  expect_equal(unname(diag(D)),rep(0,nrow(D)),tolerance=1e-12)
})
