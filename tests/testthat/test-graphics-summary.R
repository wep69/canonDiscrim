test_that("SAS-oriented summary contains the expected canonical entities", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  s <- summary(fit, style="sas")
  expect_identical(s$style,"sas")
  expect_true(all(c("raw_coefficients","pooled_standardized_coefficients",
                    "total_structure","pooled_structure","centroids",
                    "mahalanobis_distances") %in% names(s)))
})

test_that("extended ggplot displays are constructible", {
  skip_if_not_installed("ggplot2")
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  expect_s3_class(plot(fit,type="structure_heatmap"),"ggplot")
  expect_s3_class(plot(fit,type="coef_structure",dims=1),"ggplot")
  expect_s3_class(plot(fit,confidence="chi-square",show_groups=TRUE,
                       data_ellipse=TRUE,show_vectors=TRUE),"ggplot")
  dx <- cda_diagnose(fit,box_m=FALSE,mvn=FALSE)
  expect_s3_class(plot(dx,type="mahalanobis"),"ggplot")
})

test_that("frozen agronomic data exercise non-trivial circle-overlap grouping", {
  pth <- system.file("extdata","cda_agro.csv",package="canonDiscrim")
  skip_if(!nzchar(pth))
  dat <- read.csv(pth,check.names=FALSE)
  fit <- cda(treatment ~ ., data=dat)
  cg <- cda_confidence_groups(fit,level=.95)
  expect_gt(sum(cg$overlap[upper.tri(cg$overlap)]),0)
})
