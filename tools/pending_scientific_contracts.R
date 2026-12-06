# Run separately; native fitted HE is implemented but awaits R validation.
library(testthat)
library(canonDiscrim)
test_that("R01: native fitted HE geometry for ridge is available", {
  fit <- cda(y=iris[,1:4], group=iris$Species, method="ridge", lambda=.2)
  x <- cda_he_geometry(fit,geometry="fitted")
  expect_equal(unname(x$shape$E),diag(2),tolerance=1e-8)
  expect_error(ggplot2::ggplot_build(cda_plot_he(x)),NA)
})
