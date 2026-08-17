test_that("chi-square confidence circle radius follows the documented formula", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  cc <- cda_confidence_circles(fit,dims=c(1,2),level=.95,sample_size="rows")
  expected <- sqrt(qchisq(.95,df=2)/50)
  expect_equal(cc$centers$radius,rep(expected,3),tolerance=1e-10)
})

test_that("confidence overlap graph is symmetric and shared letters imply direct overlap", {
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  cg <- cda_confidence_groups(fit,level=.95)
  expect_equal(cg$overlap,t(cg$overlap))
  expect_true(all(diag(cg$overlap)))
  lab <- cg$membership$overlap_letters
  for(i in seq_along(lab)) for(j in seq_along(lab)) if(i!=j) {
    chars_i <- strsplit(lab[i],"")[[1]]; chars_j <- strsplit(lab[j],"")[[1]]
    if(length(intersect(chars_i,chars_j))) expect_true(cg$overlap[i,j])
  }
})

test_that("plot stores confidence grouping as an attribute", {
  skip_if_not_installed("ggplot2")
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  p <- plot(fit,confidence="chi-square",show_groups=TRUE)
  expect_s3_class(p,"ggplot")
  expect_s3_class(attr(p,"confidence_grouping"),"cda_confidence_groups")
})

test_that("frozen agronomic treatment example has the intended overlap graph", {
  dat <- cda_example_data("agro")
  fit <- cda(treatment ~ ., data=dat)
  cg <- cda_confidence_groups(fit,level=.95,sample_size="rows")
  expected <- diag(TRUE,6)
  dimnames(expected) <- list(paste0("T",1:6),paste0("T",1:6))
  for (pr in list(c(1,2),c(2,3),c(4,5))) {
    expected[pr[1],pr[2]] <- TRUE
    expected[pr[2],pr[1]] <- TRUE
  }
  expect_equal(cg$overlap,expected)
})
