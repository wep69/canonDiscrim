test_that("simulation generator returns requested dimensions", {
  dat <- simulate_cda("balanced",n_per_group=10,groups=4,p=6,seed=7)
  expect_equal(nrow(dat),40L)
  expect_equal(ncol(dat),7L)
  expect_equal(nlevels(dat$group),4L)
})

test_that("LDA adapter and resampling work when MASS is installed", {
  skip_if_not_installed("MASS")
  fit <- cda(Species ~ Sepal.Length + Sepal.Width + Petal.Length + Petal.Width, data=iris)
  clf <- cda_classify(fit,"lda")
  expect_s3_class(clf,"cda_classifier")
  pr <- predict(clf,iris[1:3,1:4])
  expect_length(pr,3)
  val <- cda_validate(fit,"lda",v=3,seed=7)
  expect_s3_class(val,"cda_validation")
  expect_true(all(c("accuracy","balanced_accuracy","macro_f1") %in% val$summary$metric))
})

test_that("generalized post-MANOVA adapter works when candisc is installed", {
  skip_if_not_installed("candisc")
  mod <- lm(cbind(Sepal.Length,Sepal.Width,Petal.Length,Petal.Width)~Species,data=iris)
  tr <- cda_term(mod,"Species")
  expect_s3_class(tr,"cda_term_fit")
  expect_false(is.null(tr$candisc))
})
