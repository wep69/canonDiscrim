test_that("Thomas original DRCs use consistent total normalization", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  A <- f$canonical$coefficients; T <- cda_sscp(f)$observed$T
  B <- sweep(A,2,sqrt(colSums(A*(T %*% A))),"/")
  b <- sweep(B,1,sqrt(diag(T)),"*")
  z <- cda_drc(f); q <- subset(z,method_id=="parallel_drc" & metric_id=="total")
  expect_equal(q$estimate,as.vector(B*(T %*% B)),tolerance=1e-8)
  expect_equal(subset(z,method_id=="total_drc" & metric_id=="total")$estimate,as.vector(abs(b)),tolerance=1e-8)
  expect_equal(q$estimate,subset(z,method_id=="parallel_drc" & metric_id=="fitted_within")$estimate,tolerance=1e-7)
  expect_false(any(z$method_id=="total_drc_candidate"))
})
test_that("stabilized observed DRCs differ from fitted geometry", {
  f <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.4)
  A <- f$canonical$coefficients; T <- cda_sscp(f)$observed$T
  z <- cda_drc(f); d <- subset(z,method_id=="parallel_drc" & metric_id=="total")
  expect_equal(d$estimate,as.vector(sweep(A*(T %*% A),2,colSums(A*(T %*% A)),"/")),tolerance=1e-8)
  expect_false(isTRUE(all.equal(d$estimate,subset(z,method_id=="parallel_drc" & metric_id=="fitted_within")$estimate)))
  expect_true(all(c("total","effect_total") %in% subset(z,method_id=="total_drc")$metric_id))
})
test_that("term DRC uses selected H plus residual E", {
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
  f <- cda_term(m,"Species",reference=FALSE); s <- cda_sscp(f)$observed
  A <- f$canonical$coefficients; M <- s$H+s$E
  z <- subset(cda_drc(f),method_id=="total_drc")
  expect_true(all(z$metric_id=="observed_effect_total"))
  expect_equal(z$estimate,as.vector(sweep(abs(sweep(A,1,sqrt(diag(M)),"*")),2,sqrt(colSums(A*(M %*% A))),"/")),tolerance=1e-8)
})
test_that("zero parallel ratio need not imply zero total ratio", {
  E <- matrix(c(1,.7,.7,1),2); H <- diag(c(0,1)); a <- solve(E,c(0,1)); M <- H+E
  d <- canonDiscrim:::.importance_components(M,matrix(a,ncol=1))
  expect_equal(d$ratio[1,1],0,tolerance=1e-10)
  expect_gt(d$magnitude[1,1],.3)
})
