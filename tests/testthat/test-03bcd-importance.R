test_that("structure tables reproduce empirical classical correlations", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  for (m in c("total","within","between")) {
    z <- cda_structure_table(f,m); z <- z[z$unit=="correlation",]
    old <- cda_structure(f,switch(m,total="total",within="pooled",between="between"))
    expect_equal(z$estimate,as.vector(old),tolerance=1e-8)
  }
})
test_that("normalized squares conserve one but raw squares need not", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  z <- cda_structure_table(f,"total")
  expect_equal(as.numeric(tapply(z$estimate[z$method_id=="normalized_square"],z$dimension[z$method_id=="normalized_square"],sum)),c(1,1))
  expect_true(any(abs(tapply(z$estimate[z$method_id=="structure_squared"],z$dimension[z$method_id=="structure_squared"],sum)-1)>0.01))
})
test_that("retained and global potency report truncation", {
  f <- cda(y=iris[,1:4],group=iris$Species,n_dims=1)
  a <- cda_potency(f); b <- cda_potency(f,weighting="global")
  expect_equal(a$estimate*b$retained_share,b$estimate)
  expect_true(all(b$retained_share<1))
})
test_that("parallel ratios agree across H and E and conserve one", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  z <- cda_drc(f); e <- subset(z,method_id=="parallel_drc" & metric_id=="fitted_within")
  h <- subset(z,method_id=="parallel_drc" & metric_id=="between")
  expect_equal(e$estimate,h$estimate,tolerance=1e-7)
  expect_equal(as.numeric(tapply(e$estimate,e$dimension,sum)),c(1,1))
  expect_true(all(subset(z,method_id=="total_drc")$estimate>=0))
})
test_that("parallel DRC is invariant to positive measurement rescaling", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  x <- sweep(as.matrix(iris[,1:4]),2,c(10,.2,2,3),"*")
  g <- cda(y=x,group=iris$Species)
  expect_equal(cda_drc(f)$estimate,cda_drc(g)$estimate,tolerance=1e-7)
})
test_that("regularized fitted and empirical structure are distinct", {
  f <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.4)
  a <- subset(cda_structure_table(f,"within"),unit=="correlation")
  b <- subset(cda_structure_table(f,"fitted_within"),unit=="correlation")
  expect_false(isTRUE(all.equal(a$estimate,b$estimate)))
  d <- subset(cda_drc(f),method_id=="parallel_drc")
  expect_true(all(d$interpretation[d$metric_id %in% c("fitted_within","between")]=="descriptive extension"))
  expect_true(all(grepl("observed scatter",d$interpretation[d$metric_id=="total"],fixed=TRUE)))
})
test_that("selected term H and global T remain different", {
  m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
  f <- cda_term(m,"Species",reference=FALSE)
  expect_equal(cda_structure(f,"total"),cor(f$X,f$canonical$scores),tolerance=1e-7)
  expect_false(isTRUE(all.equal(cda_sscp(f)$observed$T,cda_sscp(f)$observed$H+cda_sscp(f)$observed$E)))
  expect_true(nrow(cda_drc(f))>0)
})
test_that("zero diagonal correlation is undefined, not zero", {
  M <- diag(c(1,0)); A <- matrix(c(1,1),ncol=1)
  v <- canonDiscrim:::.importance_components(M,A)
  expect_equal(as.numeric(v$correlation),c(1,NA_real_))
  expect_equal(as.numeric(v$ratio),c(1,0))
})
test_that("negative contributions are not truncated", {
  E <- matrix(c(1,.8,.8,1),2); a <- matrix(c(1,-.4),ncol=1)
  d <- canonDiscrim:::.importance_components(E,a)$ratio
  expect_lt(d[2,1],0); expect_equal(sum(d),1)
})
test_that("frequency expansion preserves point attribution", {
  w <- rep(c(1,2,3),length.out=nrow(iris)); i <- rep(seq_len(nrow(iris)),w)
  f <- cda(y=iris[,1:4],group=iris$Species,frequency=w)
  g <- cda(y=iris[i,1:4],group=iris$Species[i])
  expect_equal(cda_drc(f)$estimate,cda_drc(g)$estimate,tolerance=1e-7)
  expect_equal(cda_potency(f)$estimate,cda_potency(g)$estimate,tolerance=1e-7)
})
