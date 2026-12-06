test_that("02A: independent exact weighted SSCP reference", {
  X <- matrix(c(0,0, 2,0, 4,2, 4,4), ncol=2, byrow=TRUE,
              dimnames=list(NULL,c("a","b")))
  g <- factor(c("A","A","B","B")); w <- c(1,3,2,2)
  m <- canonDiscrim:::.group_moments(X,g,w,8)
  expect_equal(unname(m$E), diag(c(3,4)))
  expect_equal(unname(m$H), 2 * tcrossprod(c(2.5,3)))
  expect_equal(unname(m$T), diag(c(3,4)) + 2 * tcrossprod(c(2.5,3)))
  expect_equal(m$df_within,6)
})

test_that("02A: observed and ridge geometry stay distinct", {
  X <- as.matrix(iris[,1:4]); g <- iris$Species
  f <- cda(y=X,group=g,method="classical")
  r <- cda(y=X,group=g,method="ridge",lambda=.2)
  a <- cda_sscp(f); b <- cda_sscp(r)
  expect_equal(a$observed,b$observed)
  expect_equal(a$geometry$E,a$observed$E)
  expect_equal(b$geometry$H,b$observed$H)
  expect_false(isTRUE(all.equal(b$geometry$E,b$observed$E)))
  expect_equal(b$geometry$E,r$matrices$E_used)
  expect_equal(b$geometry$E_estimated,b$observed$E)
  expect_equal(cda_matrices(r),r$matrices)
  d <- cda_matrix_diagnostics(r)
  expect_true(d$closure_ok); expect_true(d$hypothesis_rank_ok)
  expect_true(all(d$matrices$positive_semidefinite))
})

test_that("02A: singular and univariate matrix diagnostics are consistent", {
  diagfun <- canonDiscrim:::.sscp_matrix_diagnostic
  expect_equal(diagfun(matrix(2),1e-10)$condition_number,1)
  expect_equal(diagfun(diag(c(2,1,0)),1e-10)$rank,2)
  expect_true(is.infinite(diagfun(diag(c(2,1,0)),1e-10)$condition_number))
  expect_false(diagfun(diag(c(2,-1)),1e-10)$positive_semidefinite)
  expect_false(diagfun(matrix(c(2,1,0,2),2),1e-10)$positive_semidefinite)
  expect_equal(diagfun(matrix(2e-100),1e-10)$condition_number,1)
  expect_equal(diagfun(diag(c(2,1))*1e-100,1e-10)$condition_number,2)
  expect_equal(diagfun(matrix(0,2,2),1e-10)$rank,0)
  expect_true(diagfun(matrix(0,2,2),1e-10)$positive_semidefinite)
  expect_error(diagfun(diag(2),0),"tol")
  expect_error(diagfun(matrix(NA_real_),1e-10),"finite")
})

test_that("02A: duplicate variable is singular before ridge", {
  f <- cda(y=cbind(iris[,1:4],duplicate=iris$Petal.Length),
           group=iris$Species,method="ridge",lambda=.2)
  d <- cda_matrix_diagnostics(f)$matrices
  expect_equal(d$rank[d$matrix=="E_obs"],4)
  expect_true(is.infinite(d$condition_number[d$matrix=="E_obs"]))
  expect_true(d$positive_definite[d$matrix=="E_used"])
})

test_that("02A: frequencies reproduce observed scatter by expansion", {
  X <- as.matrix(iris[,1:4]); g <- iris$Species
  fr <- rep(c(1,2,3),length.out=nrow(X)); ii <- rep(seq_len(nrow(X)),fr)
  a <- cda_sscp(cda(y=X,group=g,frequency=fr))$observed
  b <- cda_sscp(cda(y=X[ii,],group=g[ii]))$observed
  for (nm in c("H","E","T","group_mass","nominal_df_within"))
    expect_equal(a[[nm]],b[[nm]],tolerance=1e-8)
})

test_that("02A: zero group mass is rejected before decomposition", {
  expect_error(cda(y=iris[,1:4],group=iris$Species,
                   weights=as.numeric(iris$Species!="setosa")),"zero total case weight")
})

test_that("02A: legacy accessors reconstruct empirical matrices", {
  f <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
  expected <- cda_sscp(f); f$sscp <- NULL
  expect_equal(cda_sscp(f),expected)
  expect_error(cda_sscp(list()),"one-way cda_fit")
  expect_error(cda_matrix_diagnostics(f,tol=NA_real_),"tol")
})

test_that("02A: sparse geometry absence is explicit", {
  # Synthetic adapter metadata avoids requiring optional sparseLDA.
  f <- cda(y=iris[,1:4],group=iris$Species)
  f$sscp <- NULL; f$data_info$method_used <- "sparse"; f$matrices$E_used <- NA
  a <- cda_sscp(f)
  expect_null(a$geometry$H); expect_null(a$geometry$E)
  expect_false(any(c("H_used","E_used") %in% cda_matrix_diagnostics(f)$matrices$matrix))
})

test_that("02A: resistant metadata does not relabel model scatter as observed", {
  # Synthetic adapter metadata exercises the contract independently of MASS.
  f <- cda(y=iris[,1:4],group=iris$Species)
  empirical <- f$sscp$observed; f$sscp <- NULL
  f$data_info$method_used <- "resistant"
  f$matrices$H <- empirical$H * 2; f$matrices$E_used <- empirical$E * 3
  a <- cda_sscp(f)
  expect_equal(a$observed,empirical)
  expect_equal(a$geometry$H,empirical$H*2)
  expect_equal(a$geometry$E,empirical$E*3)
  expect_null(a$geometry$E_estimated)
})
