# Independent identities, using classical geometry only.
fit_01c <- function(X = iris[, 1:4], g = iris$Species, ...) {
  cda(y = X, group = g, method = "classical", ...)
}

test_that("01C: H and E agree with direct SSCP, not just H+E", {
  X <- as.matrix(iris[, 1:4]); g <- iris$Species
  fit <- fit_01c(X, g); M <- cda_matrices(fit)
  R <- X
  for (lv in levels(g)) R[g == lv, ] <- sweep(X[g == lv, ], 2, colMeans(X[g == lv, ]))
  T0 <- crossprod(sweep(X, 2, colMeans(X))); E0 <- crossprod(R)
  expect_equal(unname(M$E), unname(E0), tolerance = 1e-9)
  expect_equal(unname(M$H), unname(T0-E0), tolerance = 1e-9)
  expect_equal(unname(M$T), unname(T0), tolerance = 1e-9)
  expect_true(min(eigen(M$H, symmetric=TRUE, only.values=TRUE)$values) > -1e-8)
})

test_that("01C: iris roots agree with frozen independent reference", {
  fit <- fit_01c()
  expect_equal(cda_dimensions(fit)$eigenvalue, c(32.191929198278, 0.285391042623), tolerance=1e-7)
  A <- coef(fit); M <- cda_matrices(fit); roots <- cda_dimensions(fit)$eigenvalue
  expect_lt(norm(M$H %*% A - sweep(M$E %*% A, 2, roots, "*"), "F") / norm(M$H %*% A, "F"), 1e-9)
})

test_that("01C: row permutation and variable rescaling preserve classical roots", {
  X <- as.matrix(iris[, 1:4]); g <- iris$Species
  fit <- fit_01c(X,g); ii <- rev(seq_len(nrow(X)))
  expect_equal(cda_dimensions(fit_01c(X[ii,],g[ii]))$eigenvalue, cda_dimensions(fit)$eigenvalue, tolerance=1e-8)
  expect_equal(cda_dimensions(fit_01c(sweep(X,2,c(.2,2,4,.5),"*"),g))$eigenvalue, cda_dimensions(fit)$eigenvalue, tolerance=1e-8)
})

test_that("01C: integer frequencies reproduce expanded SSCP and roots", {
  X <- as.matrix(iris[,1:4]); g <- iris$Species; freq <- rep(c(1,2,3), length.out=nrow(X))
  ii <- rep(seq_len(nrow(X)), freq)
  a <- fit_01c(X,g,frequency=freq); b <- fit_01c(X[ii,],g[ii])
  for (nm in c("H","E","T")) expect_equal(cda_matrices(a)[[nm]], cda_matrices(b)[[nm]], tolerance=1e-8)
  expect_equal(cda_dimensions(a)$eigenvalue,cda_dimensions(b)$eigenvalue,tolerance=1e-8)
})

test_that("01C: input validation rejects missing data on fail and constant variables", {
  X <- as.matrix(iris[,1:4]); X[1,1] <- NA_real_
  expect_error(fit_01c(X, na_action="fail"), "Missing values")
  expect_equal(nrow(fit_01c(X, na_action="omit")$X),149L)
  expect_error(fit_01c(cbind(iris[,1:4], constant=1)),"Zero-variance")
})

test_that("01C: MASS LDA reference spans the same classical subspace", {
  skip_if_not_installed("MASS")
  X <- as.matrix(iris[,1:4]); g <- iris$Species
  A <- coef(fit_01c(X,g)); B <- MASS::lda(X,g)$scaling
  Q <- qr.Q(qr(A)); U <- qr.Q(qr(B))
  expect_equal(svd(crossprod(Q,U),nu=0,nv=0)$d, rep(1,ncol(A)), tolerance=1e-8)
})
