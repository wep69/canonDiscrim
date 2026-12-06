bootstrap_fixture <- function(method = "classical", ...) {
  cda(y = iris[, 1:4], group = iris$Species, method = method, ...)
}

test_that("stratified plans are reproducible and explicit seeds preserve RNG", {
  f <- bootstrap_fixture()
  set.seed(86); before <- .Random.seed
  a <- cda_bootstrap(f, R = 8, seed = 172)
  expect_identical(.Random.seed, before)
  b <- cda_bootstrap(f, R = 8, seed = 172)
  expect_s3_class(a, "cda_bootstrap")
  expect_identical(a$plan$counts, b$plan$counts)
  expect_equal(nrow(a$replicate_log), 8)
  expect_equal(a$successful_R + a$failures_R, a$requested_R)
  expect_false(a$aligned)
  for (z in levels(f$group)) expect_equal(unname(colSums(a$plan$counts[f$group == z, , drop = FALSE])), rep(50, 8))
  expect_true(all(vapply(a$fits[a$replicate_log$success], function(x) identical(x$data_info$method_used, "classical"), logical(1))))
  invisible(cda_bootstrap(f, R = 2, keep_fits = FALSE))
  expect_false(identical(.Random.seed, before))
})

test_that("compressed frequencies yield the same refit as expanded sampled observations", {
  f <- bootstrap_fixture(frequency = rep(c(1, 2), 75))
  b <- cda_bootstrap(f, R = 5, seed = 52)
  expect_equal(unname(colSums(b$plan$counts)), rep(225, 5))
  j <- which(b$replicate_log$success)[1]
  expect_false(is.na(j))
  ids <- rep(seq_len(nrow(f$X)), b$plan$counts[, j])
  e <- cda(y = f$X[ids, , drop = FALSE], group = f$group[ids], method = "classical", prior = f$prior)
  expect_equal(b$fits[[j]]$matrices$H, e$matrices$H, tolerance = 1e-9)
  expect_equal(b$fits[[j]]$matrices$E, e$matrices$E, tolerance = 1e-9)
  expect_equal(b$fits[[j]]$canonical$dimensions$eigenvalue, e$canonical$dimensions$eigenvalue, tolerance = 1e-9)
  expect_equal(b$fits[[j]]$bootstrap_source_rows, f$data_info$rows_used[which(b$plan$counts[, j] > 0)])
})

test_that("analytic weights require opt-in and are retained separately", {
  f <- bootstrap_fixture(weights = seq(1, 2, length.out = 150))
  expect_error(cda_bootstrap(f, R = 2), "fixed_case")
  b <- cda_bootstrap(f, R = 4, seed = 6, analytic_weights = "fixed_case")
  j <- which(b$replicate_log$success)[1]
  expect_false(is.na(j))
  ids <- which(b$plan$counts[, j] > 0)
  expect_equal(b$fits[[j]]$data_info$weights$analytic, f$data_info$weights$analytic[ids])
  expect_equal(b$fits[[j]]$case_weights, unname(f$data_info$weights$analytic[ids] * b$plan$counts[ids, j]))
})

test_that("fixed and automatic regularization policies are explicit", {
  f <- bootstrap_fixture("ridge", lambda = .17)
  b <- cda_bootstrap(f, R = 4, seed = 11)
  expect_equal(b$fit_spec$lambda, .17)
  expect_true(any(b$replicate_log$success))
  expect_equal(b$replicate_log$lambda[b$replicate_log$success], rep(.17, b$successful_R))
  s <- bootstrap_fixture("shrinkage")
  a <- cda_bootstrap(s, R = 3, seed = 12)
  c <- cda_bootstrap(s, R = 3, seed = 12, tuning = "fixed")
  expect_null(a$fit_spec$lambda)
  expect_equal(c$fit_spec$lambda, s$regularization$lambda)
  expect_identical(a$plan$counts, c$plan$counts)
})

test_that("cluster plans preserve complete units and reject incompatible schemes", {
  f <- bootstrap_fixture()
  block <- rep(seq_len(50), 3)
  b <- cda_bootstrap(f, R = 5, scheme = "cluster", cluster = block, seed = 42)
  expect_equal(unname(b$plan$counts[1:50, ]), unname(b$plan$counts[51:100, ]))
  expect_equal(unname(b$plan$counts[1:50, ]), unname(b$plan$counts[101:150, ]))
  expect_error(cda_bootstrap(f, R = 2, scheme = "stratified_cluster", cluster = block), "exactly one group")
  nested <- rep(seq_len(30), each = 5)
  d <- cda_bootstrap(f, R = 5, scheme = "stratified_cluster", cluster = nested, seed = 42)
  for (z in levels(f$group)) expect_equal(unname(colSums(d$plan$counts[f$group == z, , drop = FALSE])), rep(50, 5))
  expect_error(cda_bootstrap(bootstrap_fixture(frequency = rep(2, 150)), R = 2, scheme = "cluster", cluster = block), "non-unit frequencies")
})

test_that("failures are retained and no replacement replicate is generated", {
  f <- cda(y = matrix(c(0, 1, 4, 5), ncol = 1), group = factor(rep(c("a", "b"), each = 2)), method = "classical")
  expect_warning(b <- cda_bootstrap(f, R = 100, scheme = "ordinary", seed = 20), "refits retained")
  expect_gt(b$failures_R, 0)
  expect_equal(length(b$fits), 100)
  expect_equal(nrow(b$replicate_log), 100)
  expect_true(all(vapply(b$fits[!b$replicate_log$success], is.null, logical(1))))
  expect_true(all(nzchar(b$replicate_log$reason[!b$replicate_log$success])))
})

test_that("input guards and compact output are explicit", {
  f <- bootstrap_fixture()
  expect_error(cda_bootstrap(f, R = 0), "positive integer")
  expect_error(cda_bootstrap(f, R = 2, cluster = rep(1, 150)), "only accepted")
  expect_error(cda_bootstrap(f, R = 2, scheme = "cluster", cluster = 1), "eligible fit row")
  expect_error(cda_bootstrap(f, R = 2, scheme = "cluster", cluster = rep(1, 150)), "two clusters")
  b <- cda_bootstrap(f, R = 4, seed = 32, keep_fits = FALSE)
  expect_null(b$fits)
  expect_length(b$spectra, 4)
  expect_equal(nrow(b$replicate_log), 4)
})

test_that("future dispatch uses the same precomputed plan", {
  skip_if_not_installed("future.apply")
  f <- bootstrap_fixture()
  a <- cda_bootstrap(f, R = 4, seed = 48)
  b <- cda_bootstrap(f, R = 4, seed = 48, parallel = TRUE)
  expect_identical(a$plan$counts, b$plan$counts)
  expect_equal(a$replicate_log, b$replicate_log)
})
