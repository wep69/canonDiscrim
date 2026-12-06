test_that("simple-axis matching corrects flips and permutations without changing fits", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  b <- cda_bootstrap(f,R=1,seed=17)
  b$fits[[1]] <- f
  b$fits[[1]]$canonical$coefficients <- sweep(f$canonical$coefficients[,2:1,drop=FALSE],2,c(-1,1),"*")
  raw <- b$fits[[1]]$canonical$coefficients
  a <- cda_bootstrap_align(b)
  expect_equal(a$alignment$axes$matched_dimension,2:1)
  expect_equal(a$alignment$axes$sign,c(1,-1))
  expect_true(all(a$alignment$axes$identifiable))
  expect_identical(a$fits[[1]]$canonical$coefficients,raw)
  expect_lt(a$alignment$subspace_diagnostics[[1]]$max_angle_deg,1e-4)
})
test_that("near-tie blocks and retained cutoff are identified", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  f$canonical$spectrum$table$eigenvalue[1:2] <- c(1,.99)
  b <- cda_bootstrap(f,R=1,seed=17)
  b$fits[[1]] <- f
  a <- cda_bootstrap_align(b)
  expect_true(all(a$alignment$axes$status=="near_tie"))
  expect_lt(a$alignment$block_diagnostics[[1]][[1]]$max_angle_deg,1e-4)
  f$canonical$coefficients <- f$canonical$coefficients[,1,drop=FALSE]
  expect_true(canonDiscrim:::.boot_root_blocks(f,.05)$boundary)
})
test_that("fixed metric subspace diagnostics ignore invertible internal basis changes", {
  A <- matrix(c(1,0,0,0,1,0),3,2)
  B <- A%*%matrix(c(2,1,-1,3),2,2)
  z <- canonDiscrim:::.boot_subspace(A,B)
  expect_lt(z$max_angle_deg,1e-4)
  expect_lt(z$projector_distance,1e-10)
  expect_equal(z$procrustes_basis,z$reference_basis,tolerance=1e-10)
})
test_that("bootstrap attribution agrees with the original for identical refits", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  b <- cda_bootstrap(f,R=3,seed=18)
  b$fits <- rep(list(f),3)
  a <- cda_bootstrap_importance(b,methods=c("coefficients","structure","drc","mahalanobis","shapley","subspace"))
  good <- is.finite(a$point$estimate)
  expect_equal(unname(a$estimates[good,1]),a$point$estimate[good],tolerance=1e-9)
  expect_equal(nrow(a$method_log),18)
  expect_false(anyDuplicated(a$keys)>0)
  expect_equal(nrow(a$pair_dictionary),3)
})
test_that("failed refits remain missing and no replacement is drawn", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  b <- cda_bootstrap(f,R=3,seed=18); b$fits[2] <- list(NULL)
  a <- cda_bootstrap_importance(b,"loss")
  expect_true(all(is.na(a$estimates[,2])))
  expect_true(all(a$method_log$reason[a$method_log$replicate_id=="B2"]=="fit_failed"))
  s <- cda_bootstrap_intervals(a,min_valid=2,min_fraction=1,min_tail=1,level=.5)
  expect_true(all(is.na(s$lower)))
  expect_true(all(s$R_requested==3))
})
test_that("pointwise intervals obey reference and replicate counts", {
  x <- structure(list(point=data.frame(estimate=c(2,4),lower=NA_real_,upper=NA_real_,interval_level=NA_real_,interval_method=NA_character_),
    estimates=rbind(1:5,c(1,2,NA,NA,NA)),requested_R=5,bootstrap_id="test"),class="cda_bootstrap_importance")
  s <- cda_bootstrap_intervals(x,level=.6,min_valid=2,min_fraction=.8,min_tail=1)
  expect_equal(s$lower[1],1.8); expect_equal(s$upper[1],4.2)
  expect_equal(s$bootstrap_se[1],sd(1:5)); expect_equal(s$bias[1],1)
  expect_true(is.na(s$lower[2])); expect_equal(s$R_valid,c(5,2))
  t <- cda_bootstrap_intervals(x,level=.6,method="basic",min_valid=2,min_fraction=.8,min_tail=1)
  expect_equal(t$lower[1],-.2); expect_equal(t$upper[1],2.2)
})
test_that("integrated API returns conditional intervals and checks fit identity", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  b <- cda_bootstrap(f,R=4,seed=20)
  s <- cda_importance(f,"loss",bootstrap=b)
  expect_true(all(s$R_requested==4)); expect_true(all(is.na(s$lower)))
  expect_error(cda_importance(cda(y=iris[,1:4],group=iris$Species,n_dims=1),"loss",bootstrap=b),"reference fit")
  expect_error(cda_bootstrap_align(cda_bootstrap(f,R=2,keep_fits=FALSE)),"keep_fits")
})
test_that("signed linear rows are reoriented but DRC magnitude is invariant", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  b <- cda_bootstrap(f,R=1,seed=16); b$fits[[1]] <- f
  b$fits[[1]]$canonical$coefficients[,1] <- -f$canonical$coefficients[,1]
  a <- cda_bootstrap_importance(b,c("coefficients","structure","drc"))
  good <- is.finite(a$point$estimate)
  expect_equal(unname(a$estimates[good,1]),a$point$estimate[good],tolerance=1e-9)
})
test_that("near-tie axis inference is withheld but global losses remain available", {
  f <- cda(y=iris[,1:4],group=iris$Species)
  f$canonical$spectrum$table$eigenvalue[1:2] <- c(1,.99)
  b <- cda_bootstrap(f,R=1,seed=16); b$fits[[1]] <- f
  a <- cda_bootstrap_importance(b,c("coefficients","loss"))
  expect_true(all(is.na(a$estimates[a$point$scope=="axis",1])))
  expect_true(all(is.finite(a$estimates[a$point$scope=="global",1])))
})
