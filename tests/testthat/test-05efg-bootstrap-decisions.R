.boot_decision_fixture <- function() {
  a<-data.frame(variable=rep(c("a","b","c"),2),method_id=rep(c("normalized_square","total_drc"),each=3),metric_id="total",scope="axis",unit=rep(c("fraction","dimensionless_magnitude"),each=3),dimension=1L,contrast_id=NA_character_,weighting=NA_character_,estimate=c(.5,.3,.2,.5,.4,.1),rank=rep(1:3,2))
  e<-cbind(a$estimate,c(.4,.4,.2,.5,.4,.1),c(.1,.6,.3,.1,.4,.5),c(NA,.7,.3,.5,.4,.1))
  r<-cbind(a$rank,c(1,1,3,1,2,3),c(3,1,2,3,2,1),c(NA,1,2,1,2,3))
  structure(list(point=a,estimates=e,ranks=r,requested_R=4L,bootstrap_id="fixture"),class="cda_bootstrap_importance")
}
test_that("complete blocks and inclusive competition ties determine top-k",{
  x<-.boot_decision_fixture(); z<-cda_rank_stability(x,top_k=1,min_valid=2,min_fraction=.75)$table
  expect_equal(z$R_valid,c(rep(3L,3),rep(4L,3)))
  expect_equal(z$prob_top_k[1:3],c(2/3,2/3,0))
  expect_true(all(is.na(cda_rank_stability(x,min_valid=2,min_fraction=1)$table$prob_top_k[1:3])))
  expect_equal(z$median_rank[1:3],c(1,1,3))
})
test_that("paired agreement excludes incomplete and constant ranks",{
  x<-.boot_decision_fixture(); z<-cda_rank_agreement_bootstrap(x,1,2,min_valid=2,min_fraction=.75)
  expect_equal(z$summary$R_valid,3); expect_equal(z$replicates$agreement[1],1)
  expect_true(is.na(z$replicates$agreement[4]))
  x$ranks[4:6,2]<-1; z<-cda_rank_agreement_bootstrap(x,1,2,min_valid=2,min_fraction=.5)
  expect_equal(z$summary$R_valid,2)
})
test_that("selection gates and cumulative ties do not normalize negative allocations",{
  x<-.boot_decision_fixture(); s<-cda_stable_selection(x,1,"cumulative",target=.4,min_valid=2,min_fraction=.75,probability=.6)
  expect_equal(s$table$frequency,c(2/3,2/3,0)); expect_equal(s$table$selected,c(TRUE,TRUE,FALSE))
  expect_error(cda_stable_selection(x,2,"cumulative"),"additive")
  x$estimates[1:3,3]<-c(-.2,.8,.4); s<-cda_stable_selection(x,1,"cumulative",min_valid=2,min_fraction=.5)
  expect_equal(s$table$R_valid,rep(2L,3)); expect_true(all(is.na(s$selected_draws[,3])))
  t<-cda_stable_selection(x,1,"threshold",threshold=.2,direction="absolute",min_valid=2,min_fraction=.75)
  expect_equal(t$table$frequency[1],1)
})
test_that("fixed centroid draws agree with explicit frequency expansion and require no refits",{
  f<-cda(y=iris[,1:4],group=iris$Species); b<-cda_bootstrap(f,R=5,seed=3,keep_fits=FALSE)
  z<-cda_bootstrap_centroids(b); i<-which(f$group==levels(f$group)[1]); ind<-rep(i,b$plan$counts[i,1])
  expect_equal(unname(z$draws[1,1,]),unname(colMeans(f$canonical$scores[ind,1:2,drop=FALSE])))
  expect_error(cda_bootstrap_centroids(b,coordinates="refitted"),"keep_fits")
  expect_error(cda_bootstrap_centroids(b,dims=1:3),"dimensions")
})
test_that("refitted centroid draws are jointly matched and reject ambiguous axes",{
  f<-cda(y=iris[,1:4],group=iris$Species); b<-cda_bootstrap(f,R=2,seed=3); b$fits<-list(f,f)
  z<-cda_bootstrap_centroids(b,coordinates="refitted")
  expect_equal(unname(z$draws[1,,]),unname(f$canonical$centroids))
  b$fits[[2]]$canonical$spectrum$table$eigenvalue[1:2]<-c(1,.99)
  z<-cda_bootstrap_centroids(b,coordinates="refitted")
  expect_true(all(is.na(z$draws[2,,])))
})
test_that("ellipsoid boundary satisfies quadratic form, rank deficiency is explicit",{
  for(d in 2:3) {
    set.seed(44); C<-matrix(seq_len(d),1,dimnames=list("G",paste0("Can",seq_len(d))))
    A<-matrix(rnorm(300*d),300,d); Z<-sweep(A,2,C[1,],"+")
    x<-structure(list(reference=C,draws=array(Z,c(300,1,d)),requested_R=300L,dims=seq_len(d),coordinates="fixed",scheme="stratified",interpretation="fixture"),class="cda_bootstrap_centroids")
    r<-cda_centroid_regions(x,npoints=21); expect_equal(r$summary$status,"ok")
    D<-sweep(as.matrix(r$path[paste0("axis",seq_len(d))]),2,C[1,],"-")
    expect_equal(rowSums((D%*%solve(r$shape_matrices[[1]]))*D),rep(1,nrow(D)),tolerance=1e-8)
    expect_gte(r$summary$empirical_fraction,.95)
    x$draws[,,d]<-x$draws[,,1]; expect_equal(cda_centroid_regions(x)$summary$status,"singular_shape")
    expect_equal(cda_centroid_regions(x,shape="radial")$summary$status,"ok")
  }
})
test_that("region validity counts exclude whole incomplete centroid vectors",{
  f<-cda(y=iris[,1:4],group=iris$Species); b<-cda_bootstrap(f,R=20,seed=3)
  z<-cda_bootstrap_centroids(b); z$draws[1:6,1,1]<-NA_real_
  r<-cda_centroid_regions(z,level=.8,min_valid=10,min_fraction=.8,min_tail=1)
  expect_equal(r$summary$R_valid,c(14,20,20)); expect_equal(r$summary$status[1],"insufficient_valid")
  expect_false(rownames(z$reference)[1] %in% r$path$group)
})
test_that("legacy RMS scores use reference standard deviations",{
  f<-cda(y=iris[,1:4],group=iris$Species); b<-cda_stability(f,R=10,seed=5)
  s<-cda_select(f,method="stability",stability=b)$ranking
  expect_true(all(s$criterion=="bootstrap_rms_reference_standardized_coefficient"))
  expect_true(all(is.finite(s$score)))
  expect_error(cda_select(cda(y=iris[,1:4],group=iris$Species,n_dims=1),method="stability",stability=b),"same reference")
})
test_that("native three-dimensional bootstrap centroid regions use real axes",{
  set.seed(2026); g<-factor(rep(LETTERS[1:4],each=20)); M<-rbind(c(0,0,0),c(4,0,0),c(0,3,0),c(0,0,2)); Y<-matrix(rnorm(240),80,3)+M[as.integer(g),]; colnames(Y)<-c("a","b","c")
  f<-cda(y=Y,group=g); expect_equal(ncol(f$canonical$coefficients),3L)
  z<-cda_bootstrap_centroids(cda_bootstrap(f,R=30,seed=3),dims=1:3)
  r<-cda_centroid_regions(z,level=.8,min_valid=10,min_tail=1,npoints=11)
  expect_true(all(r$summary$status=="ok")); expect_true("axis3" %in% names(r$path)); expect_equal(nrow(r$centers),4L)
})
