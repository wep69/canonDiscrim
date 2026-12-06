#' Reusable centroid draws in a fixed or matched canonical coordinate system
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=20,seed=12)
#' # Case cda_bootstrap_centroids-01: Fixed reference axes
#' cda_bootstrap_centroids(b)
#' # Case cda_bootstrap_centroids-02: Refitted aligned axes
#' cda_bootstrap_centroids(b,coordinates="refitted")
#' # Case cda_bootstrap_centroids-03: One retained dimension
#' cda_bootstrap_centroids(b,dims=1L)
cda_bootstrap_centroids <- function(bootstrap,dims=c(1L,2L),coordinates=c("fixed","refitted"),gap_tol=.05,min_cosine=.7,match_margin=.05) {
  if(!inherits(bootstrap,"cda_bootstrap")||inherits(bootstrap$reference,"cda_term_fit")) stop("Use a one-way cda_bootstrap object; complex effect centroids are not defined.",call.=FALSE)
  coordinates<-match.arg(coordinates); f<-bootstrap$reference; A<-f$canonical$coefficients
  if(!is.numeric(dims)||!length(dims)||any(!is.finite(dims))||any(dims!=floor(dims))||any(dims<1|dims>ncol(A))||anyDuplicated(dims)) stop("Invalid available canonical dimensions.",call.=FALSE)
  dims<-as.integer(dims); C<-f$canonical$centroids[,dims,drop=FALSE]; lev<-rownames(C); N<-bootstrap$requested_R
  if(as.double(N)*nrow(C)*length(dims)>2e7) stop("Centroid draw array exceeds 20 million cells.",call.=FALSE)
  ids<-bootstrap$replicate_log$replicate_id
  out<-array(NA_real_,c(N,nrow(C),length(dims)),dimnames=list(ids,lev,colnames(C)))
  status<-matrix("unavailable",N,nrow(C),dimnames=list(ids,lev))
  if(coordinates=="fixed") {
    # No refit is needed: the target is the group mean projected on the
    # original coefficients and centered at the original overall mean.
    X<-sweep(f$X,2,f$means$overall,"-") %*% A[,dims,drop=FALSE]
    wr<-f$data_info$weights
    for(i in seq_len(N)) for(j in seq_along(lev)) {
      idx<-which(f$group==lev[j]); w<-bootstrap$plan$counts[idx,i]*wr$analytic[idx]
      if(sum(w)>0) {out[i,j,]<-colSums(X[idx,,drop=FALSE]*w)/sum(w); status[i,j]<-"ok"} else status[i,j]<-"empty_group"
    }
  } else {
    if(is.null(bootstrap$fits)) stop("Refitted coordinates require keep_fits=TRUE.",call.=FALSE)
    if(!isTRUE(bootstrap$aligned)) bootstrap<-cda_bootstrap_align(bootstrap,gap_tol,min_cosine,match_margin)
    for(i in seq_len(N)) {
      fb<-bootstrap$fits[[i]]; if(is.null(fb)) {status[i,]<-"fit_failed"; next}
      al<-bootstrap$alignment$axes[bootstrap$alignment$axes$replicate_id==ids[i],,drop=FALSE]
      al<-al[match(dims,al$dimension),,drop=FALSE]
      if(anyNA(al$identifiable)||!all(al$identifiable)) {status[i,]<-"joint_axes_unidentified"; next}
      if(!all(lev %in% rownames(fb$canonical$centroids))) {status[i,]<-"missing_group"; next}
      z<-sweep(fb$canonical$centroids[lev,al$matched_dimension,drop=FALSE],2,al$sign,"*")
      for(j in seq_along(lev)) if(all(is.finite(z[j,]))) {out[i,j,]<-z[j,]; status[i,j]<-"ok"}
    }
  }
  structure(list(reference_geometry=.geom_reference(f),reference=C,draws=out,status=status,dims=dims,coordinates=coordinates,requested_R=N,scheme=bootstrap$scheme,
    alignment=if(coordinates=="refitted") bootstrap$alignment else NULL,
    interpretation=if(coordinates=="fixed") "Fixed original axes and origin; conditional projection, no axis-estimation uncertainty." else "Refitted eigenvectors and replicate grand mean; sign/matching only, conditional on joint identifiability; no rotation of near ties."),class="cda_bootstrap_centroids")
}
# Unit circle/sphere coordinates. Ring/vertex indices are retained for future
# 2D paths and 3D wireframes; no implied triangulation or fake third axis.
.region_unit <- function(d,npoints) {
  theta<-seq(0,2*pi,length.out=npoints)
  if(d==2L) return(list(U=cbind(cos(theta),sin(theta)),ring=rep(1L,npoints),vertex=seq_len(npoints)))
  phi<-seq(0,pi,length.out=max(5L,ceiling(npoints/2)))
  grid<-expand.grid(vertex=seq_along(theta),ring=seq_along(phi)); t<-theta[grid$vertex]; a<-phi[grid$ring]
  list(U=cbind(sin(a)*cos(t),sin(a)*sin(t),cos(a)),ring=grid$ring,vertex=grid$vertex)
}
#' Approximate bootstrap centroid confidence-region geometry
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=20,seed=12)
#' z <- cda_bootstrap_centroids(b)
#' # Case cda_centroid_regions-01: Withheld region with too few draws
#' cda_centroid_regions(z) # withheld by default
#' # Case cda_centroid_regions-02: Illustrative elliptical region
#' cda_centroid_regions(z,level=.8,min_valid=10,min_tail=1)
#' # Case cda_centroid_regions-03: Illustrative radial region
#' cda_centroid_regions(z,shape="radial",level=.8,min_valid=10,min_tail=1)
#' # Three genuine canonical axes in a synthetic four-group example
#' set.seed(2026)
#' g <- factor(rep(LETTERS[1:4],each=20))
#' M <- rbind(c(0,0,0),c(4,0,0),c(0,3,0),c(0,0,2))
#' Y <- matrix(rnorm(240),80,3)+M[as.integer(g),]
#' colnames(Y) <- c("a","b","c")
#' f3 <- cda(y=Y,group=g)
#' z3 <- cda_bootstrap_centroids(cda_bootstrap(f3,R=30,seed=3),dims=1:3)
#' # Case cda_centroid_regions-04: Three-dimensional simulated region
#' cda_centroid_regions(z3,level=.8,min_valid=10,min_tail=1,npoints=11)$summary
cda_centroid_regions <- function(x,level=.95,shape=c("ellipsoid","radial"),min_valid=100L,min_fraction=.8,min_tail=5L,npoints=61L,tol=1e-10) {
  if(!inherits(x,"cda_bootstrap_centroids")) stop("Use cda_bootstrap_centroids().",call.=FALSE)
  shape<-match.arg(shape); .boot_gate(min_valid,min_fraction,level); .sscp_tol(tol)
  if(!is.numeric(min_tail)||length(min_tail)!=1L||!is.finite(min_tail)||min_tail<1||min_tail!=floor(min_tail)||
     !is.numeric(npoints)||length(npoints)!=1L||!is.finite(npoints)||npoints<5||npoints>361||npoints!=floor(npoints)) stop("Invalid min_tail or npoints (5 to 361).",call.=FALSE)
  C<-x$reference; d<-ncol(C); if(!d %in% c(2L,3L)) stop("Regions require two or three available dimensions.",call.=FALSE)
  unit<-.region_unit(d,npoints); N<-x$requested_R; lev<-rownames(C); paths<-vector("list",nrow(C)); matrices<-paths; summary<-paths
  for(j in seq_len(nrow(C))) {
    Z<-matrix(x$draws[,j,,drop=FALSE],ncol=d); good<-rowSums(is.finite(Z))==d; n<-sum(good)
    s<-data.frame(group=lev[j],R_requested=N,R_valid=n,valid_fraction=n/N,radius=NA_real_,empirical_fraction=NA_real_,status="insufficient_valid")
    if(.boot_ok(n,N,min_valid,min_fraction) && n*(1-level)+1e-12>=min_tail && n>d) {
      D<-sweep(Z[good,,drop=FALSE],2,C[j,],"-")
      M<-if(shape=="radial") diag(d) else stats::cov(D)
      scale<-max(abs(M)); e<-if(is.finite(scale)&&scale>0) eigen(M/scale,symmetric=TRUE) else NULL
      if(is.null(e)||min(e$values)<=tol*max(e$values)) s$status<-"singular_shape" else {
        # D is centered at the reference, not at the bootstrap mean.
        # Quantile of distances calibrates empirical inclusion, not coverage.
        lengths<-sqrt(rowSums(sweep(D%*%e$vectors,2,sqrt(e$values*scale),"/")^2))
        q<-as.numeric(stats::quantile(lengths,level,type=1,names=FALSE))
        if(is.finite(q)&&q>0) {
          B<-e$vectors%*%diag(sqrt(e$values*scale),d,d); coords<-sweep(q*unit$U%*%t(B),2,C[j,],"+")
          colnames(coords)<-paste0("axis",seq_len(d)); paths[[j]]<-data.frame(group=lev[j],ring=unit$ring,vertex=unit$vertex,coords)
          matrices[[j]]<-q^2*M; s$radius<-q; s$empirical_fraction<-mean(lengths<=q); s$status<-"ok"
        } else s$status<-"degenerate_radius"
      }
    }
    summary[[j]]<-s
  }
  names(matrices)<-lev; path<-do.call(rbind,paths)
  if(is.null(path)) {path<-data.frame(group=character(),ring=integer(),vertex=integer(),axis1=numeric(),axis2=numeric()); if(d==3L) path$axis3<-numeric()}
  structure(list(reference_geometry=x$reference_geometry,centers=C,summary=do.call(rbind,summary),path=path,shape_matrices=matrices,dims=x$dims,level=level,shape=shape,
    coordinates=x$coordinates,scheme=x$scheme,interpretation=paste(x$interpretation,"Reference-centered empirical bootstrap displacement region per group; approximate pointwise confidence geometry, not a data/prediction region or simultaneous test. Coverage not certified.")),class="cda_centroid_regions")
}
