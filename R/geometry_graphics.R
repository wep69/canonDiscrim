# Native HE and score geometry. No significance calibration is implied.
.geom_dims <- function(dims,n,allowed=c(2L,3L)) {
  if(!is.numeric(dims)||!length(dims)%in%allowed||any(!is.finite(dims))||
     any(dims!=floor(dims))||any(dims<1|dims>n)||anyDuplicated(dims))
    stop("Select distinct available dimension indices of the requested length.",call.=FALSE)
  as.integer(dims)
}
.geom_resolution <- function(npoints) {
  if(!is.numeric(npoints)||length(npoints)!=1L||!is.finite(npoints)||npoints!=floor(npoints)||npoints<17||npoints>181)
    stop("'npoints' must be an integer from 17 to 181.",call.=FALSE)
  as.integer(npoints)
}
.geom_eigen <- function(M,tol) {
  z<-.sscp_matrix_diagnostic(M,tol)
  if(!z$positive_semidefinite) stop("Projected scatter is not positive semidefinite.",call.=FALSE)
  sc<-max(abs(M)); if(sc==0) sc<-1
  e<-eigen(.sym(M/sc),symmetric=TRUE); v<-e$values
  v[v<=tol*max(abs(v))]<-0
  list(v=v*sc,Q=e$vectors,rank=sum(v>0))
}
# Each 3D ring has an independent path ID; include meridians as well as parallels.
.geom_wire <- function(M,center,npoints,tol) {
  d<-ncol(M); e<-.geom_eigen(M,tol); theta<-seq(0,2*pi,length.out=npoints)
  if(d==2L) {U<-cbind(cos(theta),sin(theta)); ring<-rep(1L,npoints)} else {
    ph<-seq(0,pi,length.out=9L)
    rings<-lapply(ph,function(a)cbind(sin(a)*cos(theta),sin(a)*sin(theta),rep(cos(a),npoints)))
    rings<-c(rings,lapply(seq(0,pi,length.out=7L)[-7L],function(a)cbind(cos(a)*sin(theta),sin(a)*sin(theta),cos(theta))))
    U<-do.call(rbind,rings); ring<-rep(seq_along(rings),each=npoints)
  }
  B<-sweep(e$Q,2,sqrt(e$v),"*"); Z<-sweep(U%*%t(B),2,center,"+")
  colnames(Z)<-paste0("axis",seq_len(d))
  list(path=data.frame(ring=ring,vertex=rep(seq_len(npoints),length.out=nrow(Z)),Z),rank=e$rank)
}
#' Native projected hypothesis and error geometry
#' @param fit Native classical, ridge, shrinkage or term/contrast CDA fit.
#' @param dims Two or three distinct indices in the chosen space.
#' @param space Canonical directions or original response coordinates.
#' @param geometry Observed or fitted scatter pair.
#' @param whiten Apply symmetric inverse square root of projected E/df to both matrices.
#' @param npoints Number of vertices per curve (17 to 181).
#' @param tol Relative spectral tolerance.
#' @return List with projection, projected SSCP, shape matrices, paths, ranks and labels.
#' @details Both H and E are divided by residual df. The origin is zero; shapes have
#' unit radius in their own metric, not probability or evidence scaling. Singular
#' shapes collapse without invented thickness. Whitening requires positive definite E.
#' @references \url{https://friendly.github.io/heplots/articles/HE_manova.html}
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_he_geometry-01: Canonical H/E
#' cda_he_geometry(f)$ranks
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_he_geometry-02: Fitted whitened ridge
#' cda_he_geometry(r,geometry="fitted",whiten=TRUE)$shape
#' # Case cda_he_geometry-03: Three original response coordinates
#' cda_he_geometry(f,1:3,space="response")$ranks
cda_he_geometry <- function(fit,dims=c(1L,2L),space=c("canonical","response"),
  geometry=c("observed","fitted"),whiten=FALSE,npoints=73L,tol=1e-10) {
  g<-.importance_geometry(fit); ss<-cda_sscp(fit); .sscp_tol(tol); npoints<-.geom_resolution(npoints)
  space<-match.arg(space); geometry<-match.arg(geometry)
  if(!is.logical(whiten)||length(whiten)!=1L||is.na(whiten)) stop("'whiten' must be TRUE or FALSE.",call.=FALSE)
  A<-g$A
  if(space=="response") {A<-diag(nrow(A)); dimnames(A)<-list(rownames(g$A),rownames(g$A))}
  dims<-.geom_dims(dims,ncol(A)); B<-A[,dims,drop=FALSE]; labels<-colnames(B)
  pair<-if(geometry=="observed") ss$observed else ss$geometry
  df<-ss$observed$nominal_df_within
  if(length(df)!=1L||!is.finite(df)||df<=0) stop("Positive nominal residual df required.",call.=FALSE)
  project<-function(M) .sym(crossprod(B,M%*%B))
  if(whiten) {
    ee<-.geom_eigen(project(pair$E)/df,tol)
    if(ee$rank!=length(dims)) stop("Cannot whiten singular projected error geometry.",call.=FALSE)
    W<-sweep(ee$Q,2,1/sqrt(ee$v),"*")%*%t(ee$Q)
    B<-B%*%W; labels<-paste0("Whitened ",labels)
  }
  colnames(B)<-labels
  P<-list(H=project(pair$H),E=project(pair$E)); shape<-lapply(P,function(M) M/df)
  paths<-lapply(shape,.geom_wire,center=rep(0,length(dims)),npoints=npoints,tol=tol)
  path<-do.call(rbind,lapply(names(paths),function(nm) data.frame(component=nm,paths[[nm]]$path)))
  rownames(path)<-NULL
  structure(list(projection=B,sscp=P,shape=shape,path=path,ranks=vapply(paths,`[[`,integer(1),"rank"),
    dims=dims,labels=labels,space=space,geometry=geometry,whiten=whiten,df_error=df,method=g$method,
    hypothesis=if(g$term) fit$hypothesis$id else "group",scale="H/dfE and E/dfE; unit metric radius",
    interpretation="Descriptive HE geometry centered at zero; no significance, confidence or prediction boundary."),class="cda_he_geometry")
}
#' Plot native two-dimensional HE geometry
#' @param x Output of cda_he_geometry with two dimensions.
#' @param base_size Base font size.
#' @return ggplot object with native equal-aspect coordinates.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_plot_he-01: Canonical plot
#' cda_plot_he(cda_he_geometry(f))
#' # Case cda_plot_he-02: Original response coordinates
#' cda_plot_he(cda_he_geometry(f,c(1,3),space="response"))
#' # Case cda_plot_he-03: Whitened geometry
#' cda_plot_he(cda_he_geometry(f,whiten=TRUE))
cda_plot_he <- function(x,base_size=11) {
  if(!inherits(x,"cda_he_geometry")||length(x$dims)!=2L) stop("Supply two-dimensional cda_he_geometry().",call.=FALSE)
  ggplot2::ggplot(x$path,ggplot2::aes(x=axis1,y=axis2,colour=component,linetype=component))+
    ggplot2::geom_hline(yintercept=0,colour="grey85",linewidth=.3)+ggplot2::geom_vline(xintercept=0,colour="grey85",linewidth=.3)+
    ggplot2::geom_path(linewidth=.9)+ggplot2::geom_point(data=data.frame(axis1=0,axis2=0),inherit.aes=FALSE,ggplot2::aes(x=axis1,y=axis2),size=1.5)+
    ggplot2::scale_colour_manual(values=c(H="#C44E52",E="#17678B"))+
    ggplot2::scale_linetype_manual(values=c(H="solid",E="dashed"))+
    ggplot2::coord_equal()+.graphics_theme(base_size)+
    ggplot2::labs(title=paste("HE geometry:",x$hypothesis),subtitle=paste(x$method,x$geometry,"scatter |",x$scale),
      x=x$labels[1],y=x$labels[2],colour="SSCP",linetype="SSCP",caption=x$interpretation)
}
.geom_plotly_rings <- function(p,path,name,colour,dash="solid",legendgroup=name) {
  # NA breaks avoid a trace per ring and accidental bridges.
  z<-do.call(rbind,lapply(split(path,path$ring),function(a) rbind(a[,c("axis1","axis2","axis3")],data.frame(axis1=NA_real_,axis2=NA_real_,axis3=NA_real_))))
  plotly::add_trace(p,data=z,x=~axis1,y=~axis2,z=~axis3,type="scatter3d",mode="lines",
    line=list(color=colour,dash=dash,width=3),name=name,legendgroup=legendgroup,inherit=FALSE,connectgaps=FALSE,hoverinfo="name")
}
.geom_scene <- function(labels) list(xaxis=list(title=labels[1]),yaxis=list(title=labels[2]),zaxis=list(title=labels[3]),aspectmode="data")
#' Plot native three-dimensional HE geometry
#' @param x Output of cda_he_geometry with three dimensions.
#' @return Plotly widget with separate H and E wireframes; requires plotly.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' if(requireNamespace("plotly",quietly=TRUE)) {
#' # Case cda_plot_he3d-01: Original response coordinates
#' cda_plot_he3d(cda_he_geometry(f,1:3,space="response"))
#' # Case cda_plot_he3d-02: Whitened alternative coordinates
#' cda_plot_he3d(cda_he_geometry(f,2:4,space="response",whiten=TRUE))
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_plot_he3d-03: Fitted ridge geometry
#' cda_plot_he3d(cda_he_geometry(r,1:3,space="response",geometry="fitted"))
#' }
cda_plot_he3d <- function(x) {
  if(!inherits(x,"cda_he_geometry")||length(x$dims)!=3L) stop("Supply three-dimensional cda_he_geometry().",call.=FALSE)
  .stop_if_missing_pkg("plotly","3D HE graphics")
  p<-plotly::plot_ly()
  for(nm in c("E","H")) p<-.geom_plotly_rings(p,x$path[x$path$component==nm,,drop=FALSE],nm,if(nm=="E") "#17678B" else "#C44E52",if(nm=="E") "dash" else "solid")
  plotly::layout(p,scene=.geom_scene(x$labels),title=list(text=paste0("HE geometry: ",x$hypothesis,"<br><sup>",x$geometry," | ",x$scale," | descriptive only</sup>")))
}
# Identity is checked against original observations, weights, directions and origin,
# not merely against the group labels or the number of rows.
.geom_reference <- function(fit) list(X=fit$X,group=fit$group,case_weights=fit$case_weights,
  A=fit$canonical$coefficients,origin=fit$means$overall,centroids=fit$canonical$centroids)
#' Prepare canonical score, centroid and structure-vector coordinates
#' @param fit Native one-way or term CDA fit.
#' @param dims Two or three distinct retained canonical dimensions.
#' @param metric Scatter metric for structure correlations.
#' @param vector_scale Positive display multiplier; NULL derives a common scalar.
#' @param regions Optional cda_centroid_regions output from the same reference fit and axes.
#' @return List of scores, observed centroids, correlations and display vectors, regions and labels.
#' @details Vectors are scaled correlations, not coefficient loadings or physical units.
#' Term fits have no adjusted group centroids. No fake third axis is constructed.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_score_geometry-01: Default structural vectors
#' cda_score_geometry(f)$vectors
#' # Case cda_score_geometry-02: Within vectors with alternative scale
#' cda_score_geometry(f,metric="within",vector_scale=2)$vectors
#' # Case cda_score_geometry-03: Ridge centroid coordinates
#' cda_score_geometry(cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2))$centroids
cda_score_geometry <- function(fit,dims=c(1L,2L),metric=c("total","within","between","fitted_within","effect_total"),vector_scale=NULL,regions=NULL) {
  g<-.importance_geometry(fit); metric<-match.arg(metric); dims<-.geom_dims(dims,ncol(g$A)); d<-length(dims)
  S<-fit$canonical$scores[,dims,drop=FALSE]; labs<-colnames(S); cols<-paste0("axis",seq_len(d)); colnames(S)<-cols
  if(any(!is.finite(S))) stop("Nonfinite score coordinates.",call.=FALSE)
  group<-if(g$term) rep("Observations",nrow(S)) else as.character(fit$group)
  scores<-data.frame(observation=seq_len(nrow(S)),group=group,S,stringsAsFactors=FALSE)
  C<-if(g$term) matrix(numeric(),0,d) else fit$canonical$centroids[,dims,drop=FALSE]
  groups<-if(g$term) character() else rownames(C); colnames(C)<-cols
  centroids<-data.frame(group=groups,C,stringsAsFactors=FALSE)
  R<-.importance_components(g$mats[[metric]],g$A[,dims,drop=FALSE])$correlation
  if(is.null(vector_scale)) {span<-max(sqrt(rowSums(S^2))); vector_scale<-if(span>0) .65*span else 1}
  if(!is.numeric(vector_scale)||length(vector_scale)!=1L||!is.finite(vector_scale)||vector_scale<=0) stop("Positive finite vector_scale required.",call.=FALSE)
  V<-R*vector_scale; colnames(V)<-cols; colnames(R)<-labs
  vectors<-data.frame(variable=rownames(g$A),V,stringsAsFactors=FALSE)
  ok<-rowSums(is.finite(V))==d; vectors$status<-ifelse(ok,"ok","undefined")
  if(!is.null(regions)) {
    if(g$term||!inherits(regions,"cda_centroid_regions")||!identical(regions$dims,dims)||
      is.null(regions$reference_geometry)||!identical(regions$reference_geometry,.geom_reference(fit)))
      stop("Regions must originate from this fit and identical ordered axes; recompute older region objects.",call.=FALSE)
  }
  structure(list(scores=scores,centroids=centroids,vectors=vectors,correlations=R,metric=metric,vector_scale=vector_scale,
    regions=regions,dims=dims,labels=labs,method=g$method,term=g$term,
    interpretation="Structure vectors are correlations multiplied by a common display scalar; not an exact biplot factorization or contribution fractions."),class="cda_score_geometry")
}
#' Canonical score biplot or triplot with structure vectors and centroids
#' @param x Output of cda_score_geometry (2D or 3D).
#' @param show_scores,show_centroids,show_vectors Logical layer switches.
#' @param base_size Font size for the two-dimensional plot.
#' @return ggplot (2D) or plotly widget (3D).
#' @details Optional bootstrap centroid regions are approximate and conditional on
#' their construction. They are not observation dispersion or simultaneous regions.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_plot_triplot-01: Two-dimensional scores and vectors
#' cda_plot_triplot(cda_score_geometry(f))
#' # Case cda_plot_triplot-02: Centroids without scores
#' cda_plot_triplot(cda_score_geometry(f,metric="within"),show_scores=FALSE)
#' set.seed(42)
#' X <- matrix(rnorm(240),60,4); g <- factor(rep(1:4,each=15))
#' X[,1:3] <- X[,1:3]+diag(4)[as.integer(g),1:3]*4
#' if(requireNamespace("plotly",quietly=TRUE)) {
#' # Case cda_plot_triplot-03: Three-dimensional synthetic groups
#' cda_plot_triplot(cda_score_geometry(cda(y=X,group=g),1:3))
#' }
cda_plot_triplot <- function(x,show_scores=TRUE,show_centroids=TRUE,show_vectors=TRUE,base_size=11) {
  if(!inherits(x,"cda_score_geometry")) stop("Use cda_score_geometry().",call.=FALSE)
  s<-x$scores; c<-x$centroids; v<-x$vectors[x$vectors$status=="ok",,drop=FALSE]; r<-x$regions
  note<-paste0("Structure: ",x$metric,"; vector multiplier = ",format(x$vector_scale,digits=3),". ",sum(x$vectors$status!="ok")," undefined vectors omitted.",
    if(!is.null(r)) paste0(" Bootstrap centroid regions: ",r$coordinates,", nominal ",100*r$level,"%; ",sum(r$summary$status!="ok")," withheld; coverage not certified.") else "")
  if(length(x$dims)==2L) {
    p<-ggplot2::ggplot()+ggplot2::geom_hline(yintercept=0,colour="grey90")+ggplot2::geom_vline(xintercept=0,colour="grey90")
    if(isTRUE(show_scores)) p<-p+ggplot2::geom_point(data=s,ggplot2::aes(x=axis1,y=axis2,colour=group),alpha=.55,size=1.6)
    if(!is.null(r)&&nrow(r$path)) p<-p+ggplot2::geom_path(data=r$path,ggplot2::aes(x=axis1,y=axis2,group=group,colour=group),linewidth=.7,linetype="dashed")
    if(isTRUE(show_centroids)&&nrow(c)) p<-p+ggplot2::geom_point(data=c,ggplot2::aes(x=axis1,y=axis2,colour=group),shape=18,size=3.6)+ggplot2::geom_text(data=c,ggplot2::aes(x=axis1,y=axis2,label=group,colour=group),vjust=-.8,size=3)
    if(isTRUE(show_vectors)&&nrow(v)) p<-p+ggplot2::geom_segment(data=v,ggplot2::aes(x=0,y=0,xend=axis1,yend=axis2),arrow=grid::arrow(length=grid::unit(.14,"cm")),linewidth=.5)+ggplot2::geom_text(data=v,ggplot2::aes(x=axis1,y=axis2,label=variable),vjust=-.5,size=3)
    return(p+ggplot2::coord_equal()+ggplot2::scale_colour_viridis_d(end=.85)+.graphics_theme(base_size)+ggplot2::labs(title="Canonical score geometry",subtitle=note,x=x$labels[1],y=x$labels[2],colour="Group",caption=x$interpretation))
  }
  .stop_if_missing_pkg("plotly","3D canonical score graphics"); p<-plotly::plot_ly()
  lev<-unique(s$group); pal<-stats::setNames(grDevices::hcl.colors(length(lev),"Dark 3"),lev)
  for(lv in lev) {
    a<-s[s$group==lv,,drop=FALSE]; b<-c[c$group==lv,,drop=FALSE]
    if(isTRUE(show_scores)) p<-plotly::add_trace(p,data=a,x=~axis1,y=~axis2,z=~axis3,type="scatter3d",mode="markers",marker=list(color=pal[[lv]],size=3,opacity=.6),name=lv,legendgroup=lv,inherit=FALSE,text=~paste("Row",observation),hoverinfo="text")
    if(isTRUE(show_centroids)&&nrow(b)) p<-plotly::add_trace(p,data=b,x=~axis1,y=~axis2,z=~axis3,type="scatter3d",mode="markers+text",marker=list(color=pal[[lv]],size=7,symbol="diamond"),text=~group,name=paste(lv,"centroid"),legendgroup=lv,inherit=FALSE)
    if(!is.null(r)&&any(r$path$group==lv)) p<-.geom_plotly_rings(p,r$path[r$path$group==lv,,drop=FALSE],paste(lv,"bootstrap region"),pal[[lv]],"dash",lv)
  }
  if(isTRUE(show_vectors)&&nrow(v)) for(i in seq_len(nrow(v))) {
    a<-data.frame(axis1=c(0,v$axis1[i]),axis2=c(0,v$axis2[i]),axis3=c(0,v$axis3[i]),label=c("",v$variable[i]))
    p<-plotly::add_trace(p,data=a,x=~axis1,y=~axis2,z=~axis3,type="scatter3d",mode="lines+markers+text",marker=list(size=c(0,3),color="#303030"),line=list(color="#303030",width=3),text=~label,name=v$variable[i],legendgroup="Structure vectors",inherit=FALSE)
  }
  plotly::layout(p,scene=.geom_scene(x$labels),title=list(text=paste0("Canonical score geometry<br><sup>",note,"</sup>")))
}
