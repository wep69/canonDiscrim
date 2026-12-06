# Phase 06A-C. Plot supplied estimands; never normalize across methods.
.graphics_theme <- function(base_size=11) {
  ggplot2::theme_minimal(base_size=base_size) +
    ggplot2::theme(panel.grid.minor=ggplot2::element_blank(),
      panel.grid.major.y=ggplot2::element_blank(),
      strip.text=ggplot2::element_text(face="bold",size=base_size*.82),
      plot.title=ggplot2::element_text(face="bold"),
      plot.caption=ggplot2::element_text(hjust=0,size=base_size*.8),
      axis.title=ggplot2::element_text(face="bold"),legend.position="bottom")
}
.graphics_dictionary <- function(x) {
  cols<-c("method_id","metric_id","scope","unit","dimension","contrast_id","weighting")
  if(!is.data.frame(x)||!nrow(x)||!all(c(cols,"fit_id","variable","estimate","rank")%in%names(x))||
     length(unique(x$fit_id))!=1L||anyNA(x$fit_id)||anyNA(x$variable)) stop("Use a nonempty importance table for one fit.",call.=FALSE)
  if(!is.numeric(x$estimate)||!is.numeric(x$rank)) stop("Estimates and ranks must be numeric.",call.=FALSE)
  z<-x; z$variable<-""; key<-.boot_importance_key(z); ids<-unique(key)
  if(anyDuplicated(data.frame(variable=x$variable,key=key))) stop("Duplicate variable/estimand rows.",call.=FALSE)
  d<-x[match(ids,key),cols,drop=FALSE]; d$column_id<-seq_along(ids)
  d$label<-vapply(seq_len(nrow(d)),function(i) {
    a<-d[i,]; extra<-c(if(!is.na(a$dimension)) paste("Can",a$dimension),
      if(!is.na(a$contrast_id)) paste("pair",a$contrast_id),if(!is.na(a$weighting)) as.character(a$weighting))
    paste0("[",i,"] ",a$method_id," / ",a$metric_id,"\n",paste(c(a$scope,a$unit,extra),collapse=" | "))
  },character(1))
  attr(d,"pair_dictionary")<-attr(x,"pair_dictionary")
  list(dictionary=d,id=match(key,ids))
}
.graphics_columns <- function(columns,n,max_columns=12L) {
  if(is.null(columns)) columns<-seq_len(n)
  if(!is.numeric(columns)||!length(columns)||anyNA(columns)||any(!is.finite(columns))||
     any(columns!=floor(columns))||any(columns<1|columns>n)||anyDuplicated(columns)) stop("Select distinct integer column IDs from the dictionary.",call.=FALSE)
  if(length(columns)>max_columns) stop("Too many panels; inspect the dictionary and select a smaller set of columns.",call.=FALSE)
  as.integer(columns)
}
.graphics_prepare <- function(x,columns,max_columns=12L) {
  g<-.graphics_dictionary(x); columns<-.graphics_columns(columns,nrow(g$dictionary),max_columns)
  # Keep first-appearance variable order across panels, not an ambiguous pooled ranking.
  v<-unique(as.character(x$variable)); keep<-g$id%in%columns; d<-x[keep,,drop=FALSE]
  d$column_id<-g$id[keep]; d$panel<-factor(d$column_id,levels=columns,labels=g$dictionary$label[columns]);
  d$variable<-factor(d$variable,levels=rev(v)); d$estimate[!is.finite(d$estimate)]<-NA_real_; d$rank[!is.finite(d$rank)]<-NA_real_
  list(data=d,dictionary=g$dictionary[columns,,drop=FALSE],rows=which(keep),variables=v)
}
.graphics_attach <- function(p,g) {attr(p,"cda_graphics_dictionary")<-g$dictionary; p}
.graphics_missing <- function(d,field="estimate") d[!is.finite(d[[field]]),,drop=FALSE]

#' List graphics estimands and their column IDs
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_graphics_catalog-01: Discrimination loss metadata
#' cda_graphics_catalog(cda_importance(f,"loss"))
#' # Case cda_graphics_catalog-02: DRC estimands
#' cda_graphics_catalog(cda_importance(f,"drc"))
#' # Case cda_graphics_catalog-03: Shapley metadata
#' cda_graphics_catalog(cda_importance(f,"shapley"))
cda_graphics_catalog <- function(x) {
  if(inherits(x,"cda_bootstrap_importance")) x<-x$point
  .graphics_dictionary(x)$dictionary
}

#' Plot method-specific point attribution without pooling scales
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_plot_importance-01: Loss point estimates
#' cda_plot_importance(cda_importance(f,"loss"))
#' # Case cda_plot_importance-02: DRC rank heatmap
#' cda_plot_importance(cda_importance(f,"drc"),"rank_heatmap",columns=1:4)
#' # Case cda_plot_importance-03: Shapley rank profile
#' cda_plot_importance(cda_importance(f,"shapley"),"rank_profile")
cda_plot_importance <- function(x,type=c("points","rank_heatmap","rank_profile"),columns=NULL,base_size=11) {
  type<-match.arg(type); g<-.graphics_prepare(x,columns,if(type=="points") 12L else 24L); d<-g$data
  if(type=="points") {
    p<-ggplot2::ggplot(d,ggplot2::aes(x=estimate,y=variable))+
      ggplot2::geom_vline(xintercept=0,colour="grey60",linewidth=.35)+
      ggplot2::geom_point(colour="#17678B",size=2.5,na.rm=TRUE)+
      ggplot2::geom_text(data=.graphics_missing(d),ggplot2::aes(x=0,label="NA"),colour="grey35",size=3)+
      ggplot2::facet_wrap(~panel,scales="free_x",ncol=2)+
      ggplot2::labs(title="Variable attribution",x="Estimate (units in panels)",y=NULL,
        caption="Separate x scales; signs and native units preserved. NA = undefined. No uncertainty intervals.")
  } else if(type=="rank_heatmap") {
    p<-ggplot2::ggplot(d,ggplot2::aes(x=panel,y=variable,fill=rank))+
      ggplot2::geom_tile(colour="white",linewidth=.3)+
      ggplot2::geom_text(ggplot2::aes(label=ifelse(is.na(rank),"NA",format(rank,trim=TRUE))),colour="#16212A",size=3)+
      ggplot2::scale_fill_gradient(low="#8BC6DC",high="#F3F4F5",na.value="#C7C7C7",name="Native rank")+
      ggplot2::labs(title="Variable ranking across estimands",x=NULL,y=NULL,
        caption="Rank 1 = highest under the native method rule; ties retained. Blank = row absent. Methods may target different quantities.")+
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=55,hjust=1))
  } else {
    if(any(table(d$panel)!=length(g$variables))) stop("Rank profiles require complete variable rows in every selected panel; use NA for undefined ranks.",call.=FALSE)
    p<-ggplot2::ggplot(d,ggplot2::aes(x=panel,y=rank,group=variable,colour=variable))+
      ggplot2::geom_line(linewidth=.5,na.rm=TRUE)+ggplot2::geom_point(size=2,na.rm=TRUE)+
      ggplot2::scale_y_reverse(breaks=sort(unique(d$rank[is.finite(d$rank)])))+
      ggplot2::scale_colour_viridis_d(option="D",end=.85)+
      ggplot2::labs(title="Rank profiles across estimands",x=NULL,y="Native rank",colour="Variable",
        caption="Missing ranks are not interpolated. Connected points compare ranks, not effect sizes.")+
      ggplot2::theme(axis.text.x=ggplot2::element_text(angle=55,hjust=1))
  }
  .graphics_attach(p+.graphics_theme(base_size),g)
}

#' Plot bootstrap attribution with pointwise intervals or empirical distributions
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=40,seed=11)
#' a <- cda_bootstrap_importance(b,"loss")
#' # Case cda_plot_bootstrap_importance-01: Forest plot
#' cda_plot_bootstrap_importance(a,level=.8,min_valid=20,min_tail=2)
#' # Case cda_plot_bootstrap_importance-02: Bootstrap distribution
#' cda_plot_bootstrap_importance(a,"distribution",columns=1,level=.8,min_valid=20,min_tail=2)
#' # Case cda_plot_bootstrap_importance-03: Insufficient-draw display
#' cda_plot_bootstrap_importance(a,columns=2) # interval withheld at defaults
cda_plot_bootstrap_importance <- function(x,type=c("forest","distribution"),columns=NULL,level=.95,
  method=c("percentile","basic","normal"),min_valid=100L,min_fraction=.8,min_tail=5L,base_size=11) {
  type<-match.arg(type); method<-match.arg(method)
  a<-cda_bootstrap_intervals(x,level,method,min_valid,min_fraction,min_tail)
  g<-.graphics_prepare(a,columns); d<-g$data
  good<-d$interval_status=="ok" & is.finite(d$lower) & is.finite(d$upper)
  # Count text remains in data and is shown in caption as a range per figure.
  counts<-paste0("Usable draws per estimand: ",min(d$R_valid),"-",max(d$R_valid)," / ",x$requested_R,". ",sum(!good)," intervals withheld.")
  p<-ggplot2::ggplot(d,ggplot2::aes(x=estimate,y=variable))+
    ggplot2::geom_vline(xintercept=0,colour="grey60",linewidth=.35)
  if(type=="forest") {
    p<-p+ggplot2::geom_segment(data=d[good,,drop=FALSE],ggplot2::aes(x=lower,xend=upper,yend=variable),colour="#17678B",linewidth=.7)+
      ggplot2::geom_point(ggplot2::aes(shape=interval_status=="ok"),colour="#17678B",size=2.5,na.rm=TRUE)+
      ggplot2::scale_shape_manual(values=c(`TRUE`=16,`FALSE`=1),name="Interval available")+
      ggplot2::labs(title="Bootstrap variable attribution",subtitle=paste0(100*level,"% pointwise ",method," intervals (conditional on usable draws)"),
        caption=paste(counts,"Not simultaneous; coverage not certified. Open point = interval withheld. No endpoint clipping."))
  } else {
    # Only display distributions passing the same explicit minimum-count gate.
    ids<-which(good); ncell<-as.double(length(ids))*x$requested_R
    if(ncell>2e6) stop("Distribution plot exceeds 2 million cells; select fewer columns.",call.=FALSE)
    draws<-d[rep(ids,each=x$requested_R),c("variable","panel","column_id"),drop=FALSE]
    draws$draw<-as.vector(t(x$estimates[g$rows[ids],,drop=FALSE])); draws<-draws[is.finite(draws$draw),,drop=FALSE]
    p<-p+ggplot2::geom_boxplot(data=draws,ggplot2::aes(x=draw,y=variable),inherit.aes=FALSE,
      orientation="y",fill="#DCEBF0",colour="#17678B",outlier.alpha=.35,width=.55)+
      ggplot2::geom_point(ggplot2::aes(shape=interval_status=="ok"),colour="#B34D22",size=2.5,na.rm=TRUE)+
      ggplot2::scale_shape_manual(values=c(`TRUE`=16,`FALSE`=1),name="Distribution eligible")+
      ggplot2::labs(title="Bootstrap distributions of attribution",subtitle="Boxes summarize empirical draws; orange points are reference estimates",
        caption=paste(counts,"Boxes are not confidence intervals; draws are conditional on usable refits."))
  }
  p<-p+ggplot2::geom_text(data=.graphics_missing(d),ggplot2::aes(x=0,label="NA"),colour="grey35",size=3)+
    ggplot2::facet_wrap(~panel,scales="free_x",ncol=2)+ggplot2::labs(x="Estimate (units in panels)",y=NULL)+.graphics_theme(base_size)
  .graphics_attach(p,g)
}

#' Plot descriptive bootstrap rank or selection summaries
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' b <- cda_bootstrap(f,R=30,seed=11)
#' a <- cda_bootstrap_importance(b,"loss")
#' r <- cda_rank_stability(a,top_k=2,min_valid=15)
#' # Case cda_plot_rank_stability-01: Top-k probability
#' cda_plot_rank_stability(r,columns=1)
#' # Case cda_plot_rank_stability-02: Rank distribution
#' cda_plot_rank_stability(r,"rank",columns=1:2)
#' s <- cda_stable_selection(a,1,"top_k",top_k=2,min_valid=15)
#' # Case cda_plot_rank_stability-03: Selection frequency
#' cda_plot_rank_stability(s,"selection")
cda_plot_rank_stability <- function(x,type=c("top_k","rank","selection"),columns=NULL,base_size=11) {
  type<-match.arg(type); d<-x$table; dict<-x$columns
  field<-switch(type,top_k="prob_top_k",rank="median_rank",selection="frequency")
  if(!is.data.frame(d)||!is.data.frame(dict)||!all(c("variable","column_id","R_valid","R_requested","status",field)%in%names(d))||
    !"column_id"%in%names(dict)||anyDuplicated(dict$column_id)) stop("Use the corresponding rank stability or stable selection result.",call.=FALSE)
  available<-unique(d$column_id); if(is.null(columns)) columns<-available
  if(!is.numeric(columns)||anyNA(columns)||!length(columns)||anyDuplicated(columns)||!all(columns%in%available)||length(columns)>12L) stop("Choose up to 12 available column IDs.",call.=FALSE)
  d<-d[d$column_id%in%columns,,drop=FALSE]; dd<-dict[match(columns,dict$column_id),,drop=FALSE]
  if(anyNA(dd$column_id)) stop("Missing dictionary entries.",call.=FALSE)
  labels<-paste0("[",dd$column_id,"] ",dd$method_id," / ",dd$metric_id,"\n",dd$scope," | ",dd$unit,
    ifelse(is.na(dd$dimension),"",paste0(" | Can ",dd$dimension)),ifelse(is.na(dd$contrast_id),"",paste0(" | pair ",dd$contrast_id)),ifelse(is.na(dd$weighting),"",paste0(" | ",dd$weighting)))
  d$panel<-factor(d$column_id,levels=columns,labels=labels); d$variable<-factor(d$variable,levels=rev(unique(d$variable)))
  d$value<-d[[field]]; d$value[d$status!="ok"]<-NA_real_
  p<-ggplot2::ggplot(d,ggplot2::aes(x=value,y=variable))
  if(type=="rank") {
    if(!all(c("rank_lower","rank_upper")%in%names(d))) stop("Rank quantiles are unavailable.",call.=FALSE)
    p<-p+ggplot2::geom_segment(data=d[is.finite(d$value),,drop=FALSE],ggplot2::aes(x=rank_lower,xend=rank_upper,yend=variable),colour="#17678B",linewidth=.65)+
      ggplot2::scale_x_reverse(breaks=seq_along(levels(d$variable)))
    label<-"Median rank and empirical quantiles"; sub<-"Rank quantiles are descriptive, not population-rank confidence intervals."
  } else {
    p<-p+ggplot2::scale_x_continuous(limits=c(0,1),breaks=seq(0,1,.25),labels=function(v) paste0(round(100*v),"%"))
    if(type=="selection") p<-p+ggplot2::geom_vline(xintercept=x$probability,linetype=2,colour="#B34D22")
    label<-if(type=="top_k") paste0("Probability of Top-",x$top_k) else "Selection frequency"
    sub<-"Complete eligible draws only; inclusive ties for Top-k. No false-positive control guarantee."
  }
  p<-p+ggplot2::geom_point(size=2.5,colour="#17678B",na.rm=TRUE)+
    ggplot2::geom_text(data=d[!is.finite(d$value),,drop=FALSE],ggplot2::aes(x=if(type=="rank") 1 else 0,label="NA"),size=3,colour="grey35")+
    ggplot2::facet_wrap(~panel,ncol=2)+ggplot2::labs(title=label,x=label,y=NULL,
      caption=paste(sub,paste0("Usable draws: ",min(d$R_valid),"-",max(d$R_valid)," / ",max(d$R_requested),"; NA = withheld.")))+.graphics_theme(base_size)
  attr(p,"cda_graphics_dictionary")<-dd; p
}

#' Visualize observed or fitted hypothesis and error matrices
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_matrix_plot-01: Annotated classical scatter
#' cda_matrix_plot(f,annotate=TRUE)
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_matrix_plot-02: Fitted correlations
#' cda_matrix_plot(r,"fitted","correlation")
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_matrix_plot-03: Effect-specific and global total scatter
#' cda_matrix_plot(cda_term(m,"Species",reference=FALSE),matrices=c("H","E","T","T_effect"))
cda_matrix_plot <- function(fit,geometry=c("observed","fitted"),scale=c("total_diagonal","raw","correlation"),
  matrices=NULL,annotate=FALSE,base_size=11) {
  geometry<-match.arg(geometry); scale<-match.arg(scale); ss<-cda_sscp(fit); o<-ss$observed; g<-ss$geometry
  term<-inherits(fit,"cda_term_fit")
  if(geometry=="observed") {
    M<-list(H=o$H,E=o$E,T=o$T)
    if(term) M<-c(M,list(H_model=o$H_model,T_effect=o$T_effect))
    M<-Filter(Negate(is.null),M)
    source<-if(!is.null(fit$complex_design)) "Selected stratum H/E; raw descriptive T is a distinct geometry." else if(term) "Selected hypothesis H; global observed T (H_model + E), not H + E." else "Observed empirical SSCP (T = H + E)."
  } else {
    if(is.null(g$H)||is.null(g$E)) stop("No fitted H/E geometry is available.",call.=FALSE)
    M<-list(H=g$H,E=g$E,H_plus_E=g$H+g$E); source<-"Fitted H/E geometry; H_plus_E is not necessarily observed T."
  }
  if(is.null(matrices)) matrices<-names(M)
  if(!is.character(matrices)||!length(matrices)||anyNA(matrices)||anyDuplicated(matrices)||!all(matrices%in%names(M))) stop("Choose named matrices available in this geometry.",call.=FALSE)
  M<-M[matrices]; v<-colnames(o$T); if(is.null(v)) v<-fit$data_info$variable_names
  if(is.null(v)) v<-paste0("V",seq_len(nrow(o$T)))
  if(anyDuplicated(v)||length(v)!=nrow(o$T)) stop("Invalid variable names.",call.=FALSE)
  convert<-function(A) {
    if(!is.matrix(A)||!identical(dim(A),dim(o$T))||any(!is.finite(A))) stop("Invalid SSCP matrix.",call.=FALSE)
    if(scale=="raw") return(A)
    s<-if(scale=="correlation") diag(A) else diag(o$T)
    sd<-sqrt(ifelse(s>0,s,NA_real_)); B<-A/outer(sd,sd); B[!is.finite(B)]<-NA_real_; B
  }
  d<-do.call(rbind,lapply(names(M),function(n) {
    A<-convert(M[[n]]); data.frame(row=rep(v,times=length(v)),column=rep(v,each=length(v)),matrix_id=n,value=as.vector(A),raw_value=as.vector(M[[n]]))
  }))
  d$row<-factor(d$row,levels=rev(v)); d$column<-factor(d$column,levels=v); d$matrix_id<-factor(d$matrix_id,levels=matrices)
  L<-if(scale=="correlation") 1 else max(c(0,abs(d$value[is.finite(d$value)]))); if(L==0) L<-1
  if(scale=="correlation" && any(abs(d$value)>1+1e-8,na.rm=TRUE)) stop("Matrix entries violate correlation bounds.",call.=FALSE)
  if(scale=="correlation") d$value<-pmax(-1,pmin(1,d$value)) # roundoff only after bound check
  scale_note<-switch(scale,total_diagonal="Common congruence scaling by sqrt(diag(observed T)); comparable across panels.",raw="Raw SSCP entries; different variable pairs can have different product units.",correlation="Each matrix scaled by its own diagonal; comparable structure, NOT magnitude. Zero/nonpositive diagonals are NA.")
  p<-ggplot2::ggplot(d,ggplot2::aes(x=column,y=row,fill=value))+
    ggplot2::geom_tile(colour="white",linewidth=.25)+ggplot2::coord_fixed()+ggplot2::facet_wrap(~matrix_id,ncol=2)+
    ggplot2::scale_fill_gradient2(low="#B34D22",mid="#F7F7F7",high="#17678B",midpoint=0,limits=c(-L,L),na.value="#BDBDBD",name=scale)+
    ggplot2::labs(title="Hypothesis, error and total scatter",subtitle=source,x=NULL,y=NULL,caption=paste(scale_note,"Gray = undefined. Descriptive matrix entries, not significance tests."))+
    .graphics_theme(base_size)+ggplot2::theme(panel.grid=ggplot2::element_blank(),axis.text.x=ggplot2::element_text(angle=55,hjust=1))
  if(isTRUE(annotate)) {
    if(length(v)>15L) stop("Numeric annotations are limited to 15 variables.",call.=FALSE)
    d$cell_label<-ifelse(is.na(d$value),"NA",formatC(d$value,digits=2,format="g"))
    d$label_colour<-ifelse(!is.na(d$value)&abs(d$value)>.65*L,"white","#16212A")
    p<-p+ggplot2::geom_text(data=d,ggplot2::aes(label=cell_label,colour=label_colour),size=2.8)+ggplot2::scale_colour_identity()
  }
  attr(p,"cda_matrix_metadata")<-list(geometry=geometry,scale=scale,matrices=matrices,source=source,limits=c(-L,L)); p
}
