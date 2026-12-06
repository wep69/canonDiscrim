# Explicit estimand filters; interactive views never recompute ranks.
.graphic_escape <- function(x) {
  x<-as.character(x); x[is.na(x)]<-"NA"
  for(i in seq_along(c("&","<",">",'"',"'"))) x<-gsub(c("&","<",">",'"',"'")[i],c("&amp;","&lt;","&gt;","&quot;","&#39;")[i],x,fixed=TRUE)
  x
}
#' Filter and inspect attribution estimates in an interactive plot
#' @param x Long importance table, including optional bootstrap intervals.
#' @param columns Estimand column IDs from cda_graphics_catalog().
#' @param variables Optional exact variable names; ranks are not recomputed.
#' @param source Plotly source identifier.
#' @return Plotly widget with one active estimand at a time and metadata.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' a <- cda_importance(f,"drc")
#' if(requireNamespace("plotly",quietly=TRUE)) {
#'   # Case cda_plot_interactive_importance-01: One estimand
#'   cda_plot_interactive_importance(a,columns=1)
#'   # Case cda_plot_interactive_importance-02: Two estimands
#'   cda_plot_interactive_importance(a,columns=1:2)
#'   # Case cda_plot_interactive_importance-03: Selected response
#'   cda_plot_interactive_importance(a,columns=1,variables="Petal.Length")
#' }
cda_plot_interactive_importance <- function(x,columns=NULL,variables=NULL,source="importance") {
  .stop_if_missing_pkg("plotly","interactive attribution")
  g<-.graphics_prepare(x,columns,24L); d<-g$data; dd<-g$dictionary
  if(!is.null(variables)) {
    if(!is.character(variables)||!length(variables)||anyNA(variables)||anyDuplicated(variables)||!all(variables%in%as.character(d$variable))) stop("Select distinct available variable names.",call.=FALSE)
    d<-d[as.character(d$variable)%in%variables,,drop=FALSE]
  }
  d$variable<-as.character(d$variable)
  p<-plotly::plot_ly(source=source); buttons<-vector("list",nrow(dd))
  labels<-.graphic_escape(gsub("\n"," | ",dd$label,fixed=TRUE))
  for(i in seq_len(nrow(dd))) {
    z<-d[d$column_id==dd$column_id[i],,drop=FALSE]
    if(!nrow(z)) stop("A selected estimand has no rows after filtering.",call.=FALSE)
    ok<-is.finite(z$estimate); z$display<-ifelse(ok,z$estimate,0)
    z$symbol<-ifelse(ok,"circle","x"); z$colour<-ifelse(ok,"#17678B","#777777")
    iv<-rep("Not supplied",nrow(z))
    if(all(c("lower","upper")%in%names(z))) {
      valid<-is.finite(z$lower)&is.finite(z$upper)&z$lower<=z$upper
      iv<-ifelse(valid,paste0("[",format(z$lower,digits=5),", ",format(z$upper,digits=5),"]"),"Unavailable")
    }
    extra<-rep("",nrow(z))
    for(k in intersect(c("interval_method","interval_level","R_valid","R_requested","status","reason"),names(z))) extra<-paste0(extra,"<br>",k,": ",.graphic_escape(z[[k]]))
    z$hover<-paste0(.graphic_escape(z$variable),"<br>",labels[i],"<br>Estimate: ",ifelse(ok,format(z$estimate,digits=6),"Undefined (x marker at zero)"),"<br>Native rank: ",.graphic_escape(z$rank),"<br>Pointwise interval: ",.graphic_escape(iv),extra)
    p<-plotly::add_trace(p,data=z,x=~display,y=~variable,type="scatter",mode="markers",text=~hover,hoverinfo="text",name=labels[i],marker=list(symbol=z$symbol,color=z$colour,size=9),visible=i==1L,showlegend=FALSE,inherit=FALSE)
    buttons[[i]]<-list(method="update",label=labels[i],args=list(list(visible=seq_len(nrow(dd))==i),list(xaxis=list(title=labels[i],autorange=TRUE,zeroline=TRUE),yaxis=list(title="Variable",autorange=TRUE,type="category"))))
  }
  p<-plotly::layout(p,title=list(text="Variable attribution (native units)<br><sup>Ranks unchanged by filters; x at zero = undefined; intervals in hover only</sup>"),xaxis=list(title=labels[1],zeroline=TRUE),yaxis=list(title="Variable",type="category"),updatemenus=list(list(type="dropdown",active=0,x=0,y=1.18,buttons=buttons)),margin=list(t=125,l=110))
  attr(p,"cda_graphics_dictionary")<-dd; p
}

#' Export a scientific figure with explicit device and output settings
#' @param plot ggplot or plotly object. Plotly is supported for HTML only.
#' @param file New output file, extension pdf, svg, png, tiff, tif or html.
#' @param width,height Static dimensions in inches.
#' @param dpi Raster resolution in dots per inch.
#' @param background Static device background colour.
#' @return Invisible one-row manifest with path, bytes, format and settings.
#' @details Existing files are never overwritten. HTML requires htmlwidgets and
#' Pandoc for self-contained output. Static 3D widget export is not supported.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' p <- cda_plot_importance(cda_importance(f,"drc"),columns=1)
#' \donttest{
#' # Case cda_export_figure-01: Vector PDF
#' cda_export_figure(p,tempfile(fileext=".pdf"))
#' # Case cda_export_figure-02: Raster PNG at 300 dpi
#' if(capabilities("png")) cda_export_figure(p,tempfile(fileext=".png"),dpi=300)
#' # Case cda_export_figure-03: Vector SVG
#' if(capabilities("cairo")) cda_export_figure(p,tempfile(fileext=".svg"))
#' }
cda_export_figure <- function(plot,file,width=7,height=5,dpi=300,background="white") {
  if(!is.character(file)||length(file)!=1L||is.na(file)||!nzchar(file)) stop("Supply one output filename.",call.=FALSE)
  file<-path.expand(file); ext<-tolower(tools::file_ext(file)); formats<-c("pdf","svg","png","tiff","tif","html")
  if(!ext%in%formats||!dir.exists(dirname(file))||file.exists(file)) stop("Choose a supported extension in an existing directory and a new filename.",call.=FALSE)
  html<-ext=="html"
  if(html&&!inherits(plot,"plotly")||!html&&!inherits(plot,"ggplot")) stop("HTML requires plotly; static formats require ggplot.",call.=FALSE)
  if(!is.numeric(width)||length(width)!=1L||!is.finite(width)||width<=0||!is.numeric(height)||length(height)!=1L||!is.finite(height)||height<=0||!is.numeric(dpi)||length(dpi)!=1L||!is.finite(dpi)||dpi<=0) stop("Dimensions and dpi must be finite positive scalars.",call.=FALSE)
  if(!html&&ext%in%c("png","tiff","tif")&&width*height*dpi^2>1e8) stop("Raster output exceeds 100 million pixels.",call.=FALSE)
  if(!is.character(background)||length(background)!=1L||is.na(background)) stop("Supply one background colour.",call.=FALSE)
  grDevices::col2rgb(background,alpha=TRUE)
  tmp<-tempfile(pattern=".cda-export-",tmpdir=dirname(file),fileext=paste0(".",ext)); on.exit(unlink(c(tmp,sub("[.]html$","_files",tmp)),recursive=TRUE),add=TRUE)
  if(html) {
    .stop_if_missing_pkg("htmlwidgets","HTML export"); .stop_if_missing_pkg("rmarkdown","self-contained HTML export")
    if(!rmarkdown::pandoc_available()) stop("Pandoc is required for self-contained HTML export.",call.=FALSE)
    htmlwidgets::saveWidget(plot,tmp,selfcontained=TRUE)
  } else {
    if(ext=="svg"&&!capabilities("cairo")) stop("SVG export requires Cairo support in this R build.",call.=FALSE)
    switch(ext,pdf=grDevices::pdf(tmp,width=width,height=height,bg=background,useDingbats=FALSE),
      svg=grDevices::svg(tmp,width=width,height=height,bg=background),
      png=grDevices::png(tmp,width=width,height=height,units="in",res=dpi,bg=background),
      tiff=grDevices::tiff(tmp,width=width,height=height,units="in",res=dpi,bg=background,compression="lzw"),
      tif=grDevices::tiff(tmp,width=width,height=height,units="in",res=dpi,bg=background,compression="lzw"))
    dev<-grDevices::dev.cur()
    tryCatch(print(plot),finally=grDevices::dev.off(dev))
  }
  if(!file.exists(tmp)||is.na(file.info(tmp)$size)||file.info(tmp)$size<=0) stop("Export produced no valid-sized file.",call.=FALSE)
  if(!file.copy(tmp,file,overwrite=FALSE)) stop("Could not create output file; existing files are not overwritten.",call.=FALSE)
  invisible(data.frame(path=normalizePath(file,winslash="/"),bytes=file.info(file)$size,format=ext,width_in=if(html) NA_real_ else width,height_in=if(html) NA_real_ else height,dpi=if(ext%in%c("png","tiff","tif")) dpi else NA_real_,selfcontained=html,stringsAsFactors=FALSE))
}
