# Agricultural design front end: independent experimental units, fixed effects.
#' Fit a multivariate agricultural experiment with explicit design checks
#' @param data Data frame with one row per independent experimental unit.
#' @param responses At least two numeric response column names.
#' @param treatments One or more categorical treatment column names.
#' @param design Completely randomized (CRD/DIC) or randomized complete block (RCBD/DBC).
#' @param block Block column for RCBD; fixed nuisance effect.
#' @param unit Optional unique experimental unit ID column.
#' @param interaction Include all treatment interactions (otherwise additive).
#' @param tol Rank tolerance.
#' @return cda_agri_fit object with model, cell counts, term mapping and audit.
#' @details No missing-value deletion, repeated units, split plots, random effects,
#' incomplete blocks or automatic tests of block-by-treatment interactions.
#' Treatment codes are converted to factors; sum contrasts are explicit.
#' @export
#' @examples
#' set.seed(41)
#' d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
#' d$unit <- seq_len(nrow(d))
#' d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
#' d$yield <- 5+3*(d$P=="high")+rnorm(nrow(d))
#'
#' # Case cda_agri_design-01: One-factor completely randomized example
#' cda_agri_design(d,c("height","yield"),"N",unit="unit")$audit
#'
#' # Case cda_agri_design-02: Complete factorial randomized blocks
#' cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block",unit="unit")$terms
#'
#' # Case cda_agri_design-03: Additive factorial model in simulated CRD
#' cda_agri_design(d,c("height","yield"),c("N","P"),interaction=FALSE)$terms
cda_agri_design <- function(data,responses,treatments,design=c("CRD","RCBD","DIC","DBC"),block=NULL,unit=NULL,interaction=TRUE,tol=1e-10) {
  design<-match.arg(design); design<-switch(design,DIC="CRD",DBC="RCBD",design)
  .sscp_tol(tol)
  if(!is.data.frame(data)||!nrow(data)||anyDuplicated(names(data))) stop("Use a nonempty data frame with unique columns.",call.=FALSE)
  valid_names<-function(z,n) is.character(z)&&length(z)>=n&&!anyNA(z)&&!anyDuplicated(z)&&all(nzchar(z))&&all(z%in%names(data))
  if(!valid_names(responses,2L)||!valid_names(treatments,1L)||length(treatments)>5L) stop("Select at least two responses and one to five treatment factors.",call.=FALSE)
  if(design=="RCBD"&&(!valid_names(block,1L)||length(block)!=1L)||design=="CRD"&&!is.null(block)) stop("RCBD requires exactly one block column; CRD does not use blocks.",call.=FALSE)
  if(!is.null(unit)&&(!valid_names(unit,1L)||length(unit)!=1L)) stop("Unit must name one experimental-unit column.",call.=FALSE)
  cols<-c(responses,treatments,block,unit)
  if(anyDuplicated(cols)||anyNA(data[,cols,drop=FALSE])) stop("Roles must be distinct and selected columns complete; no automatic deletion.",call.=FALSE)
  if(!all(vapply(data[responses],function(x)is.numeric(x)&&is.null(dim(x))&&all(is.finite(x)),logical(1)))) stop("Responses must be finite numeric vectors.",call.=FALSE)
  if(!is.null(unit)&&(!is.atomic(data[[unit]])||!is.null(dim(data[[unit]]))||anyDuplicated(data[[unit]]))) stop("Each experimental unit must occur exactly once.",call.=FALSE)
  if(!is.logical(interaction)||length(interaction)!=1L||is.na(interaction)) stop("interaction must be TRUE or FALSE.",call.=FALSE)
  as_factor<-function(x) {
    if(!is.atomic(x)||!is.null(dim(x))||is.numeric(x)&&any(!is.finite(x))) stop("Treatment/block codes must be finite atomic vectors.",call.=FALSE)
    f<-factor(x); if(nlevels(f)<2L) stop("Every treatment and block factor must have at least two levels.",call.=FALSE); f
  }
  factors<-lapply(data[treatments],as_factor); nf<-vapply(factors,nlevels,integer(1));
  if(prod(as.double(nf))>nrow(data)) stop("Not all treatment combinations can be observed.",call.=FALSE)
  if(design=="RCBD") {
    b<-as_factor(data[[block]]); if(prod(as.double(nf))*nlevels(b)!=nrow(data)) stop("RCBD requires exactly one unit per block and treatment combination.",call.=FALSE)
    counts<-do.call(table,c(unname(factors),list(b))); if(any(counts!=1L)) stop("RCBD requires exactly one unit per block and treatment combination.",call.=FALSE)
  } else {
    counts<-do.call(table,unname(factors)); if(any(counts==0L)) stop("Empty treatment combinations are outside this design interface.",call.=FALSE)
  }
  names(dimnames(counts))<-c(treatments,block)
  internal<-paste0(".tr",seq_along(treatments)); dat<-as.data.frame(stats::setNames(factors,internal)); dat$.Y<-I(as.matrix(data[responses])); colnames(dat$.Y)<-responses
  rhs<-paste(internal,collapse=if(interaction) " * " else " + ")
  if(design=="RCBD") {dat$.block<-b; rhs<-paste(".block +",rhs)}
  contrast_names<-c(internal,if(design=="RCBD") ".block")
  contrasts<-stats::setNames(lapply(dat[contrast_names],function(z) stats::contr.sum(levels(z))),contrast_names)
  f<-stats::as.formula(paste(".Y ~",rhs),env=baseenv())
  model<-stats::lm(f,data=dat,contrasts=contrasts,na.action=stats::na.fail)
  dm<-.term_design(model,tol)
  labels<-attr(stats::terms(model),"term.labels"); labels<-labels[labels!=".block"]
  mapping<-vapply(strsplit(labels,":",fixed=TRUE),function(x) paste(treatments[match(x,internal)],collapse=" : "),character(1))
  terms<-data.frame(term_id=seq_along(labels),term=mapping,model_term=labels,stringsAsFactors=FALSE)
  audit<-list(design=design,n=nrow(data),p=length(responses),residual_df=dm$df,balanced=length(unique(as.vector(counts)))==1L,unit_id=if(is.null(unit)) "not supplied; independence assumed" else unit,block=block,block_effect=if(design=="RCBD") "fixed additive" else "none",error="independent homoscedastic experimental-unit residuals",coding="sum contrasts",interaction=interaction,notes="Design labels do not establish randomization or independence; no mixed/repeated/split-plot model is fitted.")
  structure(list(model=model,terms=terms,cell_counts=counts,audit=audit,units=if(is.null(unit)) seq_len(nrow(data)) else data[[unit]],responses=responses,treatments=treatments,tol=tol),class="cda_agri_fit")
}

#' Analyze one agricultural treatment hypothesis using native CDA
#' @param x cda_agri_fit object.
#' @param term Integer term ID or exact displayed treatment term.
#' @param type Type II or III hypothesis; Type III uses sum contrasts.
#' @param n_dims Maximum retained dimensions.
#' @return Native cda_term_fit with agricultural design audit.
#' @export
#' @examples
#' set.seed(41)
#' d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
#' d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
#' d$yield <- 5+3*(d$P=="high")+2*(d$N=="high" & d$P=="high")+rnorm(nrow(d))
#' a <- cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block")
#'
#' # Case cda_agri_term-01: Nitrogen main effect
#' cda_agri_term(a,"N",type="II")$canonical$dimensions
#'
#' # Case cda_agri_term-02: Phosphorus conditional effect
#' cda_agri_term(a,"P",type="III")$canonical$dimensions
#'
#' # Case cda_agri_term-03: Nitrogen by phosphorus interaction
#' cda_importance(cda_agri_term(a,"N : P"),"drc")
cda_agri_term <- function(x,term,type=c("II","III"),n_dims=NULL) {
  if(!inherits(x,"cda_agri_fit")) stop("Use cda_agri_design() first.",call.=FALSE)
  type<-match.arg(type)
  if(length(term)!=1L||is.na(term)) stop("Select one treatment term.",call.=FALSE)
  ids<-if(is.character(term)) which(x$terms$term==term) else if(is.numeric(term)&&is.finite(term)&&term==floor(term)) which(x$terms$term_id==term) else integer()
  if(length(ids)!=1L) stop("Unknown or ambiguous treatment term; use term_id.",call.=FALSE)
  out<-cda_term(x$model,x$terms$model_term[ids],type=type,n_dims=n_dims,reference=FALSE,tol=x$tol)
  out$agriculture<-list(design=x$audit,term=x$terms[ids,,drop=FALSE],cell_counts=x$cell_counts)
  out
}
