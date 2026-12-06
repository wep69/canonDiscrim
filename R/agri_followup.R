# Equal-cell marginal means from the fitted design, never raw group centroids.
.agri_grid <- function(x) {
  if(!inherits(x,"cda_agri_fit")) stop("Use cda_agri_design() first.",call.=FALSE)
  d <- .term_design(x$model,x$tol)
  nm <- paste0(".tr",seq_along(x$treatments))
  lev <- x$model$xlevels[nm]
  cells <- do.call(expand.grid,c(lev,list(KEEP.OUT.ATTRS=FALSE,stringsAsFactors=FALSE)))
  for(j in nm) cells[[j]] <- factor(cells[[j]],levels=lev[[j]])
  k <- nrow(cells); ids <- paste0("cell_",seq_len(k))
  nd <- cells
  if(x$audit$design=="RCBD") {
    bl <- x$model$xlevels[[".block"]]
    nd <- cells[rep(seq_len(k),times=length(bl)),,drop=FALSE]
    nd$.block <- factor(rep(bl,each=k),levels=bl)
  }
  M <- stats::model.matrix(stats::delete.response(stats::terms(x$model)),nd,
                           contrasts.arg=x$model$contrasts,xlev=x$model$xlevels)
  M <- M[,colnames(d$X),drop=FALSE]
  G <- if(nrow(M)==k) M else rowsum(M,rep(seq_len(k),times=nrow(M)/k),reorder=FALSE)/(nrow(M)/k)
  rownames(G) <- ids
  cells <- stats::setNames(cells,x$treatments)
  # cell_id is reserved in the output, not in the user's data.
  names(cells) <- paste0("treatment_",seq_along(x$treatments))
  cells <- data.frame(cell_id=ids,cells,check.names=FALSE,stringsAsFactors=FALSE)
  Z <- forwardsolve(t(qr.R(d$qr)),t(G[,d$qr$pivot,drop=FALSE]))
  V <- crossprod(Z); dimnames(V) <- list(ids,ids)
  list(d=d,grid=cells,G=G,V=V,factor_names=stats::setNames(x$treatments,names(cells)[-1L]))
}

#' Adjusted treatment means and projected centroids
#' @param x Agricultural design fit.
#' @param fit Optional native term or contrast fit from the identical model.
#' @param level Pointwise confidence level for response means.
#' @param by NULL for all cells, or treatment names retained in equal-cell marginal means.
#' @return Grid, adjusted response means, covariance multiplier and optional projected centroids.
#' @details Equal block weights; model-based pointwise t intervals for responses only.
#' Projected centroids use the same grand-mean origin as native term scores;
#' fitted canonical directions are treated as fixed for descriptive projection.
#' No simultaneous or unconditional canonical intervals are produced.
#' @export
#' @examples
#' set.seed(41)
#' d <- expand.grid(N=c("low","high"),P=c("low","high"),block=1:8)
#' d$height <- 10+2*(d$N=="high")+rnorm(nrow(d))
#' d$yield <- 5+3*(d$P=="high")+2*(d$N=="high" & d$P=="high")+rnorm(nrow(d))
#' a <- cda_agri_design(d,c("height","yield"),c("N","P"),"RCBD",block="block")
#'
#' # Case cda_agri_means-01: Adjusted means for all treatment cells
#' cda_agri_means(a)$means
#'
#' # Case cda_agri_means-02: Marginal nitrogen means with equal cell weights
#' cda_agri_means(a,by="N")$means
#'
#' # Case cda_agri_means-03: Adjusted centroids projected on the interaction axes
#' cda_agri_means(a,fit=cda_agri_term(a,"N : P"))$centroids
cda_agri_means <- function(x,fit=NULL,level=.95,by=NULL) {
  if(!is.numeric(level)||length(level)!=1L||!is.finite(level)||level<=0||level>=1) stop("level must be in (0,1).",call.=FALSE)
  g <- .agri_grid(x); d <- g$d
  if(!is.null(by)) {
    if(!is.character(by)||anyNA(by)||anyDuplicated(by)||!all(by%in%x$treatments)) stop("by must contain distinct treatment names.",call.=FALSE)
    cols <- names(g$factor_names)[match(by,unname(g$factor_names))]
    ix <- if(length(cols)) do.call(interaction,c(unname(lapply(g$grid[cols],as.integer)),list(drop=TRUE,lex.order=TRUE))) else factor(rep("grand",nrow(g$grid)))
    groups <- split(seq_len(nrow(g$grid)),ix); W <- matrix(0,length(groups),nrow(g$grid))
    for(i in seq_along(groups)) W[i,groups[[i]]] <- 1/length(groups[[i]])
    ids <- paste0("margin_",seq_along(groups)); rownames(W) <- ids
    g$G <- W %*% g$G; g$V <- W %*% g$V %*% t(W)
    g$grid <- data.frame(cell_id=ids,g$grid[vapply(groups,function(z) z[1L],integer(1)),cols,drop=FALSE],row.names=NULL)
    g$factor_names <- g$factor_names[cols]
  }
  mu <- g$G %*% qr.coef(d$qr,d$Y); colnames(mu) <- colnames(d$Y)
  S <- d$E/d$df; se <- sqrt(outer(diag(g$V),diag(S)))
  crit <- stats::qt((1+level)/2,d$df)
  tab <- data.frame(cell_id=rep(rownames(mu),times=ncol(mu)),response=rep(colnames(mu),each=nrow(mu)),
                    estimate=as.vector(mu),se=as.vector(se),lower=as.vector(mu-crit*se),upper=as.vector(mu+crit*se),df=d$df,level=level)
  C <- NULL
  if(!is.null(fit)) {
    if(!inherits(fit,"cda_term_fit")) stop("fit must be a native term or contrast fit.",call.=FALSE)
    fd <- .term_design(fit$model,x$tol)
    if(!identical(fd$X,d$X)||!identical(fd$Y,d$Y)) stop("Canonical fit must use the identical fitted model and observations.",call.=FALSE)
    C <- sweep(mu,2,colMeans(d$Y),"-") %*% fit$canonical$coefficients
  }
  structure(list(grid=g$grid,factor_names=g$factor_names,means=tab,mean_matrix=mu,
    covariance_multiplier=g$V,residual_covariance=S,design_rows=g$G,centroids=C,
    interpretation="Equal-block adjusted means; requested margins weight treatment cells equally; response intervals are pointwise. Projected centroids are descriptive with estimated axes held fixed."),class="cda_agri_means")
}

#' Canonical analysis of contrasts among adjusted treatment cells
#' @param x Agricultural design fit.
#' @param weights Named numeric vector or matrix of independent contrast rows;
#' columns must match all cell IDs from cda_agri_means(x)$grid.
#' @param n_dims Maximum retained canonical dimensions.
#' @return Native term fit with contrast weights and adjusted-cell audit.
#' @details Rows must sum to zero; the tested hypothesis is C G B = 0.
#' @export
#' @examples
#' a <- cda_agri_design(iris,names(iris)[1:4],"Species")
#' # Case cda_agri_contrast-01: First pair
#' cda_agri_contrast(a,setNames(c(1,-1,0),paste0("cell_",1:3)))$hypothesis
#' # Case cda_agri_contrast-02: Second pair
#' cda_agri_contrast(a,setNames(c(1,0,-1),paste0("cell_",1:3)))$canonical$dimensions
#' C <- rbind(c(1,-1,0),c(0,1,-1)); colnames(C) <- paste0("cell_",1:3)
#' # Case cda_agri_contrast-03: Joint contrasts
#' cda_agri_contrast(a,C)$hypothesis$df
cda_agri_contrast <- function(x,weights,n_dims=NULL) {
  g <- .agri_grid(x); ids <- rownames(g$G)
  if(is.numeric(weights)&&is.null(dim(weights))) weights <- matrix(weights,nrow=1L,dimnames=list(NULL,names(weights)))
  if(!is.matrix(weights)||!is.numeric(weights)||!nrow(weights)||ncol(weights)!=length(ids)||
     any(!is.finite(weights))||anyDuplicated(colnames(weights))||!setequal(colnames(weights),ids)) stop("Supply finite contrast rows named with all cell IDs.",call.=FALSE)
  C <- weights[,ids,drop=FALSE]
  if(any(rowSums(abs(C))==0)||any(abs(rowSums(C))>x$tol*rowSums(abs(C)))) stop("Every contrast row must be nonzero and sum to zero.",call.=FALSE)
  L <- C %*% g$G
  out <- cda_contrast(x$model,L,n_dims=n_dims,tol=x$tol)
  out$agriculture <- list(design=x$audit,cell_counts=x$cell_counts,grid=g$grid,factor_names=g$factor_names,weights=C,estimand="adjusted cell-mean contrast")
  out
}

#' Polynomial contrasts at actual quantitative treatment levels
#' @param x Agricultural design fit.
#' @param factor Name of a treatment factor.
#' @param scores Named finite distinct numeric doses, named by factor levels.
#' @param degree One or more distinct polynomial degrees (1 to number of levels minus one).
#' @param n_dims Maximum retained canonical dimensions.
#' @return Native term fit for equal-cell marginal polynomial contrasts.
#' @details Orthogonal polynomials are defined over the supplied dose values with
#' equal level weights, not the observed sample frequencies; tests of multiple rows
#' are joint. These are marginal contrasts, not tests of interaction-specific slopes.
#' @export
#' @examples
#' set.seed(13)
#' d <- expand.grid(dose=c(0,20,60),rep=1:12)
#' d$height <- 10+.2*d$dose+rnorm(nrow(d))
#' d$biomass <- 2+.12*d$dose-.001*d$dose^2+rnorm(nrow(d))
#' a <- cda_agri_design(d,c("height","biomass"),"dose")
#' scores <- c("0"=0,"20"=20,"60"=60)
#'
#' # Case cda_agri_trend-01: Linear contrast using actual simulated dose spacing
#' cda_agri_trend(a,"dose",scores,1)$hypothesis
#'
#' # Case cda_agri_trend-02: Quadratic contrast
#' cda_agri_trend(a,"dose",scores,2)$hypothesis
#'
#' # Case cda_agri_trend-03: Joint linear and quadratic hypothesis
#' cda_agri_trend(a,"dose",scores,1:2)$hypothesis
cda_agri_trend <- function(x,factor,scores,degree=1L,n_dims=NULL) {
  g <- .agri_grid(x)
  j <- match(factor,x$treatments)
  if(length(factor)!=1L||is.na(j)) stop("Choose one treatment factor.",call.=FALSE)
  f <- g$grid[[j+1L]]; lev <- levels(f); k <- length(lev)
  if(!is.numeric(scores)||length(scores)!=k||any(!is.finite(scores))||anyDuplicated(scores)||anyDuplicated(names(scores))||!setequal(names(scores),lev)) stop("Provide distinct numeric doses named by all factor levels.",call.=FALSE)
  if(!is.numeric(degree)||!length(degree)||any(!is.finite(degree))||any(degree!=floor(degree)|degree<1|degree>=k)||anyDuplicated(degree)) stop("Invalid polynomial degree(s).",call.=FALSE)
  P <- stats::poly(unname(scores[lev]),degree=max(degree))[,degree,drop=FALSE]
  i <- match(as.character(f),lev); counts <- tabulate(i,nbins=k)
  C <- t(P[i,,drop=FALSE]/counts[i]); rownames(C) <- paste0("degree_",degree); colnames(C) <- g$grid$cell_id
  out <- cda_agri_contrast(x,C,n_dims)
  out$agriculture$trend <- list(factor=factor,scores=scores[lev],degree=degree,weighting="equal treatment cells")
  out
}

.agri_global <- function(x) {
  d <- .term_design(x$model,x$tol)
  a <- attr(d$X,"assign"); lab <- attr(stats::terms(x$model),"term.labels")
  keep <- a==0L | a %in% which(lab==".block")
  q0 <- qr(d$X[,keep,drop=FALSE],tol=x$tol)
  list(d=d,q0=q0,hdf=d$qr$rank-q0$rank)
}
.agri_global_HE <- function(g,Y) {
  list(H=crossprod(qr.fitted(g$d$qr,Y)-qr.fitted(g$q0,Y)),E=crossprod(qr.resid(g$d$qr,Y)))
}
.agri_stat <- function(H,E,statistic,tol) {
  v <- .importance_criteria(H,E,tol)
  unname(v[switch(statistic,Pillai="pillai_loss",Wilks="wilks_partial",`Hotelling-Lawley`="hotelling_lawley_loss",Roy="roy_loss")])
}

#' Classical or simulated multivariate inference for agricultural hypotheses
#' @param x Agricultural design (global treatment hypothesis) or agricultural term/contrast fit.
#' @param method Classical Pillai F approximation, Gaussian null simulation, or design randomization.
#' @param statistic Discriminant statistic; classical route currently Pillai only.
#' @param B Number of null draws for simulation or randomization.
#' @param seed Optional integer seed; preserves caller RNG when specified.
#' @param tol Numerical tolerance.
#' @param randomized Confirm that the original experimental randomization matches the declared design.
#' @return Test statistic, p-value, hypothesis/residual df, null draws and audit.
#' @details Gaussian null draws independent Wishart H and E under independent
#' homoscedastic normal errors. Randomization requires actual complete randomization
#' (CRD) or independent within-block randomization (RCBD) and tests ONLY the global
#' sharp null of no treatment effect on any unit. No term-wise permutations or complex-design inference in this entry point;
#' use cda_agri_stratum_test() for supported complex designs. Failed draws stop
#' rather than silently changing the null distribution. Wilks is reported as Lambda
#' but tested using minus log Lambda. Monte Carlo p uses (1 + exceedances)/(B+1).
#' @export
#' @examples
#' a <- cda_agri_design(iris,names(iris)[1:4],"Species")
#' # Case cda_agri_test-01: Classical overall test
#' cda_agri_test(a)
#' # Case cda_agri_test-02: Gaussian calibration of a term
#' cda_agri_test(cda_agri_term(a,1),"gaussian",B=49,seed=1)
#' set.seed(2); z <- data.frame(tr=sample(rep(letters[1:3],each=8)),
#'                             y=rnorm(24),v=rnorm(24))
#' # Case cda_agri_test-03: Randomization under global null
#' cda_agri_test(cda_agri_design(z,c("y","v"),"tr"),
#'               "randomization",B=49,seed=1,randomized=TRUE)$p_value
cda_agri_test <- function(x,method=c("classical","gaussian","randomization"),statistic=c("Pillai","Wilks","Hotelling-Lawley","Roy"),B=999L,seed=NULL,tol=1e-10,randomized=FALSE) {
  method <- match.arg(method); statistic <- match.arg(statistic); .sscp_tol(tol)
  if(inherits(x,"cda_agri_strata")||!is.null(x$complex_design)) stop("Use cda_agri_stratum_test() on the complex design object with an explicit effect.",call.=FALSE)
  global <- inherits(x,"cda_agri_fit")
  if(global) {
    g <- .agri_global(x); he <- .agri_global_HE(g,g$d$Y); h <- g$hdf; df <- g$d$df; hyp <- "global treatment effects"
  } else {
    if(!inherits(x,"cda_term_fit")||is.null(x$agriculture)) stop("Use an agricultural design or its term/contrast fit.",call.=FALSE)
    if(method=="randomization") stop("Randomization is limited to the global sharp null on the original design.",call.=FALSE)
    he <- x$sscp$observed; h <- x$hypothesis$df; df <- he$nominal_df_within; hyp <- x$term
  }
  p <- nrow(he$E)
  if(df<p||h<1L) stop("Positive full-rank residual covariance and hypothesis df required.",call.=FALSE)
  obs <- .agri_stat(he$H,he$E,statistic,tol)
  draws <- numeric(); F <- df1 <- df2 <- NA_real_; hits <- NA_integer_
  if(method=="classical") {
    if(statistic!="Pillai") stop("Classical route currently implements Pillai only; use gaussian for other statistics.",call.=FALSE)
    s <- min(p,h); m <- (abs(p-h)-1)/2; n <- (df-p-1)/2
    df1 <- s*(2*m+s+1); df2 <- s*(2*n+s+1)
    if(df2<=0||obs>=s) stop("Pillai F approximation undefined at this boundary.",call.=FALSE)
    F <- (df2/df1)*obs/(s-obs); pv <- stats::pf(F,df1,df2,lower.tail=FALSE)
  } else {
    if(!is.numeric(B)||length(B)!=1L||!is.finite(B)||B<1||B>1000000||B!=floor(B)) stop("B must be an integer from 1 to 1000000.",call.=FALSE)
    if(!is.null(seed)&&(!is.numeric(seed)||length(seed)!=1L||!is.finite(seed)||seed!=floor(seed)||abs(seed)>.Machine$integer.max)) stop("Invalid seed.",call.=FALSE)
    if(method=="randomization") {
      if(!identical(randomized,TRUE)) stop("Confirm the original randomization with randomized=TRUE.",call.=FALSE)
      groups <- if(x$audit$design=="RCBD") split(seq_len(nrow(g$d$Y)),stats::model.frame(x$model)$.block) else list(seq_len(nrow(g$d$Y)))
    }
    run <- function() vapply(seq_len(B),function(b) {
      if(method=="gaussian") {
        H <- crossprod(matrix(stats::rnorm(h*p),h,p)); E <- crossprod(matrix(stats::rnorm(df*p),df,p))
      } else {
        idx <- seq_len(nrow(g$d$Y)); for(z in groups) idx[z] <- z[sample.int(length(z))]
        v <- .agri_global_HE(g,g$d$Y[idx,,drop=FALSE]); H <- v$H; E <- v$E
      }
      .agri_stat(H,E,statistic,tol)
    },numeric(1))
    draws <- if(is.null(seed)) run() else .com_semente(run(),seed=seed)
    hits <- sum(draws>=obs-tol*max(1,abs(obs))); pv <- (1+hits)/(B+1)
  }
  list(method=method,hypothesis=hyp,statistic=statistic,value=if(statistic=="Wilks") exp(-obs) else obs,
       test_scale=if(statistic=="Wilks") "negative log Lambda" else statistic,test_value=obs,
       p_value=pv,F=F,df1=df1,df2=df2,hypothesis_df=h,residual_df=df,null_draws=draws,
       B=length(draws),exceedances=hits,seed=seed,assumptions=switch(method,classical="Independent homoscedastic multivariate normal errors; pointwise F approximation.",gaussian="Independent homoscedastic Gaussian errors; covariance-free Wishart null.",randomization="Actual CRD or independently randomized complete blocks; global sharp null only."))
}
