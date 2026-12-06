.rmvn_base <- function(n, mu, Sigma) {
  ee <- eigen(.sym(Sigma), symmetric=TRUE)
  if (min(ee$values) < -1e-8) stop("'Sigma' must be positive semidefinite.", call.=FALSE)
  L <- ee$vectors %*% diag(sqrt(pmax(ee$values,0)), nrow=length(ee$values))
  Z <- matrix(stats::rnorm(n*length(mu)), n, length(mu))
  sweep(Z %*% t(L), 2, mu, "+")
}

#' Simulate discriminant-analysis data with known scenarios
#'
#' @description
#' Generates reproducible multigroup data for teaching, unit tests, and frozen
#' simulation batteries. Scenario names encode the intended difficulty rather than
#' hiding automatic data transformations.
#'
#' @param scenario One of `"balanced"`, `"heterocov"`, `"overlap"`, `"separated"`,
#'   `"collinear"`, `"highdim"`, `"outliers"`, `"heavy_tail"`, `"irrelevant"`,
#'   `"sparse"`, `"unbalanced"`, or `"multimodal"`.
#' @param n_per_group Number per group, or a vector of group sample sizes.
#' @param groups Number of groups.
#' @param p Number of variables.
#' @param separation Mean-separation multiplier.
#' @param seed Reproducibility seed.
#' @return A data frame with factor `group` and numeric variables `x1`, ... .
#' @export
#' @examples
#' # Case simulate_cda-01: Balanced three-group data
#' d <- simulate_cda("balanced",n_per_group=20,groups=3,p=4,seed=1)
#' summary(cda(group ~ .,data=d))
#'
#' # Case simulate_cda-02: Unequal sample sizes
#' d <- simulate_cda("unbalanced",n_per_group=c(12,20,30),p=4,seed=2)
#' table(d$group)
#'
#' # Case simulate_cda-03: More variables than rows
#' d <- simulate_cda("highdim",n_per_group=8,p=40,seed=3)
#' dim(d)
simulate_cda <- function(scenario=c("balanced","heterocov","overlap","separated","collinear","highdim",
                                    "outliers","heavy_tail","irrelevant","sparse","unbalanced","multimodal"),
                         n_per_group=30, groups=3, p=5, separation=1.5, seed=1234) {
  scenario <- match.arg(scenario)
  ## The generator is the only random part, and it is wrapped so a caller's
  ## random stream survives simulate_cda(). The promise is evaluated in this
  ## frame, so the reassignments of p and n_per_group below still take effect.
  .com_semente({
  if (scenario=="highdim" && missing(p)) p <- max(40, groups*15)
  if (scenario=="unbalanced" && length(n_per_group)==1L)
    n_per_group <- pmax(8L, round(n_per_group * seq(0.55, 1.45, length.out=groups)))
  if (length(n_per_group)==1L) n_per_group <- rep(as.integer(n_per_group), groups)
  if (length(n_per_group)!=groups) stop("'n_per_group' must have length 1 or equal 'groups'.",call.=FALSE)
  Sigma <- 0.35^abs(outer(seq_len(p),seq_len(p),"-"))
  means <- matrix(0, groups, p)
  active <- if (scenario %in% c("sparse","irrelevant")) seq_len(min(3,p)) else seq_len(p)
  for (k in seq_len(groups)) means[k,active] <- separation*(k-(groups+1)/2)/sqrt(max(1,length(active)))
  if (scenario=="overlap") means <- means*0.35
  if (scenario=="separated") means <- means*2.0
  out <- vector("list",groups)
  for (k in seq_len(groups)) {
    S <- Sigma
    if (scenario=="heterocov") S <- S * (0.45 + 0.55*k)^2
    if (scenario=="collinear" && p>=3) { S[1,2] <- S[2,1] <- 0.98; S[2,3] <- S[3,2] <- 0.95; diag(S) <- 1; S <- .sym(S + diag(p)*0.05) }
    if (scenario=="multimodal") {
      n1 <- floor(n_per_group[k]/2); n2 <- n_per_group[k]-n1
      shift <- rep(0,p); shift[1] <- 0.8
      X <- rbind(.rmvn_base(n1,means[k,]-shift,S),.rmvn_base(n2,means[k,]+shift,S))
    } else X <- .rmvn_base(n_per_group[k],means[k,],S)
    if (scenario=="heavy_tail") X <- means[k,] + (X-means[k,]) * sqrt(5/stats::rchisq(nrow(X),df=5))
    if (scenario=="outliers" && nrow(X)>=10) {
      io <- seq_len(max(1,floor(0.05*nrow(X)))); X[io,seq_len(min(2,p))] <- X[io,seq_len(min(2,p)),drop=FALSE] + 6
    }
    if (scenario=="irrelevant" && p>length(active)) X[,-active] <- matrix(stats::rnorm(nrow(X)*(p-length(active))),nrow(X))
    out[[k]] <- data.frame(group=factor(paste0("G",k),levels=paste0("G",seq_len(groups))),X,check.names=FALSE)
  }
  dat <- do.call(rbind,out); rownames(dat)<-NULL; names(dat)[-1] <- paste0("x",seq_len(p))
  attr(dat,"simulation") <- list(scenario=scenario,n_per_group=n_per_group,groups=groups,p=p,separation=separation,seed=seed)
  dat
  }, seed = seed)
}

#' Explain a canonical discriminant solution step by step
#'
#' @description
#' Returns the matrices and short interpretation prompts needed to teach the
#' progression from group means to within/between SSCP matrices, whitening,
#' generalized eigenvectors, canonical scores, and chi-square confidence circles.
#'
#' @param fit A `cda_fit` object.
#' @param step One teaching step or `"all"`.
#' @param dims Dimensions used for confidence-circle demonstration.
#' @param level Confidence-circle level.
#' @return A structured list with equations, numerical objects, and teaching notes.
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' d <- cda_example_data("agro")
#' a <- cda(treatment ~ .,data=d)
#'
#' # Case explain_cda-01: Inspect pooled residual matrix teaching step
#' explain_cda(f,step="E")
#'
#' # Case explain_cda-02: Inspect eigenstructure on simulated treatments
#' explain_cda(a,step="eigen")
#'
#' # Case explain_cda-03: All teaching steps with alternative circle level
#' names(explain_cda(f,step="all",level=.9))
explain_cda <- function(fit, step=c("all","means","E","H","whitening","eigen","scores","circles"),
                        dims=c(1,2), level=0.95) {
  stopifnot(inherits(fit,"cda_fit")); step <- match.arg(step)
  S <- fit$matrices$pooled_covariance
  ee <- eigen(.sym(S),symmetric=TRUE)
  W <- ee$vectors %*% diag(1/sqrt(pmax(ee$values,.Machine$double.eps))) %*% t(ee$vectors)
  all <- list(
    means=list(value=fit$means$groups, note="Group mean vectors define the locations to be separated."),
    E=list(value=fit$matrices$E, equation="E = sum_g sum_i (x_ig - xbar_g)(x_ig - xbar_g)'", note="Within-group SSCP measures residual multivariate variation."),
    H=list(value=fit$matrices$H, equation="H = sum_g n_g (xbar_g - xbar)(xbar_g - xbar)'", note="Hypothesis/between-group SSCP measures mean separation."),
    whitening=list(value=W, equation="S_p^(-1/2)", note="Whitening converts the pooled within-group covariance to the identity scale."),
    eigen=list(value=fit$canonical$dimensions, equation="H a_k = lambda_k E a_k", note="Canonical directions maximize between- relative to within-group variation."),
    scores=list(value=utils::head(cda_scores(fit),10), equation="z_k = X a_k", note="Observations and centroids are projected into canonical coordinates."),
    circles=list(value=if(ncol(fit$canonical$scores)>=max(dims)) cda_confidence_circles(fit,dims=dims,level=level) else NULL,
                 equation="r_i = sqrt(chi^2_(1-alpha,d) / n_i)",
                 note="The classical chi-square circle is conditional on the estimated canonical axes; use bootstrap stability to assess axis uncertainty."))
  if (step=="all") return(all)
  all[[step]]
}
