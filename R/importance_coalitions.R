# Fixed H/E coalition game; no tuning, resampling or classifier refits.
.coalition_integer <- function(x, lo, hi, label) {
  if (!is.numeric(x) || length(x)!=1L || !is.finite(x) || x!=floor(x) || x<lo || x>hi)
    stop(label," must be an integer in [",lo,", ",hi,"].",call.=FALSE)
  as.integer(x)
}
.coalition_game <- function(fit, metric, criterion, tol) {
  .importance_geometry(fit)
  metric <- match.arg(metric,c("fitted","observed"))
  criterion <- match.arg(criterion,c("pillai","log_wilks","hotelling_lawley","roy"))
  s <- cda_sscp(fit)[[if(metric=="fitted") "geometry" else "observed"]]
  H <- s$H; E <- s$E; p <- nrow(E)
  idx <- match(criterion,c("log_wilks","pillai","hotelling_lawley","roy"))
  value <- function(S) unname(.importance_criteria(H[S,S,drop=FALSE],E[S,S,drop=FALSE],tol)[idx])
  full <- value(seq_len(p))
  if (!is.finite(full)) stop("Nonfinite coalition value.",call.=FALSE)
  list(p=p,variables=rownames(E),value=value,full=full,metric=metric,criterion=criterion,tol=tol)
}
.coalition_delta <- function(a,b,g) {
  d <- a-b
  if (any(!is.finite(d)) || any(d < -100*g$tol*max(abs(g$full),.Machine$double.eps)))
    stop("Nonmonotone or nonfinite fixed-geometry coalition value.",call.=FALSE)
  # Preserve telescoping identity; tiny numerical negatives are not clipped.
  d
}
.coalition_exact <- function(g,max_exact) {
  max_exact <- .coalition_integer(max_exact,1L,16L,"max_exact")
  p <- g$p
  if (p>max_exact) stop("Exact enumeration exceeds max_exact; use Monte Carlo Shapley.",call.=FALSE)
  bits <- bitwShiftL(1L,seq_len(p)-1L); masks <- seq.int(0L,2^p-1L)
  values <- vapply(masks,function(m) g$value(which(bitwAnd(m,bits)!=0L)),numeric(1))
  sizes <- vapply(masks,function(m) sum(bitwAnd(m,bits)!=0L),integer(1))
  cond <- matrix(NA_real_,p,p,dimnames=list(g$variables,as.character(0:(p-1L))))
  for(j in seq_len(p)) {
    base <- masks[bitwAnd(masks,bits[j])==0L]
    d <- .coalition_delta(values[base+bits[j]+1L],values[base+1L],g)
    for(k in 0:(p-1L)) cond[j,k+1L] <- mean(d[sizes[base+1L]==k])
  }
  list(values=values,masks=masks,bits=bits,conditional=cond,phi=rowMeans(cond))
}
.coalition_table <- function(g,phi,se,algorithm,n_perm,n_eval) {
  data.frame(variable=g$variables,criterion=g$criterion,metric=g$metric,
    algorithm=algorithm,estimate=as.numeric(phi),
    fraction=if(g$full>0) as.numeric(phi/g$full) else NA_real_,
    rank=rank(-phi,ties.method="min"),full_value=g$full,
    mc_se=as.numeric(se),mc_lower=as.numeric(phi-1.95996398454005*se),
    mc_upper=as.numeric(phi+1.95996398454005*se),
    n_permutations=n_perm,n_coalition_evaluations=n_eval,
    efficiency_error=sum(phi)-g$full,stringsAsFactors=FALSE)
}

#' Shapley attribution for fixed discriminant H/E criteria
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_shapley-01: Exact default criterion
#' cda_shapley(f)
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_shapley-02: Monte Carlo log-Wilks for ridge
#' cda_shapley(r,"log_wilks",algorithm="mc",n_perm=200,seed=10)
#'
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_shapley-03: Roy for adjusted hypothesis
#' cda_shapley(cda_term(m,"Species",reference=FALSE),"roy")
cda_shapley <- function(fit, criterion=c("pillai","log_wilks","hotelling_lawley","roy"),
                        metric=c("fitted","observed"), algorithm=c("exact","mc"),
                        n_perm=1999L, seed=NULL,max_exact=12L,tol=1e-10) {
  algorithm <- match.arg(algorithm)
  g <- .coalition_game(fit,match.arg(metric),match.arg(criterion),tol)
  if(algorithm=="exact") {
    e <- .coalition_exact(g,max_exact)
    out <- .coalition_table(g,e$phi,rep(NA_real_,g$p),algorithm,NA_integer_,length(e$values))
    attr(out,"conditional") <- e$conditional
  } else {
    n_perm <- .coalition_integer(n_perm,2L,1000000L,"n_perm")
    if(!is.null(seed)) seed <- .coalition_integer(seed,0L,.Machine$integer.max,"seed")
    compute <- function() {
      p <- g$p; mean <- M2 <- numeric(p); cache <- new.env(hash=TRUE,parent=emptyenv()); n_eval <- 0L
      lookup <- function(S) {
        if(!length(S)) return(0)
        if(length(S)==p) return(g$full)
        key <- paste(sort.int(S),collapse=",")
        if(exists(key,envir=cache,inherits=FALSE)) return(get(key,envir=cache,inherits=FALSE))
        z <- g$value(sort.int(S)); n_eval <<- n_eval+1L
        # Bounded cache, repeated evaluations after limit do not bias sampling.
        if(n_eval<=10000L) assign(key,z,envir=cache)
        z
      }
      for(b in seq_len(n_perm)) {
        ord <- sample.int(p); old <- 0; d <- numeric(p)
        for(k in seq_len(p)) {
          z <- lookup(ord[seq_len(k)]); d[ord[k]] <- .coalition_delta(z,old,g); old <- z
        }
        delta <- d-mean; mean <- mean+delta/b; M2 <- M2+delta*(d-mean)
      }
      .coalition_table(g,mean,sqrt(pmax(M2,0)/(n_perm-1)/n_perm),algorithm,n_perm,n_eval+2L)
    }
    # Explicit seed is reproducible and preserves caller state; NULL consumes caller RNG.
    out <- if(is.null(seed)) compute() else .com_semente(compute(),seed)
  }
  attr(out,"geometry_policy") <- "fixed principal submatrices; no tuning refit"
  attr(out,"inference") <- "MC intervals quantify numerical approximation only; not sampling confidence intervals"
  out
}

#' Exact complete, conditional and general discriminant dominance
#' @export
#' @examples
#' f <- cda(y=iris[,1:4],group=iris$Species)
#' # Case cda_dominance-01: Pairwise complete dominance
#' cda_dominance(f)$pairs
#'
#' r <- cda(y=iris[,1:4],group=iris$Species,method="ridge",lambda=.2)
#' # Case cda_dominance-02: Conditional log-Wilks dominance
#' cda_dominance(r,"log_wilks")$conditional
#'
#' m <- lm(cbind(Sepal.Length,Sepal.Width)~Species+Petal.Length,data=iris)
#' # Case cda_dominance-03: General dominance for adjusted Roy
#' cda_dominance(cda_term(m,"Species",reference=FALSE),"roy")$general
cda_dominance <- function(fit,criterion=c("pillai","log_wilks","hotelling_lawley","roy"),
                          metric=c("fitted","observed"),max_exact=12L,tol=1e-10,
                          dominance_tol=1e-9) {
  if(!is.numeric(dominance_tol) || length(dominance_tol)!=1L || !is.finite(dominance_tol) || dominance_tol<0)
    stop("dominance_tol must be nonnegative and finite.",call.=FALSE)
  g <- .coalition_game(fit,match.arg(metric),match.arg(criterion),tol)
  e <- .coalition_exact(g,max_exact); p <- g$p
  eps <- dominance_tol*max(abs(g$full),.Machine$double.eps)
  relation <- function(d) {
    if(all(d>eps)) "first" else if(all(d< -eps)) "second" else if(all(abs(d)<=eps)) "tie" else "undetermined"
  }
  pairs <- data.frame(variable1=character(),variable2=character(),complete=character(),conditional=character(),general=character(),n_contexts=integer(),stringsAsFactors=FALSE)
  if(p>1L) {
    ij <- utils::combn(seq_len(p),2L)
    pairs <- do.call(rbind,lapply(seq_len(ncol(ij)),function(k) {
      i <- ij[1,k]; j <- ij[2,k]
      m <- e$masks[bitwAnd(e$masks,e$bits[i]+e$bits[j])==0L]
      d <- e$values[m+e$bits[i]+1L]-e$values[m+e$bits[j]+1L]
      data.frame(variable1=g$variables[i],variable2=g$variables[j],complete=relation(d),
        conditional=relation(e$conditional[i,]-e$conditional[j,]),general=relation(e$phi[i]-e$phi[j]),
        n_contexts=length(m),stringsAsFactors=FALSE)
    }))
  }
  list(general=.coalition_table(g,e$phi,rep(NA_real_,p),"exact",NA_integer_,length(e$values)),
       conditional=data.frame(variable=rep(g$variables,times=p),subset_size=rep(0:(p-1L),each=p),
         estimate=as.vector(e$conditional),criterion=g$criterion,metric=g$metric,stringsAsFactors=FALSE),
       pairs=pairs,comparison_tolerance=eps,geometry_policy="fixed principal submatrices; strict dominance; no inference")
}
