##
# ------------------------------------------------------------------------
#
# "boots(x,func,B,...)" --
#
# Bootstrap for the iid case.
#
# ------------------------------------------------------------------------
##
#' Bootstrap for the I.I.D. Case
#' 
#' Generic function to bootstrap in the iid case.
#' 
#' The function \code{boots} performs different versions of the bootstrap in
#' the iid case (see Davison and Hinkley (1997)). With default parameters it
#' performs a naive bootstrap (see Efron and Tibshirani (1993)). If \code{moon}
#' is specified, the function performs the moon bootstrap (see Bickel et
#' al.(1997)) With \code{smooth=TRUE} the function performs a smooth bootstrap,
#' based on a kernel density estimator of the data, with a bandwidth chosen by
#' cross-validation (see Efron and Tibshirani (1993) and Falk and Reiss
#' (1989)). Finally, when \code{replace=FALSE}, the function performs the
#' subsampling method of Politis and Romano (1994) with subsampling size equal
#' to \code{moon}.
#' 
#' The \code{func} must be a function whose first argument is a vector and
#' which returns either a single value or a vector.
#' 
#' The \code{x} argument can be a vector or a matrix. In the case of a matrix,
#' the \emph{rows} of the matrix are bootstrapped.
#' 
#' The \code{moon} and \code{replace} arguments concern \emph{m out of n}
#' bootstrap (aka \emph{moon bootstrap}). The \code{moon} argument is an
#' integer less than the length of \code{x} (or the number of rows if \code{x}
#' is a matrix). The \code{replace} argument is a logical that indicates
#' whether the bootstrap samples are drawn with or without replacement.
#' 
#' With \code{parallel = "multicore"} or \code{"snow"}, the evaluations of
#' \code{func} are distributed over \code{ncpus} processes. The bootstrap
#' samples are still drawn in the main R session, so for a given seed the
#' result is the same as with \code{parallel = "no"}, whatever the number of
#' processes (provided \code{func} does not itself use random numbers).
#' Parallel computation is worthwhile when \code{func} is expensive; for a
#' cheap statistic such as the mean, the cost of starting the processes exceeds
#' the gain. With \code{"snow"}, \code{func} is evaluated in fresh R sessions:
#' the packages and global objects it needs must be available there (call them
#' with \code{::}, or prepare a cluster with
#' \code{\link[parallel]{clusterExport}} and
#' \code{\link[parallel]{clusterEvalQ}} and pass it as \code{cl}).
#' 
#' @param x A vector or a matrix representing the data.
#' @param func The function to apply to each sample.
#' @param B A positive integer; the number of bootstrap replications.
#' @param smooth Logical. If \code{TRUE} use a smooth bootstrap.
#' @param moon A value of m in the 'm out of n' bootstrap.
#' @param replace Logical. If \code{TRUE}, bootstrap is done with replacement.
#' If \code{FALSE} the function performs subsampling. In that case, \code{moon}
#' should be specified, else the function stops.
#' @param ... Optional additional arguments for the \code{func} function. Their names must differ from the names of the other arguments of \code{boots} and must not be abbreviations of them (for instance, \code{r} would be matched to the argument \code{replace}).
#' @param parallel A character string; the type of parallel computation used to
#' evaluate \code{func} on the bootstrap samples: \code{"no"} (default,
#' sequential), \code{"multicore"} (forked processes, see
#' \code{\link[parallel]{mclapply}}) or \code{"snow"} (a socket cluster, see
#' \code{\link[parallel]{parLapply}}). \code{"snow"} works on all platforms.
#' Forking is not available on Windows, where \code{"multicore"} is replaced by
#' \code{"snow"}.
#' @param ncpus A positive integer; the number of processes used in parallel
#' computation. Default is \code{getOption("boodd.ncpus", 1L)}. With
#' \code{ncpus = 1} and \code{cl = NULL} the computation is sequential.
#' @param cl An optional cluster created by
#' \code{\link[parallel]{makeCluster}}, used when \code{parallel = "snow"}. If
#' \code{NULL}, a cluster of \code{ncpus} local processes is created for the
#' duration of the call.
#' @param moonsize,mreplace Former names of the arguments \code{moon},
#' \code{replace} (deprecated, still accepted with a warning).
#' @return An object of class \code{boodd} containing either a vector or a
#' matrix, depending on whether the \code{func} function returns a single value
#' or a vector. If the \code{func} function returns a vector of size \code{n},
#' then \code{boots} returns a matrix of size \code{B x n}. When \code{replace
#' = FALSE} (subsampling), the object carries the attribute \code{subsampling =
#' TRUE} and \code{\link{confint.boodd}} cannot be applied to it, because the
#' subsampling distribution must first be rescaled by the rate of convergence
#' (see \code{\link{rate_sub}}).
#' @seealso \code{\link{plot.boodd}}, \code{\link{confint.boodd}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' B. Efron, and Tibshirani, R. (1993). \emph{An Introduction to the
#' Bootstrap}, Chapman and Hall/CRC Monographs on Statistics and Applied
#' Probability.
#' 
#' Bickel, P. J., Götze, F. and van Zwet, W. R. (1997). Resampling fewer than n
#' observations: gains, losses, and remedies for losses. \emph{Statistica
#' Sinica}, \bold{7}, 1-31
#' 
#' A. C. Davison, D. Hinkley (1997). \emph{Bootstrap Methods and Their
#' Application}, Cambridge Series in Statistical and Probabilistic Mathematics.
#' 
#' Falk, M., & Reiss, R. D. (1989). Bootstrapping the distance between smooth
#' bootstrap and sample quantile distribution. \emph{Probability Theory and
#' Related Fields}, \bold{82}, 177–186.
#' 
#' Politis, D. N., & Romano, J. P. (1994). Large Sample Confidence Regions
#' Based on Subsamples under Minimal Assumptions. \emph{The Annals of
#' Statistics}, \bold{22}. 2031-2050
#' @keywords "Bootstrap"
#' @examples
#' 
#' B <- 999
#' n <- 200
#' x <- rnorm(n)
#' # Naive bootstrap of the mean
#' boo1 <- boots(x,mean,B)
#' summary(boo1)
#' plot(boo1)
#' confint(boo1)
#' confint(boo1,method="bperc")
#' 
#' # Naive bootstrap of a multidimensional statistic
#' mv <- function(data) {c(mean(data),var(data))} # compute mean and variance
#' boo2 <- boots(x,mv,B)
#' # Confint can compute percentile and t-percentile confidence intervals 
#' # when variance is bootstrapped
#' confint(boo2,method="all")
#' 
#' # Naive Bootstrap of the output parameters of lm (linear regression) function
#' sigma <- 0.2
#' y <- x+rnorm(n)
#' data <- as.matrix(data.frame(x,y))
#' nlm <- function(dat){lm(dat[,2]~dat[,1])$coefficient}
#' boo3 <- boots(data,nlm,B)
#' 
#' # Smoothed bootstrap for quantiles 
#' boo4 <- boots(x,median,B) # without smoothing
#' plot(boo4)
#' boo5 <- boots(x,median,B,smooth=TRUE) 
#' # with smoothing using a cross-validation estimator of the window
#' plot(boo5)
#' 
#' # Moon bootstrap 
#' n <- 10000
#' x <- rnorm(n)
#' # i.i.d bootstrap is not consistent for the max
#' boo6 <- boots(x,max,B) 
#' # Moon bootstrap of the max with a size equals to sqrt(n)
#' boo7 <- boots(x,max,B,moon=sqrt(n)) 
#' # Subsampling with the moonsize equal to sqrt(n)
#' boo8 <- boots(x,max,B,moon=sqrt(n),replace=FALSE) 
#' 
#' \donttest{
#' # Parallel evaluation of the statistic on 2 processes
#' # (worthwhile when the statistic is expensive to compute)
#' xy <- cbind(rnorm(200),rnorm(200))
#' slope <- function(d) {stats::coef(stats::lm(d[,2]~d[,1]))[2]}
#' boo9 <- boots(xy,slope,B=999,parallel="snow",ncpus=2)
#' confint(boo9)
#' }
#' 
#' @export

boots <- function(x,func,B,smooth=FALSE,moon=NULL,replace=TRUE,...,
                  parallel=c("no","multicore","snow"),
                  ncpus=getOption("boodd.ncpus",1L),cl=NULL, moonsize, mreplace) {
  # Former argument names (deprecated) are still accepted
  if (!missing(moonsize)) { .boodd_deprecated_arg("moonsize", "moon"); moon <- moonsize }
  moonsize <- moon
  if (!missing(mreplace)) { .boodd_deprecated_arg("mreplace", "replace"); replace <- mreplace }
  mreplace <- replace
  # Check the arguments
  .boodd_check_data(x,numeric=isTRUE(smooth))
  .boodd_check_func(func)
  .boodd_check_count(B)
  if (!is.null(moonsize)) {
    if (!is.numeric(moonsize) || length(moonsize) != 1L || !is.finite(moonsize) || moonsize < 1) {
      stop("'moon' must be a number at least 1",call.=FALSE)
    }
    if (!isTRUE(as.logical(mreplace)) && moonsize > (if (is.matrix(x)) nrow(x) else length(x))) {
      stop("'moon' must not exceed the number of observations when replace = FALSE",call.=FALSE)
    }
  }
  parallel <- match.arg(parallel)
  useParallel <- .boodd_use_parallel(parallel,ncpus,cl)
  # Test the value returned by func
  y <- func(x,...)
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  res <- matrix(nrow=B,ncol=len)
  if (is.matrix(x)) {
    n <- nrow(x)
  } else {
    n <- length(x)
  }
  # Moon ('m out of n') bootstrap parameters
  if (is.null(moonsize)) {
    if (mreplace==FALSE){
      stop("For subsampling (without replacement) moonsize should be specified.")
    }
    m <- n
    repl <- TRUE
  } else {
    m <- moonsize
    repl <- mreplace
  }
  hn <- 0
  if (smooth) {
    # Estimate unbiased cross-validation bandwith for smoothing
    s <- sd(as.vector(x))
    hn = bw.ucv(as.vector(x),lower=s*0.000001,upper=s*2)
  }
  if (is.matrix(x)) {
    # N is different for each column
    num <- m*ncol(x)
  } else {
    num <- m
  }
  N <- rep(0,num)
  # A non-integer moonsize is truncated, as sample() does
  mi <- as.integer(m)
  if (useParallel) {
    # All random numbers are drawn here, in the same order as in the
    # sequential code below: only the evaluation of func is distributed, so
    # the result does not depend on the backend nor on the number of workers.
    noise <- NULL
    if (!smooth && repl) {
      indices <- matrix(sample.int(n,size=mi*B,replace=TRUE),nrow=mi,ncol=B)
      addNoise <- FALSE
    } else {
      indList <- vector("list",B)
      if (smooth) noiseList <- vector("list",B)
      for (i in 1:B) {
        indList[[i]] <- sample(1:n,size=m,replace=repl)
        if (smooth) noiseList[[i]] <- rnorm(num,0,hn)
      }
      indices <- do.call(cbind,indList)
      if (smooth) noise <- do.call(cbind,noiseList)
      addNoise <- smooth
    }
    nw <- if (is.null(cl)) ncpus else length(cl)
    jobs <- lapply(parallel::splitIndices(B,min(nw,B)), function(k) {
      list(ind=indices[,k,drop=FALSE],
           noise=if (is.null(noise)) NULL else noise[,k,drop=FALSE])
    })
    dots <- list(...)
    worker <- function(job) {
      k <- ncol(job$ind)
      out <- matrix(nrow=k,ncol=len)
      N <- rep(0,num)
      for (j in seq_len(k)) {
        ind <- job$ind[,j]
        if (!is.null(job$noise)) N <- job$noise[,j]
        xs <- if (is.matrix(x)) x[ind,] else x[ind]
        if (addNoise) {
          xs <- if (is.matrix(x)) xs+matrix(N,nrow=m) else xs+N
        }
        out[j,] <- do.call(func,c(list(xs),dots))
      }
      out
    }
    # Minimal environment: only what the workers need is sent to them
    environment(worker) <- list2env(list(x=x,func=func,dots=dots,len=len,
                                         num=num,m=m,addNoise=addNoise),
                                    parent=globalenv())
    res <- do.call(rbind,.boodd_parallel_lapply(jobs,worker,parallel,ncpus,cl))
  } else if (!smooth && repl) {
    indices <- matrix(sample.int(n,size=mi*B,replace=TRUE),nrow=mi,ncol=B)
    for (i in 1:B) {
      ind <- indices[,i]
      if (is.matrix(x)) {
        res[i,] <- func(x[ind,],...)
      } else {
        res[i,] <- func(x[ind],...)
      }
    }
  } else {
    for (i in 1:B) {
      ind <- sample(1:n,size=m,replace=repl)
      if (smooth) {
        N <- rnorm(num,0,hn)
      }
      if (is.matrix(x)) {
        res[i,] <- func(if (smooth) x[ind,]+matrix(N,nrow=m) else x[ind,],...)
      } else {
        res[i,] <- func(if (smooth) x[ind]+N else x[ind],...)
      }
    }
  }
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "iid"
  attr(obj,"func") <- func
  # Subsampling (without replacement): confint() must not be applied
  if (!repl) attr(obj,"subsampling") <- TRUE
  return(obj)
}
