##
# ------------------------------------------------------------------------
#
# "mark_boot(X,func,B,...)" --
#
# Bootstrap trajectory of the Markov chain using the Nadaraya-Watson estimator
#
# ------------------------------------------------------------------------
##
#' Bootstrapping Markov chain
#' 
#' The function to bootstrap the Markov chain using estimator of the transition
#' kernel
#' 
#' The method is based on estimating the transition kernel of the chain, which
#' is used to generate the bootstrap time series. The transition density is
#' estimated using some Gaussian kernel.
#' 
#' With \code{parallel = "multicore"} or \code{"snow"}, the evaluations of
#' \code{func} are distributed over \code{ncpus} processes. The bootstrap
#' samples are still generated in the main R session, so for a given seed the
#' result is the same as with \code{parallel = "no"}, whatever the number of
#' processes (provided \code{func} does not itself use random numbers).
#' Parallel computation is worthwhile only when \code{func} is expensive to
#' evaluate. With \code{"snow"}, the packages and global objects needed by
#' \code{func} must be available in the worker processes; see the Details of
#' \code{\link{boots}}.
#' 
#' @param x A numeric vector representing a Markov chain.
#' @param func The function to apply to each sample.
#' @param B A positive integer; the number of bootstrap samples.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param fast.random Logical. Default is \code{FALSE}. If \code{TRUE}, uses a
#' native path simulator for the bootstrap Markov chains.
#' @param parallel A character string; the type of parallel computation used to
#' evaluate \code{func} on the bootstrap samples: \code{"no"} (default,
#' sequential), \code{"multicore"} (forked processes) or \code{"snow"} (a
#' socket cluster). \code{"snow"} works on all platforms; on Windows
#' \code{"multicore"} is replaced by \code{"snow"}. See Details.
#' @param ncpus A positive integer; the number of processes used in parallel
#' computation. Default is \code{getOption("boodd.ncpus", 1L)}.
#' @param cl An optional cluster created by
#' \code{\link[parallel]{makeCluster}}, used when \code{parallel = "snow"}. If
#' \code{NULL}, a cluster of \code{ncpus} local processes is created for the
#' duration of the call.
#' @param X Former name of the argument \code{x} (deprecated, still accepted
#' with a warning).
#' @return Returns an object of class \code{boodd}.
#' @seealso \code{\link{blockboot}}, \code{\link{regenboot}},
#' \code{\link{find_best_epsilon}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Prakasa Rao, B. L. S. and Kulperger, R. J. (1989). Bootstrapping a finite
#' state Markov chain. \emph{Sankhya - Series A}, \bold{51}, 178-191.
#' 
#' Rajarshi, M.B. (1990). Bootstrap in Markov-Sequences Based on Estimates of
#' Transition Density. \emph{Annals of the Institute of Statistical
#' Mathematics}, \bold{42}, 253-268.
#' @keywords "Markov "Transition bootstrap" chains" density estimators"
#' @examples
#' 
#' set.seed(12345)
#' phi=0.6
#' n=200
#' X <- arima.sim(list(order=c(1,0,0),ar=phi),n=n)
#'  boo1=mark_boot(X,mean,199)
#'  boot_dist(boo1)
#'  # Compute confidence intervals
#'  confint(boo1,method="all")
#' 
#' @export
##
mark_boot <- function(x,func,B,...,fast.random=FALSE,
    parallel=c("no","multicore","snow"),
    ncpus=getOption("boodd.ncpus",1L),cl=NULL, X) {
  # Former argument names (deprecated) are still accepted
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  # Check the arguments
  .boodd_check_data(X,"x")
  .boodd_check_func(func)
  .boodd_check_count(B)
  parallel <- match.arg(parallel)
  
  # Test the value returned by func
  y <- func(X,...)
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func,list(...),B,len,parallel,ncpus,cl)
  if (!is.null(pe)) on.exit(pe$close(),add=TRUE)
  if (is.matrix(X)) {
    stop("X should be a univariate time series ")
  } else {
    n <- length(X)
    h=n^(-1/5) # optimal bandwidth
  }
  
  # Bootstrap loop : B resamplings 
  Xstar=rep(0,n)
  useNativeMark <- isTRUE(fast.random) &&
    is.loaded("boodd_mark_boot_path")
  
  for (b in 1:B) {
    
    # Initialize Bootstrap Markov based time series 
    
    # Pick a starting point in kernel density estimator h_hat
    
    if (useNativeMark) {
      Xstar <- .Call("boodd_mark_boot_path", Xstar, X, h, PACKAGE = "boodd")
    } else {
      X0=X[sample.int(n,1)]+h*rnorm(1)

      for(i in 1:n){
        kernel_values <- dnorm((X0-X)/h)
        ind=sum(cumsum(kernel_values)<runif(1)*sum(kernel_values))+1
        if (ind < n) Xstar[i]=X[ind]+h*rnorm(1)
        else Xstar[i]=X[n]
        X0=Xstar[i]}
    }
    
    if (is.null(pe)) res[b,] <- func(Xstar,...) else pe$push(Xstar)
  }
  if (!is.null(pe)) res <- pe$finish()
  # end of loop 
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "markov"
  attr(obj,"func") <- func
  return(obj)
}
