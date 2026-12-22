## ------------------------------------------------------------------------
# 
# "para_boot(X,func,rdist,param,B,...)" 
# 
# Parametric Bootstrap
#
# ------------------------------------------------------------------------
##

#' Parametric Bootstrap for i.i.d. Data
#' 
#' This function performs a parametric bootstrap, a technique that resamples
#' data based on an assumed distribution with estimated parameter, rather than
#' resampling the original data directly.
#' 
#' \code{para_boot} is a flexible function for bootstrapping a specified
#' function \code{func} using a parametric distribution \code{rdist} generated
#' with estimated or true parameters \code{params}. The function returns a
#' \code{boodd} object containing the values of the function over all bootstrap
#' samples and the statistic computed over the original sample.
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
#' @param x A numeric vector representing the data.
#' @param func A function taking \code{x} as an argument, representing the
#' statistic of interest to be bootstrapped. It should return a vector of size
#' \code{p >= 1}.
#' @param rdist A parametric distribution generator that produces bootstrap
#' data based on the data size and \code{params}. It should be a function with
#' two arguments \code{n} - the size of the bootstrap sample and \code{par} - a
#' vector of the parameters.
#' @param params Numeric vector. Values of parameters used to generate the
#' bootstrap data. These can be either the true parameter values for Monte
#' Carlo approximation of the true distribution, or the estimated parameters,
#' typically obtained by the maximum likelihood method.
#' @param B A positive integer; the number of bootstrap replications. By
#' default it is 999.
#' @param ... Optional additional arguments for the \code{func} function. Their names must differ from the names of the other arguments of \code{para_boot} and must not be abbreviations of them (for instance, \code{p} would be matched to the argument \code{params}).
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
#' @param X,param Former names of the arguments \code{x}, \code{params}
#' (deprecated, still accepted with a warning).
#' @return A \code{boodd} object containing: \itemize{ \item \code{s}: Matrix
#' of bootstrap replicates of \code{func}, with dimensions \code{B x p}. \item
#' \code{Tn}: Vector of \code{func} evaluated on the original data \code{X}. }
#' @seealso \code{\link{bootglm}}, \code{\link{boots}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Efron, B., Tibshirani, R. (1993). \emph{An Introduction to the Bootstrap},
#' Chapman and Hall.
#' @keywords "Monte "Parametric Carlo bootstrap" simulation"
#' @examples
#' 
#' rn<-function(n,par) {rnorm(n,mean=par[1],sd=par[2])}
#' set.seed(5)
#' # Parametric bootstrap of the mean in a gaussian family
#' X=rnorm(n=100,mean=2,sd=1)
#' # simulate distribution with true parameter values (and a Monte-Carlo size 9999)
#' true1<-para_boot(X,mean,rn,params=c(2,1),B=9999)
#' pb1<-para_boot(X,mean,rn,params=c(mean(X),sd(X)))
#' plot(pb1)
#' lines(density(true1$s),col="red")
#' confint(true1,method="bperc")
#' confint(pb1, method="all")
#' 
#' 
#' @export


para_boot<-function(x,func,rdist,params,B=999,...,
    parallel=c("no","multicore","snow"),
    ncpus=getOption("boodd.ncpus",1L),cl=NULL, X, param) {
  # Former argument names (deprecated) are still accepted
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  if (!missing(param)) { .boodd_deprecated_arg("param", "params"); params <- param }
  if (!missing(params)) param <- params
  # Check the arguments
  .boodd_check_data(X,"x")
  .boodd_check_func(func)
  .boodd_check_func(rdist,"rdist")
  .boodd_check_count(B)
  parallel <- match.arg(parallel)
  # Compute original function of X, of size p
  Tn=func(X)
  p=length(Tn)
  # define matrix of bootstrap results Bxp
  resb=matrix(0,B,p)
  n=length(X)
  pe <- .boodd_par_eval(func,list(),B,p,parallel,ncpus,cl)
  if (!is.null(pe)) on.exit(pe$close(),add=TRUE)
  for (i in (1:B)) {
    # generate distribution with estimated parameters
    Xb=rdist(n,par=param)
    if (is.null(pe)) resb[i,]=func(Xb) else pe$push(Xb)
  }
  if (!is.null(pe)) resb <- pe$finish()
  resboot <- list(s = resb, Tn =Tn)
  class(resboot) <- "boodd"
  attr(resboot, "kind") <- "parametric"
  attr(resboot, "func") <- func
  return(resboot)
}
