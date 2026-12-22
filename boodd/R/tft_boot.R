## ------------------------------------------------------------------------
# 
# "tft_boot(X, n, func, h, kernel, B, option)" 
# 
# Time-Frequency Transformation (TFT) Bootstrap
#
# ------------------------------------------------------------------------
##


# TFT bootstrap as decribed in Kirch and Politis (), see chapter 10, section 8
# Three possible options "local" for local bootstrap resampling, "wild" for wild bootstrap and 
#"res" for residuals of standardized periodogram
# Parameters 
# X time series
# n by default is the length of time series but allows for a smaller sample size m to perform moon bootstrap
# h a bandwith , by default of order n^{-2/3}
# kernel , only two possible choices kernel=0: daniell; else: bartlett-priestley (epanechnikov)
# B number of bootstrap replications 
# option can be "local", "wild" and "res"

#' TFT Bootstrap.
#' 
#' This function implements the Time Frequency Toggle (TFT)-Bootstrap
#' introduced in Kirch and Politis (2011).
#' 
#' The function performs the Time Frequency Toggle (TFT)-Bootstrap. Its basic
#' idea is to bootstrap the Fourier coefficients of the observed time series,
#' and then back-transforming them to obtain a bootstrap sample in the time
#' domain (see Kirch and Politis (2011)). Then it computes the specified
#' function, \code{func}, on each bootstrap replicate. Depending on the
#' \code{option}, different bootstrap methods are used to construct bootstrap
#' samples: \itemize{ \item \code{"local"} - local bootstrap. \item
#' \code{"wild"}- wild bootstrap. \item \code{"res"} - residual bootstrap. }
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
#' @param x A numeric vector representing a time series.
#' @param n An integer; by default is the length of time series \code{x} but
#' allows for a smaller sample size m to perform moon bootstrap.
#' @param func A function to be applied to each column of the TFT bootstrap
#' samples.
#' @param bandwidth A numeric value specifying the bandwidth used to compute
#' the kernel estimator in case of local bootstrap. By default it is equal to
#' \eqn{n^{-2/3}}.
#' @param kernel An integer value indicating the kernel type. Use \code{0} for
#' the Daniell kernel or any other value for the Bartlett-Priestley
#' (Epanechnikov) kernel (by default).
#' @param B An integer indicating the number of bootstrap replications.
#' @param option A character string specifying the bootstrap method:
#' \code{"local"} for local bootstrap, \code{"wild"} for wild bootstrap, and
#' \code{"res"} for residual bootstrap.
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
#' @param X,h Former names of the arguments \code{x}, \code{bandwidth}
#' (deprecated, still accepted with a warning).
#' @return An object of class \code{"boodd"}.
#' @author We are grateful to Claudia Kirch for providing the original code in
#' \code{R}.
#' @seealso \code{\link{boot_local}}, \code{\link{boot_res}},
#' \code{\link{boot_wild}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Kirch, C. and Politis, D. N. (2011). TFT-Bootstrap: Resampling time series
#' in the frequency domain to obtain replicates in the time domain.
#' \emph{Annals of Statistics}, \bold{39}, 1427-1470.
#' @keywords "Fast "Frequency Bootstrap Fourier Transform" and domain" time
#' @examples
#' 
#' n=2000
#' phi0=0.5
#' p0=length(phi0)
#' theta0=0
#' q0=length(theta0)
#' sim <- arima.sim(n , model=list(ar = phi0, ma = theta0))
#' # The function to be bootstrapped using tft_boot (both variance and acf of order 1)
#' vc<-function(X){return(c(var(X),acf(X,plot=FALSE)$acf[2]))}
#' coeff=vc(sim)
#' bb1=tft_boot(sim,n=n,func=vc,B=999,option="local")
#' bb2=tft_boot(sim,n=n,func=vc,B=999,option="res")
#' bb3=tft_boot(sim,n=n,func=vc,B=999,option="wild")
#' 
#' @export


tft_boot<-function(x,n=length(x),func,bandwidth=length(x)^{-2/3},kernel=1,B,option="local",
    parallel=c("no","multicore","snow"),
    ncpus=getOption("boodd.ncpus",1L),cl=NULL, X, h)
{
  # Former argument names (deprecated) are still accepted
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  if (!missing(h)) { .boodd_deprecated_arg("h", "bandwidth"); bandwidth <- h }
  h <- bandwidth
  # Check the arguments
  .boodd_check_data(X,"x")
  .boodd_check_func(func)
  .boodd_check_count(B)
  parallel <- match.arg(parallel)
  # according to option create tft bootstrap samples
  if (option %in% c("local","wild","res")) {
    if (option=="local") {bb=boot_local(X,n=n,bandwidth=h,kernel,B)}
    if (option=="wild") {bb=boot_wild(X,n=n,bandwidth=h,kernel,B)}
    if (option=="res") {bb=boot_res(X,n=n,bandwidth=h,kernel,B)}
  }
  
  else message(" Only local res or wild are valid for option")
  
  # Apply function func to each columns of the tft bootstrap samples
  if (.boodd_use_parallel(parallel,ncpus,cl)) {
    nb <- ncol(bb)
    first <- func(bb[,1])
    pe <- .boodd_par_eval(func,list(),nb,length(first),parallel,ncpus,cl)
    on.exit(pe$close(),add=TRUE)
    for (j in seq_len(nb)) pe$push(bb[,j])
    # Same layout as t(apply(bb,2,func)) below
    Wboot <- pe$finish()
    if (length(first) == 1) {
      Wboot <- t(Wboot)
    } else {
      colnames(Wboot) <- names(first)
    }
  } else {
    Wboot=t(apply(bb,MARGIN=2,FUN=func))
  }
  # compute statistics on original data 
  coeff=func(X)
  # For a scalar statistic the replicates form a vector of length B (as for
  # the other bootstrap functions); t(apply()) gave a 1 x B matrix
  if (length(coeff) == 1) Wboot <- as.vector(Wboot)
  # Return an object of class "boodd"
  resboot <- list(s = Wboot, Tn =coeff)
  class(resboot) <- "boodd"
  attr(resboot, "kind") <- "TFT"
  attr(resboot, "func") <- func
  return(resboot)
}


