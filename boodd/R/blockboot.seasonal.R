##
# ------------------------------------------------------------------------
#
# "blockboot_seasonal <- function(x,func,B,length.block,d,...,
#    method=c("movingblock","circular"),d )" --
#
# Generalized seasonal block bootstrap (GSBB) for time series.
#
# ------------------------------------------------------------------------
##
#' Generalized Seasonal Block Bootstrap for Time Series.
#' 
#' Applies generalized block bootstrap methods, including the Generalized
#' Seasonal Block Bootstrap (GSBB) and the Circular Generalized Seasonal Block
#' Bootstrap (CGSBB), to periodically correlated (PC) processes in time series
#' analysis.
#' 
#' This function is designed to handle the bootstrapping of time series data
#' that exhibit periodic correlation. It allows the use of two methods: GSBB,
#' which is based on moving blocks, and CGSBB, which uses a circular approach.
#' The function selects blocks of data with a specified length and applies the
#' user-defined function to each bootstrap sample. The user may calibrate the
#' optimal size of the blocks by using the \code{bopt_circy} function.
#' 
#' The function adapts to the seasonal structure of the data, making it
#' suitable for time series with inherent periodicity. The choice between GSBB
#' and CGSBB methods can be made according to the specific characteristics of
#' the time series.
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
#' @param x A vector or a time series.
#' @param func A function to apply to each sample.
#' @param B A positive integer; the number of bootstrap replications.
#' @param length.block A positive integer; the length of the blocks; if
#' \code{NULL}, a default value is used based on the time series period. The
#' default value is \code{d+1}.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param method The bootstrap method to use; can be \code{"GSBB"} for
#' Generalized Seasonal Block Bootstrap or \code{"CGSBB"} for Circular
#' Generalized Seasonal Block Bootstrap.
#' @param d The length of the seasonal period in the time series.
#' @param fast.random Logical. Default is \code{FALSE}. If \code{TRUE}, uses a
#' native random seasonal block-fill path for numeric series. This is an
#' explicit opt-in because it changes the fixed-seed random trajectory.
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
#' @return An object of class \code{boodd} containing the results of the
#' bootstrap procedure and the statistic computed by the \code{func} function
#' on the original data.
#' @seealso \code{\link{blockboot}}, \code{\link{bopt_circy}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P. and Dudek, A.E. (2024). Optimal choice of bootstrap block length
#' for periodically correlated time series. \emph{Bernoulli}, \bold{30},
#' 2521-2545.
#' 
#' Dudek, A.E., Leśkow, J., Paparoditis, E. and Politis, D. (2014a). A
#' generalized block bootstrap for seasonal time series. \emph{J. Time Ser.
#' Anal.}, \bold{35}, 89-114.
#' @keywords "Bootstrap" "Periodically "Season" correlated"
#' @examples
#' 
#' set.seed(54321)
#' n <- 1000 # sample size
#'  f0 <- 1/12
#'  u <- rnorm(n, 0, 0.4)
#'  coeff=0.2
#'  b=rep(0,n)
#'  for (i in 2:(n-1)){ b[i+1]=coeff*b[i]+rnorm(1,0,0.4)}
#'  # Simulate a seasonal process with period 12
#'  X <- 5*cos(2 * pi * f0 * (1:n))+5*b * cos(2 * pi * f0 * (1:n)) + u
#'  X_ts <- ts(X)
#'  b=15 # Block length
#'  result = blockboot_seasonal(X_ts, mean, B=999, length.block=b, d=12, method="GSBB")
#'  plot(result, nclass=30)
#'  confint(result) 
#' 
#' @export
##
blockboot_seasonal <- function(x,func,B,length.block=NULL,...,method=c("GSBB","CGSBB"),d,fast.random=FALSE,
                               parallel=c("no","multicore","snow"),
                               ncpus=getOption("boodd.ncpus",1L),cl=NULL) {
  method <- match.arg(method)
  parallel <- match.arg(parallel)
  if (missing(d) || is.null(d)) {
    stop("the period 'd' must be specified")
  }
  if (is.null(length.block)) {
    # Default block length: one period plus one observation
    length.block <- d+1
  }
  .boodd_check_data(x)
  .boodd_check_func(func)
  .boodd_check_count(B)
  .boodd_check_count(d,"d")
  .boodd_check_block(length.block,length(x))
  # Test the value returned by func
  y <- as.vector(func(x,...))
  #if (!is.vector(y)) {
  #  stop("Function 'func' must return a vector")
  #}
  len <- length(y)
  cnames <- names(y)
  
  if (method[1] == "GSBB") {
    res <- blockboot_seasonal.gsbb(x,func,B,length.block,d,...,
                                   fast.random=fast.random,
                                   parallel=parallel,ncpus=ncpus,cl=cl)
  } else {
    res <- blockboot_seasonal.cgsbb(x,func,B,length.block,d,...,
                                    fast.random=fast.random,
                                   parallel=parallel,ncpus=ncpus,cl=cl)
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- c("block",method[1])
  attr(obj,"func") <- func
  return(obj)
  return(res)
}


blockboot_seasonal.gsbb <- function(x,func,B,length.block,d,...,fast.random=FALSE,
                                    parallel="no",ncpus=1L,cl=NULL) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  limit <- n-b+1
  w <- n%/%d
  # Allocate the result object
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func, list(...), B, len, parallel, ncpus, cl)
  if (!is.null(pe)) on.exit(pe$close(), add = TRUE)
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  lp<-limit %/% d
  lr<-limit %% d
  base<-rep(lp,d)
  if (lr!= 0) {
    for(i in 1:lr){
    base[i] <- base[i]+1 # base[i] contains number of possible blocks of length b that start with an observation from season i
  }} 
  seasons <- ((1 + (seq_len(s)-1)*b - 1) %% d) + 1
  seasonBase <- base[seasons]
  fixedBase <- all(seasonBase == seasonBase[1])
  offsets <- base::rep(0:(b-1),times=s)
  useNativeRandom <- isTRUE(fast.random) && is.numeric(x) &&
    is.loaded("boodd_seasonal_block_draw_fill")
  
  for (i in 1:B) {
    if (useNativeRandom) {
      nx <- .Call("boodd_seasonal_block_draw_fill", nx, x,
                  as.integer(seasons), as.integer(base), as.integer(d),
                  as.integer(b), FALSE, PACKAGE = "boodd")
    } else {
      if (fixedBase) {
        sp <- sample.int(seasonBase[1],s,replace=TRUE)
        starts <- seasons+(sp-1)*d
      } else {
        starts <- integer(s)
        for (j in seq_len(s)) {
          # Draw a number of period in which block will start
          c <- seasons[j]
          sp <-sample.int(base[c],1)
          starts[j] <- c+(sp-1)*d # index of the first observation in the selected block
        }
      }
      idx <- base::rep(starts,each=b) + offsets
      nx <- x[idx]
    }
    if (is.null(pe)) res[i,] <- func(nx[1:n],...) else pe$push(nx[1:n])
  }
  if (!is.null(pe)) res <- pe$finish()
  return(res)
}


blockboot_seasonal.cgsbb <- function(x,func,B,length.block,d,...,fast.random=FALSE,
                                    parallel="no",ncpus=1L,cl=NULL) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  w <- n%/%d
  x <- x[1:(w*d)]
  # Ensure circularity
  x <- c(x,x[1:b])
  # Allocate the result object
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func, list(...), B, len, parallel, ncpus, cl)
  if (!is.null(pe)) on.exit(pe$close(), add = TRUE)
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  seasons <- ((1 + (seq_len(s)-1)*b - 1) %% d) + 1
  # The number of periodic indices c, c+d, c+2*d, ... up to n is w
  base <- (0:(w-1))*d
  offsets <- base::rep(0:(b-1),times=s)
  useNativeRandom <- isTRUE(fast.random) && is.numeric(x) &&
    is.loaded("boodd_seasonal_block_draw_fill")
  
  for (i in 1:B) {
    if (useNativeRandom) {
      nx <- .Call("boodd_seasonal_block_draw_fill", nx, x,
                  as.integer(seasons), as.integer(rep(w, d)),
                  as.integer(d), as.integer(b), TRUE, PACKAGE = "boodd")
    } else {
      starts <- seasons + base[sample.int(w,s,replace=TRUE)]
      idx <- base::rep(starts,each=b) + offsets
      nx <- x[idx]
    }
    if (is.null(pe)) res[i,] <- func(nx[1:n],...) else pe$push(nx[1:n])
  }
  if (!is.null(pe)) res <- pe$finish()
  return(res)
}
