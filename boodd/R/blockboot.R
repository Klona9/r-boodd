##
# ------------------------------------------------------------------------
#
# "blockboot(x,func,B,length.block,method,period,...)" --
#
# Block bootstrap for time series. Method names maybe abbreviated.
#
# ------------------------------------------------------------------------
##
#' @aliases blockboot
#' @title Block Bootstrap
#' @description The function applies block bootstrap methods to a time series.
#' 
#' This function allows the following block bootstrap methods to be
#' used: the Moving Block Bootstrap (Künsch (1989), Liu and Singh (1992)),
#' the Nonoverlapping Block Bootstrap (Carlstein (1986)), the Circular
#' Block Bootstrap (Politis and Romano (1992)), and the Stationary Bootstrap
#' (Politis and Romano (1994)).
#' @param x A vector or a time series.
#' @param func The function to apply to each sample.
#' @param B A positive integer; the number of bootstrap replications.
#' @param length.block A positive integer; the length of the blocks.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param method The block bootstrap method. The possible values of the \code{method} argument are: 
#'   \code{"movingblock"}, \code{"nonoverlapping"},
#'  \code{"circular"} or \code{"stationary"}.
#'  If it is not specified, the default method is \emph{"movingblock"}.
#'  Method names may be abbreviated.
#' @param moon Integer or \code{NULL}. When \code{moon = NULL} (default), \code{blockboot}
#'  performs a regular block bootstrap without subsampling. 
#'             If \code{moon} is equal to some integer value, 
#'             the function creates block bootstrap samples of size \code{moon}, drawing blocks of 
#'             length \code{length.block}. 
#'             Ensure that \code{moon} is less than 
#'             \code{n - 5}, where \code{n} is the size of the data.
#' @param replace Logical. If \code{replace = TRUE} (default), the function performs block 
#' bootstrap with replacement. If \code{replace = FALSE}, it performs Block Bootstrap 
#' Subsampling without replacement. In this case \code{moon} should be specified.
#' @param fast.random Logical. Default is \code{FALSE}. If \code{TRUE}, uses a
#' native random block-fill path for selected numeric bootstrap methods. This
#' is an explicit opt-in because it changes the fixed-seed random trajectory.
#' @param parallel A character string; the type of parallel computation used to
#' evaluate \code{func} on the bootstrap samples: \code{"no"} (default, sequential),
#' \code{"multicore"} (forked processes) or \code{"snow"} (a socket cluster).
#' \code{"snow"} works on all platforms; on Windows \code{"multicore"} is replaced
#' by \code{"snow"}. See Details.
#' @param ncpus A positive integer; the number of processes used in parallel
#' computation. Default is \code{getOption("boodd.ncpus", 1L)}.
#' @param cl An optional cluster created by \code{\link[parallel]{makeCluster}}, used
#' when \code{parallel = "snow"}. If \code{NULL}, a cluster of \code{ncpus} local
#' processes is created for the duration of the call.
#' @details Nonoverlapping Block Bootstrap (NBB) consists in cutting the original time
#' series into nonoverlapping blocks of fixed length \code{length.block} and in 
#' resampling these blocks to reconstruct a 
#' bootstrap time series.
#' Moving Block Bootstrap (MBB) consists in drawing independently overlapping blocks 
#' of fixed size \code{length.block} to reconstruct a bootstrap time series of 
#' length of the original process.
#' Circular Block Bootstrap (CBB) consists in wrapping the data on a circle and to 
#' create the corresponding overlapping blocks, so that each value of the time series 
#' appears globally the same number of times in all the blocks. This generally reduces the 
#' bias of the bootstrap distribution. 
#' Stationary Bootstrap (SB) is based on blocks with random length, which ensure that 
#' the bootstrap sample is stationary.
#'
#' With \code{parallel = "multicore"} or \code{"snow"}, the evaluations of
#' \code{func} are distributed over \code{ncpus} processes. The bootstrap samples
#' are still generated in the main R session, so for a given seed the result is the
#' same as with \code{parallel = "no"}, whatever the number of processes (provided
#' \code{func} does not itself use random numbers). Parallel computation is
#' worthwhile only when \code{func} is expensive to evaluate. With \code{"snow"},
#' the packages and global objects needed by \code{func} must be available in the
#' worker processes; see the Details of \code{\link{boots}}.
#'
#' @return An object of class \code{boodd}. When \code{replace = FALSE} (block subsampling),
#' the object carries the attribute \code{subsampling = TRUE} and
#' \code{\link{confint.boodd}} cannot be applied to it, because the subsampling
#' distribution must first be rescaled by the rate of convergence (see
#' \code{\link{rate_block_sub}}).
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' 
#' Carlstein E. (1986). The use of subseries methods for
#' estimating the variance of a general statistic from a stationary time series.
#' \emph{Annals of Statist.}, \bold{14}, 1171-1179.
#' 
#' Künsch, H. (1989). The jackknife and the bootstrap for
#' general stationary observations. \emph{Ann. Statist.}, 17, 1217-1241.
#' 
#' Liu, R. and Singh, K. (1992). Moving block jackknife and
#' bootstrap capture weak dependence. \emph{Exploring the Limits of Bootstrap.},
#' Series in Probab. Math. Statist. Wiley, New York, pp 225-248.
#' 
#' Politis, D.N. and Romano, J.P. (1994). The stationary
#' bootstrap. \emph{J. Amer. Statist. Assoc.}, \bold{89}, 1303--1313.
#' 
#' Politis, D.N. and Romano, J.P. (1992).
#' A circular block-resampling procedure for stationary data.
#' \emph{Exploring the Limits of Bootstrap.},
#' Series in Probab. Math. Statist. Wiley, New York, pp 263-270.
#' 
#' 
#' 
#' @seealso {\code{\link{boots}},
#' \code{\link{bootsemi}},
#' \code{\link{plot.boodd}},
#' \code{\link{confint.boodd}},
#' \code{\link{fieldboot}},
#' \code{\link{jack_var_block}}}.
#' @keywords "Bootstrap" "Moving block"
#' @export
#' @examples 
#' B <- 999
#' data(airquality)
#' x <- airquality$Wind
#' n <- length(x)
#' b <- floor(sqrt(n))
#' boo1 <- blockboot(x,mean,B,b,method="moving")
#' plot(boo1,main="MBB", nclass=30)
#' confint(boo1, method="all")
##

blockboot<-function (x, func, B, length.block = NULL, method = c("movingblock", 
    "nonoverlapping", "circular", "stationary"), moon=NULL, replace="TRUE",
    ..., fast.random=FALSE, parallel=c("no","multicore","snow"),
    ncpus=getOption("boodd.ncpus",1L), cl=NULL)
{
  # Check the arguments
  .boodd_check_data(x)
  .boodd_check_func(func)
  .boodd_check_count(B)
  if (!is.null(length.block)) .boodd_check_block(length.block,length(x))
  if (!is.null(moon)) .boodd_check_count(moon,"moon")
  method <- match.arg(method)
  parallel <- match.arg(parallel)
  if (is.null(length.block)) {
    defaultlen <- length(x)^(1/3)
    if (method[1] == "circular") {
      blstar <- b_star(x)[2]
    }
    else {
      blstar <- b_star(x)[1]
    }
    length.block <- ceiling(max(c(blstar, defaultlen)))
  }
  
  if (length.block >= length(x)) {
    stop("the block length must be less than the size of the time series")
  }
  y <- func(x, ...)
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  
  
  if (method[1] == "movingblock") {
    res <- blockboot.mb(x, func, B, length.block, moon, replace, ...,
                      fast.random=fast.random, parallel=parallel,
                      ncpus=ncpus, cl=cl)
  }
  else if (method[1] == "nonoverlapping") {
    res <- blockboot.nooverlap(x, func, B, length.block, moon, replace, ...,
                             fast.random=fast.random, parallel=parallel,
                      ncpus=ncpus, cl=cl)
  }
  else if (method[1] == "circular") {
    res <- blockboot.circular(x, func, B, length.block, moon, replace, ...,
                            fast.random=fast.random, parallel=parallel,
                      ncpus=ncpus, cl=cl)
  }
  else if (method[1] == "stationary") {
    res <- blockboot.stationary(x, func, B, length.block, moon, replace, ...,
                              fast.random=fast.random, parallel=parallel,
                      ncpus=ncpus, cl=cl)
  }
  if (len == 1) {
    res <- as.vector(res)
  }
  else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s = res, Tn = y)
  class(obj) <- "boodd"
  if (is.null(moon))  attr(obj, "kind") <- c("block", method[1])
  else attr(obj, "kind") <- c("sub-block", method[1])  
  attr(obj, "func") <- func
  # Block subsampling (without replacement): confint() must not be applied
  if (!isTRUE(as.logical(replace))) attr(obj, "subsampling") <- TRUE
  return(obj)
}


##
# ------------------------------------------------------------------------
#
# "blockboot.mb <- function(x,func,B,length.block,...)" --
#
# Block bootstrap for time series using moving blocks.
#
# ------------------------------------------------------------------------
##

blockboot.mb<-function (x, func, B, length.block, moonsize, rep, ...,
                       fast.random=FALSE, parallel="no", ncpus=1L, cl=NULL)
{
  n <- length(x)
  y <- func(x, ...)
  b <- length.block
  len <- length(y)
  res <- matrix(nrow = B, ncol = len)
  pe <- .boodd_par_eval(func, list(...), B, len, parallel, ncpus, cl)
  if (!is.null(pe)) on.exit(pe$close(), add = TRUE)
  q <- n - b + 1
  if (is.null(moonsize)) s <- ((n - 1)%/%b) + 1 
  else {
    if (moonsize>n-5) stop("moonsize or subsampling size should be much smaller than n")
    else s <-((moonsize - 1)%/%b) + 1
  }
  nx <- numeric(s * b)
  blockOffsets <- base::rep(0:(b-1),times=s)
  useNativeRandom <- isTRUE(fast.random) && isTRUE(as.logical(rep)) &&
    is.numeric(x) && is.loaded("boodd_blockboot_fixed_draw_fill")
  for (i in 1:B) {
    if (useNativeRandom) {
      nx <- .Call("boodd_blockboot_fixed_draw_fill", nx, x, q, b, s,
                  FALSE, PACKAGE = "boodd")
    } else {
      bb <- sample.int(q, size = s, replace = rep)
      idx <- base::rep(bb,each=b) + blockOffsets
      nx <- x[idx]
    }
    xs <- if (is.null(moonsize)) nx[1:n] else nx[1:moonsize]
    if (is.null(pe)) res[i, ] <- func(xs, ...) else pe$push(xs)
  }
  if (!is.null(pe)) res <- pe$finish()
  return(res)
}

##
# ------------------------------------------------------------------------
#
# "blockboot.nooverlap <- function(x,func,B,length.block,...)" --
#
# Block bootstrap for time series using non overlapping blocks.
#
# ------------------------------------------------------------------------
##

blockboot.nooverlap<-function (x, func, B, length.block, moonsize, rep, ...,
                              fast.random=FALSE, parallel="no", ncpus=1L, cl=NULL)
{
  n <- length(x)
  y <- func(x, ...)
  b <- length.block
  len <- length(y)
  res <- matrix(nrow = B, ncol = len)
  pe <- .boodd_par_eval(func, list(...), B, len, parallel, ncpus, cl)
  if (!is.null(pe)) on.exit(pe$close(), add = TRUE)
  q <- n%/%b
  q0<-q
  
  if (is.null(moonsize)) s <- ((n - 1)%/%b) + 1 
  else {
    if (moonsize>n-5) stop("moonsize or subsampling size should be much smaller than n")
    else { 
      s <-((moonsize - 1)%/%b) + 1
      q <-moonsize%/%b
    }
  }
  drawBlocks <- q + 1
  nx <- numeric(drawBlocks * b)
  blockOffsets <- base::rep(0:(b-1),times=q + 1)
  useNativeRandom <- isTRUE(fast.random) && isTRUE(as.logical(rep)) &&
    is.numeric(x) && is.loaded("boodd_blockboot_fixed_draw_fill")
  for (i in 1:B) {
    if (useNativeRandom) {
      nx <- .Call("boodd_blockboot_fixed_draw_fill", nx, x, q0, b,
                  drawBlocks, TRUE, PACKAGE = "boodd")
    } else {
      bb <- sample.int(q0, size = q + 1, replace = rep)
      starts <- (bb - 1) * b + 1
      idx <- base::rep(starts,each=b) + blockOffsets
      nx <- x[idx]
    }
    xs <- if (is.null(moonsize)) nx[1:n] else nx[1:moonsize]
    if (is.null(pe)) res[i, ] <- func(xs, ...) else pe$push(xs)
  }
  if (!is.null(pe)) res <- pe$finish()
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "blockboot.circular <- function(x,func,B,length.block,...)" --
#
# Block bootstrap for time series using circular blocks.
#
# ------------------------------------------------------------------------
##

blockboot.circular<-function (x, func, B, length.block,moonsize, rep, ...,
                             fast.random=FALSE, parallel="no", ncpus=1L, cl=NULL)
{
  n <- length(x)
  y <- func(x, ...)
  b <- length.block
  len <- length(y)
  res <- matrix(nrow = B, ncol = len)
  pe <- .boodd_par_eval(func, list(...), B, len, parallel, ncpus, cl)
  if (!is.null(pe)) on.exit(pe$close(), add = TRUE)
  x <- c(x, x[1:(b - 1)])
  if (is.null(moonsize)) s <- ((n - 1)%/%b) + 1 
  else {
    if (moonsize>n-5) stop("moonsize or subsampling size should be much smaller than n")
    else s <-((moonsize - 1)%/%b) + 1
  }
  nx <- numeric(s * b)
  blockOffsets <- base::rep(0:(b-1),times=s)
  useNativeRandom <- isTRUE(fast.random) && isTRUE(as.logical(rep)) &&
    is.numeric(x) && is.loaded("boodd_blockboot_fixed_draw_fill")
  for (i in 1:B) {
    if (useNativeRandom) {
      nx <- .Call("boodd_blockboot_fixed_draw_fill", nx, x, n, b, s,
                  FALSE, PACKAGE = "boodd")
    } else {
      bb <- sample.int(n, size = s, replace = rep)
      idx <- base::rep(bb,each=b) + blockOffsets
      nx <- x[idx]
    }
    xs <- if (is.null(moonsize)) nx[1:n] else nx[1:moonsize]
    if (is.null(pe)) res[i, ] <- func(xs, ...) else pe$push(xs)
  }
  if (!is.null(pe)) res <- pe$finish()
  return(res)
}

##
# ------------------------------------------------------------------------
#
# "blockboot.stationary <- function(x,func,B,length.block,...)" --
#
# Block bootstrap for time series using random length blocks taken from
# random positions. Lengths are drawn from a geometric distribution with
# mean equal to 'length.block' (p=1/b) and positions are drawn uniformly.
#
# ------------------------------------------------------------------------
##

blockboot.stationary<-function (x, func, B, length.block, moonsize, rep, ...,
                               fast.random=FALSE, parallel="no", ncpus=1L, cl=NULL)
{
  n <- length(x)
  y <- func(x, ...)
  b <- length.block
  p <- 1/b
  len <- length(y)
  res <- matrix(nrow = B, ncol = len)
  pe <- .boodd_par_eval(func, list(...), B, len, parallel, ncpus, cl)
  if (!is.null(pe)) on.exit(pe$close(), add = TRUE)
  x <- c(x, x)
  L <- numeric(n)
  target <- if (is.null(moonsize)) n else moonsize
  useNativeRandom <- isTRUE(fast.random) && isTRUE(as.logical(rep)) &&
    is.numeric(x) && p < 1 && is.loaded("boodd_blockboot_stationary_draw_fill")
  for (i in 1:B) {
    if (useNativeRandom) {
      nx <- .Call("boodd_blockboot_stationary_draw_fill",
                  numeric(target), x, as.integer(n), as.integer(target),
                  as.numeric(p), PACKAGE = "boodd")
    } else {
      K <- 0
      tot <- 0
      while (tot < n) {
        # Block lengths are geometric on {1,2,...} with mean b; for b = 1
        # (p = 1) rgeom() always returns 0, so all blocks have length 1
        nl <- if (p >= 1) 1 else rgeom(1, p)
        if (nl > 0) {
          K <- K + 1
          L[K] <- nl
          tot <- tot + nl
        }
      }
      S <- sample.int(n, K, replace = rep)
      nx <- numeric(tot)
      pos <- 1
      for (j in 1:K) {
        start <- S[j]
        b <- L[j]
        nx[pos:(pos + b - 1)] <- x[start:(start + b - 1)]
        pos <- pos + b
      }
    }
    xs <- if (is.null(moonsize)) nx[1:n] else nx[1:moonsize]
    if (is.null(pe)) res[i, ] <- func(xs, ...) else pe$push(xs)
  }
  if (!is.null(pe)) res <- pe$finish()
  return(res)
}
