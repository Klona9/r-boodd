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
#' used: the Moving Block Bootstrap (\cite{kunsch} and \cite{LiuSi92}),
#' the Nonoverlapping Block Bootstrap (\cite{Carlstein1986}), the Circular
#' Block Bootstrap (\cite{PolRom92}), the Stationary Bootstrap
#' (\cite{PolRom94}) and the Generalized Seasonal Block Bootstrap
#' (\cite{DLPP2014}).
#' @param x A time series.
#' @param func The function to apply to each sample.
#' @param B A positive integer: the number of bootstrap samples.
#' @param length.block A length of blocks.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param method The block bootstrap method.
#' @param period An integer specifying the length of the period.
#' @details The possible values of the \code{method} argument are: 
#' \emph{"movingblock"}, \emph{"nonoverlapping"},
#' \emph{"circular"}, \emph{"stationary"} or \emph{"seasonal"}.
#' If it is not specified, the default method is \emph{"movingblock"}.
#' Method names may be abbreviated.
#' @return \code{blockboot} returns an object of class \code{boodd}. 
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' [kunsch] Künsch, H. (1989). The jackknife and the bootstrap for
#' general stationary observations. \emph{Ann. Statist.}, 17, 1217-1241.
#' 
#' [LiuSi92] Liu, R. and Singh, K. (1992). Moving block jackknife and
#' bootstrap capture weak dependence. Exploring the Limits of Bootstrap, Wiley
#' Ser. Probab. Math. Statist. Probab. Math. Statist. Wiley, New York, pp 225-248.
#' 
#' [PolRom94] Politis, D.N. and Romano, J.P. (1994). The stationary
#' bootstrap. \emph{J. Amer. Statist. Assoc.}, 89, 1303--1313.
#' 
#' [PolRom92] 
#' Politis, D.N. and Romano, J.P. (1992).
#' A circular block-resampling procedure for stationary data.
#' \emph{Exploring the Limits of Bootstrap},
#' Wiley Ser. Probab. Math. Statist. Probab. Math. Statist. Wiley, New York, pp 263-270.
#' 
#' [DLPP2014] 
#' Dudek, A.E., Le\'{s}kow, J., Paparoditis, E. and Politis, D. (2014a). A
#' generalized block bootstrap for seasonal time series. \emph{J. Time Ser.
#' Anal.}, 35, 89-114.
#' 
#' [Carlstein1986] Carlstein E. (1986). The use of subseries methods for
#' estimating the variance of a general statistic from a stationary time series.
#' \emph{Annals of Statist.}, 14, 1171-1179.
#' 
#' @seealso {\code{\link{boots}},
#' \code{\link{bootsemi}},
#' \code{\link{plot.boodd}},
#' \code{\link{confint.boodd}},
#' \code{\link{fieldboot}},
#' \code{\link{jackVarBlock}}}.
#' @keywords bootstrap
#' @export
#' @examples 
#' B <- 299
#' data(airquality)
#' x <- airquality$Wind
#' n <- length(x)
#' b <- floor(sqrt(n))
#' boo1 <- blockboot(x,mean,B,b,method="moving")
#' plot(boo1,main="MBB")
##
blockboot <- function(x,func,B,length.block=NULL,...,method=c("movingblock","nonoverlapping","circular","stationary","seasonal"),period) {
  method <- match.arg(method)
  if (is.null(length.block)) {
    defaultlen <- length(x)^(1/3)
    if (method[1] == "seasonal") {
      length.block <- ceiling(defaultlen)
    } else {
      if (method[1] == "circular") {
        # BstarCB
        blstar <- b.star(x)[2]
      } else {
        # BstarSB
        blstar <- b.star(x)[1]
      }
      length.block <- ceiling(max(c(blstar,defaultlen)))
    }
  }
  
  if (length.block >= length(x)) {
    stop("the block length must be less than the size of the time series")
  }
  # Test the value returned by func
  y <- func(x,...)
  if (!is.vector(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  
  if (method[1] == "movingblock") {
    res <- blockboot.mb(x,func,B,length.block,...)
  } else if (method[1] == "nonoverlapping") {
    res <- blockboot.nooverlap(x,func,B,length.block,...)
  } else if (method[1] == "circular") {
    res <- blockboot.circular(x,func,B,length.block,...)
  } else if (method[1] == "stationary") {
    res <- blockboot.stationary(x,func,B,length.block,...)
  } else if (method[1] == "seasonal") {
    if (missing(period)) {
      if (is.ts(x)) {
        warning("Missing 'period' argument, using the frequency of the series (",frequency(x),").")
        period <- round(frequency(x))+1
      } else {
        stop("missing 'period' argument")
      }
    }
    res <- blockboot.seasonal(x,func,B,length.block,period= round(frequency(x))+1,method="GSBB",...)
  }
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- c("block",method[1])
  attr(obj,"func") <- func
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
blockboot.mb <- function(x,func,B,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  
  # Number of blocks
  q <- n-b+1
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  for (i in 1:B) {
    # Bootstrap the blocks (represented by their starting index)
    bb <- sample(1:q,size=s,replace=TRUE)
    pos <- 1
    # Rebuild a new series with the chosen blocks
    for (idx in bb) {
      nx[pos:(pos+b-1)] <- x[idx:(idx+b-1)]
      pos <- pos+b
    }
    res[i,] <- func(nx[1:n],...)
  }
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
blockboot.nooverlap <- function(x,func,B,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  
  # Number of blocks
  q <- n %/% b
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  for (i in 1:B) {
    # Bootstrap the blocks (represented by their index)
    bb <- sample(1:q,size=q+1,replace=TRUE)
    pos <- 1
    # Rebuild a new series with the chosen blocks
    for (idx in bb) {
      start <- (idx-1)*b+1
      nx[pos:(pos+b-1)] <- x[start:(start+b-1)]
      pos <- pos+b
    }
    res[i,] <- func(nx[1:n],...)
  }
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
blockboot.circular <- function(x,func,B,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  # Ensure circularity
  x <- c(x,x[1:(b-1)])
  
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  for (i in 1:B) {
    # Bootstrap the blocks (represented by their starting index)
    bb <- sample(1:n,size=s,replace=TRUE)
    pos <- 1
    # Rebuild a new series with the chosen blocks
    for (idx in bb) {
      nx[pos:(pos+b-1)] <- x[idx:(idx+b-1)]
      pos <- pos+b
    }
    res[i,] <- func(nx[1:n],...)
  }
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
blockboot.stationary <- function(x,func,B,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  p <- 1/b
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  # Ensure circularity
  x <- c(x,x)
  
  for (i in 1:B) {
    # Generate block lengths with geometric distribution
    L <- numeric(0)
    tot <- 0
    while (tot < n) {
      nl <- rgeom(1,p)
      if (nl > 0) {
        L <- c(L,nl)
        tot <- tot + nl
      }
    }
    # Number of blocks
    K <- length(L)
    # Generate block starts with uniform distribution
    S <- sample(1:n,K,replace=TRUE)
    
    # Bootstrapped series
    nx <- numeric(tot)
    pos <- 1
    # Rebuild a new series with the chosen blocks
    for (j in 1:K) {
      start <- S[j]
      b <- L[j]
      nx[pos:(pos+b-1)] <- x[start:(start+b-1)]
      pos <- pos+b
    }
    res[i,] <- func(nx[1:n],...)
  }
  return(res)
}

