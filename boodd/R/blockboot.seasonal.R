##
# ------------------------------------------------------------------------
#
# "blockboot.seasonal <- function(x,func,B,length.block,period,...,
#    method=c("movingblock","circular"),period )" --
#
# Generalized seasonal block bootstrap (GSBB) for time series.
#
# ------------------------------------------------------------------------
##
#' @aliases blockboot.seasonal
#' @title Seasonal block bootstrap.
#' @description The function applies generalized block bootstrap methods to a 
#' PC processes. 
#' This function allows the following block bootstrap methods to be used: 
#' the GSBB algorithm in version of moving blocks and the CGSBB algorithm in 
#' version of the circular.
#' @param x a time series.
#' @param func the function to apply to each sample.
#' @param B the number of bootstrap samples.
#' @param length.block length of blocks.
#' @param method the generalized block bootstrap method.
#' @param period an integer specifying the length of the period.
#' @param ... optional additional arguments for the \code{func} function.
#' @details some details
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Patrice Bertail, Anna E. Dudek. \emph{Optimal choice of bootstrap block 
#' length for periodically correlated time series}. 2022. hal-03472199v2
#' @seealso \code{\link{blockboot}}
#' @keywords Bootstrap
#' @export

#GSBB
#CGSBB
blockboot.seasonal <- function(x,func,B,length.block=NULL,...,method=c("GSBB","CGSBB"),period) {
  method <- match.arg(method)
  if (is.null(length.block)) {
    defaultlen <- period+1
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
  
  if (method[1] == "GSBB") {
    res <- blockboot.seasonal.gsbb(x,func,B,length.block,period,...)
  } else {
    res <- blockboot.seasonal.cgsbb(x,func,B,length.block,period,...)
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- c("block",method[1])
  attr(obj,"func") <- func
  return(obj)
}


blockboot.seasonal.gsbb <- function(x,func,B,length.block,period,...) { 
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  limit <- n-b+1
  # Trim the series to an entire number of periods
  w <- n%/%period
  # Allocate the result object
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  
  for (i in 1:B) {
    c <- 1
    pos <- 1
    # The number of periodic indices c, c+d, c+2*d, ... up to n is w
    base <- (0:(w-1))*period
    base <- subset(base, base <= limit) 
    while (pos <= n) {
      # Draw an index
      idx <- sample(c+base,1)
      nx[pos:(pos+b-1)] <- x[idx:(idx+b-1)]
      pos <- pos+b
      c <- (c+b-1)%%period+1
    }
    res[i,] <- func(nx[1:n],...)
  }
  return(res)
}


blockboot.seasonal.cgsbb <- function(x,func,B,length.block,period,...) { 
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  # Trim the series to an entire number of periods
  w <- n%/%period
  x <- x[1:(w*period)]
  # Ensure circularity
  x <- c(x,x[1:b])
  # Allocate the result object
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  
  for (i in 1:B) {
    c <- 1
    pos <- 1
    # The number of periodic indices c, c+d, c+2*d, ... up to n is w
    base <- (0:(w-1))*period
    while (pos <= n) {
      # Draw an index
      idx <- sample(c+base,1)
      nx[pos:(pos+b-1)] <- x[idx:(idx+b-1)]
      pos <- pos+b
      c <- (c+b-1)%%period+1
    }
    res[i,] <- func(nx[1:n],...)
  }
  return(res)
}
