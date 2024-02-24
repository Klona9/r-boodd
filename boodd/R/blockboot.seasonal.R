##
# ------------------------------------------------------------------------
#
# "blockboot.seasonal <- function(x,func,B,length.block,d,...,
#    method=c("movingblock","circular"),d )" --
#
# Generalized seasonal block bootstrap (GSBB) for time series.
#
# ------------------------------------------------------------------------
##
#' @aliases blockboot.seasonal
#' @title Generalized Seasonal Block Bootstrap for Time Series.
#' @description  
#' Applies generalized block bootstrap methods, including the Generalized Seasonal Block 
#' Bootstrap (GSBB) and the Circular Generalized Seasonal Block Bootstrap (CGSBB), to 
#' periodically correlated (PC) processes in time series analysis.
#' @param x A time series vector.
#' @param func A function to apply to each sample.
#' @param B A positive integer; the number of bootstrap samples.
#' @param length.block The length of the blocks ; 
#'        if NULL, a default value is used based on the time series period.
#' @param method The bootstrap method to use; can be "GSBB" for Generalized Seasonal 
#'        Block Bootstrap or "CGSBB" for Circular Generalized Seasonal Block Bootstrap.
#' @param d The length of the seasonal period in the time series.
#' @param ... Optional additional arguments for the \code{func} function.
#' @details 
#' This function is designed to handle the bootstrapping of time series data 
#' that exhibit periodic correlation. It allows the use of two methods: 
#' GSBB, which is based on moving blocks, and CGSBB, which utilizes a circular 
#' approach. The function selects blocks of data with a specified length and 
#' applies the user-defined function to each bootstrap sample.
#'
#' The function adapts to the seasonal structure of the data, making it suitable 
#' for time series with inherent periodicity. The choice between GSBB and CGSBB 
#' methods can be made based on the specific characteristics of the time series.
#'
#' @return An object of class \code{boodd} containing the results of the bootstrap 
#'         procedure and the statistic computed by the \code{func} function.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Patrice Bertail, Anna E. Dudek. \emph{Optimal choice of bootstrap block 
#' length for periodically correlated time series}. 2022. hal-03472199v2
#' @seealso \code{\link{blockboot}}
#' @keywords Bootstrap
#' @examples
#' ts_data <- arima.sim(list(order = c(4, 0, 0), ar = c(0.7, 0.4, -0.3, -0.1)), n = 200)
#' block_length <- 50
#' period_length <- 12
#' result <- blockboot.seasonal(ts_data, mean, B = 100, length.block = block_length,
#'  d = period_length, method = "GSBB")
#' @export
##
blockboot.seasonal <- function(x,func,B,length.block=NULL,...,method=c("GSBB","CGSBB"),d) {
  method <- match.arg(method)
  if (is.null(length.block)) {
    defaultlen <- d+1
  }
  
  if (length.block >= length(x)) {
    stop("the block length must be less than the size of the time series")
  }
  # Test the value returned by func
  y <- as.vector(func(x,...))
  #if (!is.vector(y)) {
  #  stop("Function 'func' must return a vector")
  #}
  len <- length(y)
  cnames <- names(y)
  
  if (method[1] == "GSBB") {
    res <- blockboot.seasonal.gsbb(x,func,B,length.block,d,...)
  } else {
    res <- blockboot.seasonal.cgsbb(x,func,B,length.block,d,...)
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- c("block",method[1])
  attr(obj,"func") <- func
  return(obj)
  return(res)
}


blockboot.seasonal.gsbb <- function(x,func,B,length.block,d,...) { 
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  limit <- n-b+1
  w <- n%/%d
  # Allocate the result object
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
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
  
  for (i in 1:B) {
    c <- 1
    pos <- 1
    while (pos <= n) {
      # Draw a number of period in which block will start
      sp <-sample.int(base[c],1)
      idx<-c+(sp-1)*d # index of the first observation in the selected block
      nx[pos:(pos+b-1)] <- x[idx:(idx+b-1)]
      pos <- pos+b
      c <- (c+b-1)%%d+1
    }
    res[i,] <- func(nx[1:n],...)
  }
  return(res)
}


blockboot.seasonal.cgsbb <- function(x,func,B,length.block,d,...) { 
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
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  
  for (i in 1:B) {
    c <- 1
    pos <- 1
    # The number of periodic indices c, c+d, c+2*d, ... up to n is w
    base <- (0:(w-1))*d
    while (pos <= n) {
      # Draw an index
      idx <- sample(c+base,1)
      nx[pos:(pos+b-1)] <- x[idx:(idx+b-1)]
      pos <- pos+b
      c <- (c+b-1)%%d+1
    }
    res[i,] <- func(nx[1:n],...)
  }
  return(res)
}