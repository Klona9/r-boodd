

# ------------------------------------------------------------------------
#
# "block.sub<- function(x,func,length.block,...)" --
#
# Block subsampling for time series using moving blocks.
#
# ------------------------------------------------------------------------
##
#' @aliases block.sub
#' @title Block subsampling 
#' @description Block subsampling for time series using moving blocks.
#' @param x the data.
#' @param func the function to apply to each sample.
#' @param length.block a scalar or a vector of block lengths.
#' @param ... optional additional arguments for the \code{func} function.
#' @details sth
#' @return sth
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{fieldboot}}
#' @keywords bootstrap
#' @export

block.sub<- function(x,func,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  
  # Number of blocks
  q <- n-b+1
  res <- matrix(nrow=q,ncol=len)
  
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  
  for (idx in 1:q) {
    res[idx,] <- func(x[idx:(idx+b-1)],...)
  }
  return(res)
} 
