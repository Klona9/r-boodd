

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
#' @param x A numeric vector or time series data.
#' @param func The function to apply to each sample.
#' @param length.block A scalar or a vector indicating the lengths of the blocks. 
#' @param ... An optional additional arguments for the \code{func} function.
#' @details  This function performs block subsampling on time series data using
#'  the moving block method. 
#' It applies a specified function to each subsample defined by block lengths.
#' \code{block.sub} divides the input time series \code{x} into overlapping
#'  blocks of size \code{length.block} and applies the function \code{func} to each 
#'  block. The function \code{func} should be capable of handling a vector input and
#'  should return a single value or a vector of fixed length. The results from
#'  applying \code{func} to each block are compiled and returned as a matrix.
#' @return A matrix with rows corresponding to the results of applying \code{func} to 
#' each block. The number of columns in the matrix is equal to the length 
#' of the output of the \code{func} function.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{fieldboot}}
#' @keywords bootstrap
#' @export
#' @examples
#' # Generate a random time series of 100 elements
#' set.seed(123) # Set seed for reproducibility
#' data <- rnorm(100) # Generate random data

#' # Define a simple function to apply - here, calculating the mean
#' simpleFunc <- function(x) {
#'   mean(x)
#' }

#' # Apply block.sub with block length of 5
#' result <- block.sub(data, simpleFunc, length.block = 5)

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
