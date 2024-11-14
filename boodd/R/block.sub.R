

# ------------------------------------------------------------------------
#
# "block.sub<- function(x,func,length.block,method=c("movingblock","circular"),...) " --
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
#' @param method method A character string specifying the type of block subsampling method.
#' Can be \code{"movingblock"} or \code{"circular"}:
#'   \describe{
#'     \item{\code{"movingblock"}}{Divides the series into overlapping blocks, starting at each data point.}
#'     \item{\code{"circular"}}{Wraps around to the beginning of the series when reaching the end, creating circular blocks.}
#'   }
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
#' result <- block.sub(data, simpleFunc, length.block = 5, method="movingblock")




block.sub<- function(x,func,length.block,method=c("movingblock","circular"),...) 
  {
  # Argument validation
  if (!is.numeric(x) || !is.vector(x)) {
    stop("Argument 'x' must be a numeric vector or time series data.")
  }
  
  if (!is.function(func)) {
    stop("Argument 'func' must be a valid function.")
  }
  
  if (!(is.numeric(length.block) && all(length.block > 0))) {
    stop("Argument 'length.block' must be a positive numeric scalar or vector.")
  }
  method <- match.arg(method)  
  
  if (method[1]=="movingblock") 
    res=block.sub.mb(x,func,length.block,...)
  else 
    res=block.sub.circular(x,func,length.block,...)
  
  return(res)
} 





block.sub.mb<- function(x,func,length.block,...) {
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




#######################


block.sub.circular<- function(x,func,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  
  # Number of blocks
  q <- n
  res <- matrix(nrow=q,ncol=len)
  
  
  # Circular blocks 
  x <- c(x, x[1:(b - 1)])
  s <- ((n - 1)%/%b) + 1
  nx <- numeric(s * b)
  
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  pos <- 1
  for (idx in 1:q) {
    res[idx, ] <- func(x[idx:(idx + b - 1)],...)
  }        
  return(res)
} 




