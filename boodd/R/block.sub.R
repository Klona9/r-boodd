
# ------------------------------------------------------------------------
#
# "block_sub<- function(x,func,length.block,method=c("movingblock","circular"),...) " --
#
# Block subsampling for time series using blocks of observations.
#
# ------------------------------------------------------------------------
##
#' @aliases block_sub
#' @title Block Subsampling 
#' @description Block Subsampling for Time Series Using Blocks of Observations.
#' @param x A numeric vector or time series data.
#' @param func The function to apply to each block.
#' @param length.block A scalar or a vector indicating the lengths of the blocks. 
#' @param method A character string specifying the type of block subsampling method.
#' Can be \code{"movingblock"} or \code{"circular"}:
#'   \describe{
#'     \item{\code{"movingblock"}}{divides the series into overlapping blocks.}
#'     \item{\code{"circular"}}{wraps the time series around a circle to create Circular Moving Blocks.}
#'   }
#' @param ... Optional additional arguments for the \code{func} function.
#' @details  This function performs block subsampling on time series data using
#'  the Moving or Circular Blocks methods (see Politis et al., 1999). 
#' It applies the specified function \code{func} to each subsample block whose
#'  length are defined by \code{length.block}.
#' The function \code{func} is applied to the vector \code{x} and may return either a real number or 
#' a vector. 
#' @return An object of class \code{boodd} (see \code{\link{class.boodd}}) with
#' components \code{s}, the values of \code{func} on the blocks (a vector, or a
#' matrix with one column per component of \code{func}), and \code{Tn}, the
#' value of \code{func} on the whole data. The object has the attributes
#' \code{kind}, \code{func}, \code{length.block} and \code{subsampling = TRUE}.
#' The subsampling distribution must be rescaled with the rate of convergence
#' of the statistic, so \code{confint} does not accept it (see the example).
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' 
#' Politis, D. N., Romano, J. P., & Wolf, M. (1999). Subsampling. \emph{Springer N.Y.}. 
#' 
#' @seealso \code{\link{best_block_sub_size}}, \code{\link{rate_block_sub}}.
#' @keywords "Subsampling" "Moving block"
#' @export
#' @examples
#' set.seed(123) 
#' data <- rnorm(100) 
#' result <- block_sub(data, mean, length.block = 5, method="movingblock")
#' summary(result)
#' # Confidence interval for the mean, with the rate sqrt(n)
#' n <- length(data); b <- 5
#' conf <- mean(data) - (quantile(result$s,c(0.025,0.975)) - mean(data))*sqrt(b)/sqrt(n)
#' conf[2:1]




block_sub<- function(x,func,length.block,method=c("movingblock","circular"),...) 
  {
  # Check the arguments
  .boodd_check_data(x)
  
  if (!is.function(func)) {
    stop("Argument 'func' must be a valid function.")
  }
  
  if (!(is.numeric(length.block) && all(length.block > 0))) {
    stop("Argument 'length.block' must be a positive numeric scalar or vector.")
  }
  method <- match.arg(method)  
  res <- .block_sub_values(x,func,length.block,method,...)
  y <- func(x,...)
  len <- length(y)
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(names(y))) {
    colnames(res) <- names(y)
  }
  # Object of class boodd (the values of func on the blocks are in $s)
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- paste("block subsampling",method)
  attr(obj,"func") <- func
  attr(obj,"length.block") <- length.block
  attr(obj,"subsampling") <- TRUE
  return(obj)
} 

# Matrix of the values of func on the blocks (used internally by
# best_block_sub_size and rate_block_sub)
.block_sub_values <- function(x,func,length.block,method=c("movingblock","circular"),...) {
  method <- match.arg(method)
  if (method=="movingblock") 
    block_sub.mb(x,func,length.block,...)
  else 
    block_sub.circular(x,func,length.block,...)
}





block_sub.mb<- function(x,func,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  
  # Number of blocks
  q <- n-b+1
  res <- matrix(nrow=q,ncol=len)
  
  for (idx in 1:q) {
    res[idx,] <- func(x[idx:(idx+b-1)],...)
  }
  return(res)
} 




#######################


block_sub.circular<- function(x,func,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  
  # Number of blocks
  q <- n
  res <- matrix(nrow=q,ncol=len)
  
  
  # Circular blocks 
  x <- c(x, x[1:(b - 1)])
  for (idx in 1:q) {
    res[idx, ] <- func(x[idx:(idx + b - 1)],...)
  }        
  return(res)
} 



