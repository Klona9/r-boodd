# ------------------------------------------------------------------------
# 
# "jack_var_field(arr,func,length.block,...)" --
# 
# Jackknife estimator of the variance of function 'func' for random fields.
# 
# ------------------------------------------------------------------------
#' Jackknife Variance for Random Fields Based on Blocks
#' 
#' Estimates the variance of a statistic applied to random fields using
#' non-overlapping multidimensional blocks.
#' 
#' The \code{\link{jack_var_field}} function computes the jackknife variance
#' estimator for random fields. It involves dividing the array into
#' non-overlapping blocks of size specified by \code{length.block} and applying
#' the function \code{func}, having output size equal to \emph{p}, to the data
#' with each block removed in turn. Finally, an empirical variance of the
#' obtained values is computed. This method is particularly useful for data
#' with spatial or multidimensional structure.
#' 
#' @param arr A multidimensional real-valued array; it represents a random
#' field on a grid of dimension equal to dimension of the \code{arr}.
#' @param func The function applied to each bootstrap sample.
#' @param length.block An integer or vector of integers; it specifies the block
#' lengths for blocks. If a scalar is provided, the same block length is used
#' for all dimensions.
#' @param ... Optional additional arguments for the \code{func} function.
#' @return Returns a scalar or a covariance matrix, depending on whether the
#' function \code{func} is univariate or multivariate. For a function returning
#' a vector of length \emph{p}, the output will be a covariance matrix of size
#' \emph{p x p}.
#' @seealso \code{\link{jack_var}}, \code{\link{jack_func}},
#' \code{\link{blockboot}}, \code{\link{jack_var_block}},
#' \code{\link{jack_func_regen}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Carlstein, E. (1986). The use of subseries methods for estimating the
#' variance of a general statistic from a stationary time series. \emph{Annals
#' of Statist.}, \bold{14}, 1171-1179.
#' 
#' Gray, H., Schucany, W. and Watkins, T. (1972). \emph{The Generalized
#' Jackknife Statistics}. Marcel Dekker, New York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series.
#' \emph{J. Roy. Statist. Soc., Ser. B}, \bold{11}, 68-84.
#' @keywords "Multidimensional "Statistical Blocks" Jackknife Resampling analysis"
#' @examples
#' 
#' arr <- array(rnorm(1000), dim = c(10, 10, 10))
#' func <- function(x) { mean(x) }
#' length.block <- c(2, 2, 2)
#' result <- jack_var_field(arr, func, length.block) 
#' 
#' @export
##
jack_var_field <- function(arr,func,length.block,...) {
  # Check the arguments
  .boodd_check_data(arr,"arr",array.ok=TRUE)
  .boodd_check_func(func)
  .boodd_check_block(length.block,dim(arr),len=length(dim(arr)),strict=FALSE)
  if (any(is.nan(arr))) {
    stop("array contains NaNs")
  }
  # Test the value returned by func
  Tn <- func(arr,...)
  if (!is.vector(Tn) || is.list(Tn)) {
    stop("Function 'func' must return a vector")
  }
  p <- length(Tn)
  Tnames <- names(Tn)	
  dlens <- dim(arr)
  n <- prod(dlens)
  ndims <- length(dlens)
  if (ndims < 2) {
    stop("expected at least 2-dimensional array")
  }
  if (length(length.block) == 1) {
    length.block = rep(length.block,ndims)
  }
  if (length(length.block) != ndims) {
    stop("wrong number of block lengths")
  }
  if (any(length.block > dlens)) {
    stop("block lengths must be less than data lengths in all dimensions")
  }
  if (any(length.block <= 0)) {
    stop("block lengths must be positive")
  }
  blens <- length.block
  bsize <- prod(blens)
  
  # Build linear indices for the non-overlapping blocks. This avoids
  # reconstructing a full temporary array for each jackknife deletion.
  idxarr <- array(seq_len(n),dim=dlens)
  tileStarts <- expand.grid(lapply(seq_len(ndims), function(k) {
    blens[k]*(seq_len(dlens[k]%/%blens[k])-1)+1
  }), KEEP.OUT.ATTRS=FALSE)
  tnum <- nrow(tileStarts)
  blockIndices <- lapply(seq_len(tnum), function(i) {
    ranges <- Map(function(start,len) start:(start+len-1),
                  as.integer(tileStarts[i,]),blens)
    as.vector(do.call("[", c(list(idxarr),ranges)))
  })
  data <- as.vector(arr)
  
  J <- matrix(nrow=tnum,ncol=p)
  for (i in 1:tnum) {
    bidx <- blockIndices[[i]]
    Tni <- func(data[-bidx],...)
    J[i,] <- (n*Tn - (n-bsize)*Tni)/bsize
  }
  muJ <- colMeans(J)
  V <- matrix(0,nrow=p,ncol=p)
  for (i in 1:tnum) {
    L <- J[i,]-muJ
    V <- V + L%*%t(L)
  }
  V <- bsize*V/(n*tnum)
  if (!is.null(Tnames)) {
    rownames(V) <- Tnames
    colnames(V) <- Tnames
  }
  if (p == 1) {V <- as.vector(V)}
  return(V)
}
