

 # ------------------------------------------------------------------------
 # 
 # "jackVarField(arr,func,blocklens,...)" --
 # 
 # Jackknife estimator of the variance of function 'func' for random fields.
 # 
 # ------------------------------------------------------------------------
 #' @aliases jackVarField
 #' @title Jackknife Variance for Random Fields
 #' @description Estimates the variance of a statistic applied to random fields
 #'  using multidimensional blocks.
 #' @param arr A data array representing the random field.
 #' @param func The function to apply to each subsample of the array.
 #' @param blocklens A vector specifying the block lengths in each dimension of the array.
 #' @param ... Optional additional arguments for the \code{func} function.
 #' @details The \code{jackVarField} function computes the jackknife variance 
 #' estimator for random fields. It involves dividing the array into blocks 
 #' specified by \code{blocklens} and applying the \code{func} to these blocks.
 #'  This method is particularly useful for data with spatial or multidimensional
 #'   structure.
 #' @return Returns a scalar or a variance-covariance matrix, depending on whether the function \code{func}
 #'         is univariate or multivariate. For a function returning a vector of length p, 
 #'         the variance-covariance matrix will be of size p x p.
 #' @references Patrice Bertail and Anna Dudek (2020), 
 #'             \emph{Bootstrap for Dependent Data, with an R package} 
 #'             (by Bernard Desgraupes and Karolina Marek).
 #'             Efron, B. (1979). Bootstrap methods: an other look at the jackknife,
 #'             \emph{Ann. Statist.}, 7, 1-26.
 #'             Gray, H., Schucany, W. and Watkins, T. (1972). 
 #'             \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
 #'             Quenouille, M.H. (1949). Approximate tests of correlation in time-series,
 #'             \emph{J. Roy. Statist. Soc., Ser. B}, 11, 68-84.
 #' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
 #' @keywords Jackknife, variance estimation, random fields
 #' @export
 #' @examples
 #' # arr <- array(rnorm(1000), dim = c(10, 10, 10))
 #' # func <- function(x) { mean(x) }
 #' # blocklens <- c(2, 2, 2)
 #' # result <- jackVarField(arr, func, blocklens) 
 ##
jackVarField <- function(arr,func,blocklens,...) {
  if (any(is.nan(arr))) {
    stop("array contains NaNs")
  }
  # Test the value returned by func
  Tn <- func(arr,...)
  if (!is.vector(Tn)) {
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
  if (length(blocklens) == 1) {
    blocklens = rep(blocklens,ndims)
  }
  if (length(blocklens) != ndims) {
    stop("wrong number of block lengths")
  }
  if (any(blocklens > dlens)) {
    stop("block lengths must be less than data lengths in all dimensions")
  }
  if (any(blocklens <= 0)) {
    stop("block lengths must be positive")
  }
  blens <- blocklens
  bsize <- prod(blens)
  
  # Build the tile indices as strings defining the covering
  # of the array (exceeding values are trimmed)
  tiles <- blockTiles(blens,dlens,canExceed=FALSE)
  tnum <- length(tiles)
  V <- as.vector(arr)
  
  J <- matrix(nrow=tnum,ncol=p)
  for (i in 1:tnum) {
    narr <- arr
    # Indices of the current tile as string
    tile <- tiles[i]
    # Replace values to remove by NaN
    cmd <- paste0("narr[",tile,"] <- NaN")
    eval(parse(text=cmd))
    # Indices of the items to remove		
    bidx <- which(is.nan(narr))
    Tni <- func(V[-bidx],...)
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

