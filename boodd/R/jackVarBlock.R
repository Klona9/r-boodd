# ------------------------------------------------------------------------
# 
# "jackVarBlock(x, func, blen, ...)" --
# 
# Jackknife estimator by blocks for the variance of function 'func'.
# 
# ------------------------------------------------------------------------
##
#' @aliases jackVarBlock
#' @title Block Jackknife Variance Estimator
#' @description 
#' Estimates the variance of a statistic applied to a vector or a matrix 
#' using a block jackknife procedure.
#' @param x A vector or a matrix representing the data.
#' @param func The function to apply to each sample for calculating the statistic.
#' @param blen An integer or a vector of integers specifying the block 
#' lengths for the jackknife procedure.
#' @param ... Optional additional arguments for the \code{func} function.
#' @details 
#' The \code{jackVarBlock} function extends the jackknife variance estimation to block data. 
#' The data \code{x} is divided into blocks of length \code{blen}, and the function \code{func} 
#' is applied to the data with each block removed in turn. This approach is particularly useful 
#' for dependent data, where traditional jackknife methods may not be appropriate.
#'
#' The variance-covariance matrix is calculated based on these recalculated statistics and the 
#' original statistic \deqn{T_n = func(x)}, using the block jackknife formula.
#' 
#' @return 
#' Returns a scalar or a variance-covariance matrix, depending on whether the function \code{func} 
#' is univariate or multivariate. For a function returning a vector of length 
#' p, the variance-covariance matrix will be of size p x p.
#' 
#' @references 
#' Patrice Bertail and Anna Dudek (2020), 
#' \emph{Bootstrap for Dependent Data, with an R package} 
#' (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B. (1979). Bootstrap methods: another look at the jackknife, 
#' \emph{Ann. Statist.}, 7, 1-26.
#' 
#' Gray, H., Schucany, W. and Watkins, T. (1972). \emph{The Generalized Jackknife Statistics}. 
#' Marcel Dekker, New York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series, 
#' \emph{J. Roy. Statist. Soc., Ser. B}, 
#' 11, 68-84.
#' 
#' @seealso 
#' \code{\link{regenboot}}, 
#' \code{\link{blockboot}}
#' 
#' @keywords 
#' jackknife, variance estimation, resampling, blocks
#' 
#' @export
#' @examples 
#' # set.seed(1)
#' # x <- arima.sim(list(order = c(1, 0, 4), ar = 0.5, ma = c(0.7, 0.4, -0.3, -0.1)), n = 101)
#' ## Jackknife variance estimator of 'func' with blocks of length blen
#' # blen <- 10
#' # V1 <- jackVarBlock(x, mean, blen)
##

jackVarBlock <- function(x,func,blen,...) {
  # Test the value returned by func
  Tn <- func(x,...)
  if (!is.vector(Tn)) {
    stop("Function 'func' must return a vector")
  }
  n <- length(x)
  if (n <= blen) {stop("blen must be less than length of x")}	
  bnum <- n%/%blen
  p <- length(Tn)
  Tnames <- names(Tn)	
  J <- matrix(nrow=bnum,ncol=p)
  for (i in 1:bnum) {
    # Indices of the block to remove
    bidx <- ((i-1)*blen+1):(i*blen)
    Tni <- func(x[-bidx],...)
    J[i,] <- (n*Tn - (n-blen)*Tni)/blen
  }
  muJ <- colMeans(J)
  V <- matrix(0,nrow=p,ncol=p)
  for (i in 1:bnum) {
    L <- J[i,]-muJ
    V <- V + L%*%t(L)
  }
  V <- blen*V/(n*bnum)
  if (!is.null(Tnames)) {
    rownames(V) <- Tnames
    colnames(V) <- Tnames
  }
  if (p == 1) {V <- as.vector(V)}
  return(V)
}