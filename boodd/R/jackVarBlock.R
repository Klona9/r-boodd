
## 
# ------------------------------------------------------------------------
# 
# "jackVarBlock(x,func,blen,...)" --
# 
# Jackknife estimator by blocks for the variance of function 'func'.
# 
# ------------------------------------------------------------------------
#' @aliases jackVarBlock
#' @title Jackknife Variance for blocks.
#' @description Estimate the variance of a statistic applied to a vector or 
#' a matrix using a jackknife procedure.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param blen an integer or a vector of integers for the block lengths.
#' @param ... optional additional arguments for the ‘func’ function.
#' @details The \code{jackVarBlock} function computes the same kind of estimator
#' but using blocks of observations of length \code{blen}. The sample
#' \code{x} is split into \deqn{T_{n-1}^{i}=func(x[-B_i]).}
#' 
#' Then
#' \deqn{J^{i}=nT_n - (n-blen) T_{n-1}^{i},}
#' \deqn{\bar{J}=\frac{1}{bnum}\sum J^{i},}
#' \deqn{V=\frac{1}{n\ bnum}\sum_{i=1}^bnum (J^{i}-\bar{J})^t(J^{i}-\bar{J}).}
#' @return return a scalar or a variance-covariance matrix depending on whether 
#' the function ‘func’ is univariate or multivariate. If the function ‘func’
#' returns a vector of length ‘p’, the variance-covariance matrix has
#' size ‘p x p’.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B. (1979). Bootstrap methods: an other look at the jackknife,
#' \emph{Ann. Statist.}, 7, 1-26.
#'
#' Gray, H., Schucany, W. and Watkins, T. (1972). 
#' \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords Jackknife
#' @export
#' @examples
#' #set.seed(1)
#' #x <- arima.sim(list(order=c(1,0,4),ar=0.5,ma=c(0.7,0.4,-0.3,-0.1)),n=101)
#' ## Jackknife variance estimator of 'func' with blocks of length blen
#' #blen <- 10
#' #V1 <- jackVarBlock(x,mean,blen)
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