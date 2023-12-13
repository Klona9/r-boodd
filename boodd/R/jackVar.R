
## 
# ------------------------------------------------------------------------
# 
# "jackVar(x,func)" --
# 
# Jackknife estimator for the variance of function 'func'.
# 
# ------------------------------------------------------------------------
#' @aliases jackVar
#' @title Jackknife Variance for statistics based on i.i.d data.
#' @description Estimate the variance of a statistic applied to a vector or 
#' a matrix using a jackknife procedure.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param ... optional additional arguments for the ‘func’ function.
#' @details If \code{x} is a vector of length \emph{n} or a matrix
#'  with \emph{n} rows, for all \emph{i} in \code{[[1,n]]}, the statistic 
#'  \code{func} is calculated on \code{x} with its \emph{i}-th element removed:
#'  \deqn{T_{n-1}^{i}=func(x[-i])}.
#'
#' Then, for \eqn{T_n=func(x)}:
#'   \deqn{J^{i}=nT_n - (n-1) T_{n-1}^{i},}
#' \deqn{\bar{J}=\frac{1}{n}\sum J^{i},}
#' \deqn{V=\frac{1}{n(n-p)}\sum_{i=1}^n (J^{i}-\bar{J}) {}^t(J^{i}-\bar{J}),}
#' where \emph{p} is the size of the vector returned by the function \code{func}.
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
#' #x <- rnorm(101)
#' ## Function returning a single value
#' #func <- function(x) {sum(abs(x))}
#' #jackVar(x,func)
#' ## Function returning a vector with two elements
#' #mfunc <- function(x) {c(mean(abs(x)),sd(x))}
#' #jackVar(x,mfunc)
#' ## Function with additional argument
#' #funca <- function(x,p) {sum(abs(x)^p)}
#' #jackVar(x,funca,3)


##
jackVar <- function(x,func,...) {
  # Test the value returned by func
  Tn <- func(x,...)
  if (!is.vector(Tn)) {
    stop("Function 'func' must return a vector")
  }
  p <- length(Tn)
  Tnames <- names(Tn)
  if (is.matrix(x)) {
    n <- nrow(x)
  } else {
    n <- length(x)
  }
  if (n <= p) {stop("length of x must be greater than length of func(x)")}
  J <- matrix(nrow=n,ncol=p)
  for (i in 1:n) {
    if (is.matrix(x)) {
      Tni <- func(x[-i,],...)
    } else {
      Tni <- func(x[-i],...)
    }
    J[i,] <- n*Tn - (n-1)*Tni
  }
  muJ <- colMeans(J)
  V <- matrix(0,nrow=p,ncol=p)
  for (i in 1:n) {
    L <- J[i,]-muJ
    V <- V + L%*%t(L)
  }
  V <- V/(n*(n-p))
  if (!is.null(Tnames)) {
    rownames(V) <- Tnames
    colnames(V) <- Tnames
  }
  if (p == 1) {V <- as.vector(V)}
  return(V)
}
