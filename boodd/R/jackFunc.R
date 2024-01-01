# ------------------------------------------------------------------------
# 
# "jackFunc(func, ...)" --
# 
# Create a function that calculates the statistic and the jackknife variance.
# 
# ------------------------------------------------------------------------
##
#' @aliases jackFunc
#' @title Jackknife Function Constructor
#' @description 
#' Creates a vector-valued function for computing both the statistic defined by \code{func} 
#' and the estimated jackknife variance.
#' @param func The function used to compute the statistic on each sample.
#' @param ... Optional additional arguments for the \code{func} function.
#' @details 
#' The \code{jackFunc} function constructs a new function that, when applied to a data sample, 
#' calculates both the statistic specified by \code{func} and its associated jackknife variance. 
#' This newly created function is useful in generic bootstrap procedures, particularly 
#' for constructing bootstrap-t confidence intervals.
#' 
#' The jackknife method is a resampling technique used to estimate the bias and variance 
#' of a statistical estimate.
#' 
#' @return 
#' Returns a function object which, when applied to a vector, computes the specified statistic 
#' and its jackknife variance.
#' 
#' @references 
#' Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for Dependent Data, with an R package} 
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
#' \code{\link{blockboot}},
#' \code{\link{fieldboot}}.
#' 
#' @keywords 
#' jackknife, resampling, statistical analysis
#' 
#' @export
#' @examples 
#' ## Create a function to compute both estimation and variance of the empirical skewness
#' # func <- function(x) { mean((x - mean(x))^3) / (mean((x - mean(x))^2)^(3/2)) }
#' # x <- arima.sim(list(order = c(1, 0, 4), ar = 0.5, ma = c(0.7, 0.4, -0.3, -0.1)), n = 101)
#' # jf <- jackFunc(func)
#' # boo1 <- boots(x, jf, 299)
##



jackFunc <- function(func,...) {
  jf <- function(X) {
    jv <- jackVar(X,func,...)
    # diag() expects a matrix
    if (!is.matrix(jv)) {jv <- as.matrix(jv)}
    return(c(func(X,...),diag(jv)))
  }
  return(jf)
}

