## 
# ------------------------------------------------------------------------
# 
# "jackFunc(func)" --
# 
# 
# ------------------------------------------------------------------------
##
#' @aliases jackFunc
#' @title Create a function that calculates the statistic and the jackknife 
#' variance.
#' @description Create a vector-valued function that calculates both the 
#' statistics defined by 'func' and the estimated jackknife variance. 
#' @param func the function to apply to each sample.
#' @param ... optional additional arguments for the \code{func} function.
#' @details The \code{jackFunc} function creates a vector-valued function that
#' calculates both the statistics defined by 'func' and the estimated
#' jackknife variance. This function can then be used in generic bootstrap
#' procedure to construct bootstrap-t confidence intervals.
#' @return return a function object that takes a single vector argument.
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
#' \emph{J. Roy. Statist. Soc., Ser. B}, 11, 68-84.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,.
#' @seealso {\code{\link{regenboot}}, \code{\link{blockboot}},
#' \code{\link{fieldboot}}.}
#' @keywords Jackknife
#' @export
#' @examples
#' ## Create a function to compute both estimation and variance of the empirical skewness
#' #func <- function(x) {mean((x-mean(x))^3)/(mean((x-mean(x))^2)^(3/2))}
#' #x <- arima.sim(list(order=c(1,0,4),ar=0.5,ma=c(0.7,0.4,-0.3,-0.1)),n=101)
#' #jf <- jackFunc(func)
#' #boo1 <- boots(x,jf,299)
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

