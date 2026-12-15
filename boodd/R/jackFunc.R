# ------------------------------------------------------------------------
# 
# "jack_func(func, ...)" --
# 
# Create a function that calculates the statistic and the jackknife variance.
# 
# ------------------------------------------------------------------------
##
#' Jackknife Variance Function
#' 
#' Creates a vector-valued function for computing both the statistic defined by
#' \code{func} and the estimated jackknife variance of the statistic.
#' 
#' The \code{jack_func} function constructs a new function that, when applied
#' to a data sample, calculates both the statistic specified by \code{func} and
#' its associated jackknife variance. This newly created function is useful in
#' generic bootstrap procedures, particularly for constructing bootstrap-t
#' confidence intervals.
#' 
#' @param func The function used to compute the statistic on each sample.
#' @param ... Optional additional arguments for the \code{func} function.
#' @return Returns an object, which is a function.
#' @seealso \code{\link{jack_var}}, \code{\link{boots}},
#' \code{\link{jack_var_block}}, \code{\link{jack_func_block}},
#' \code{\link{jack_func_regen}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Efron, B. (1979). Bootstrap methods: another look at the jackknife.
#' \emph{Ann. Statist.}, \bold{7}, 1-26.
#' 
#' Gray, H., Schucany, W. and Watkins, T. (1972). \emph{The Generalized
#' Jackknife Statistics}. Marcel Dekker, New York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series.
#' \emph{J. Roy. Statist. Soc., Ser. B}, \bold{11}, 68-84.
#' @keywords "Statistical "Variance Jackknife Resampling analysis" estimation"
#' @examples
#' 
#' # Create a function to compute the empirical skewness
#' func <- function(x) { mean((x - mean(x))^3) / (mean((x - mean(x))^2)^(3/2)) }
#' x <- rnorm(100)
#' # Create a function to compute the empirical skewness and its variance
#' jf <- jack_func(func)
#' # Bootstrapping of the skewness and its variance allows to construct 
#' # bootstrap-t confidence intervals
#' boo1 <- boots(x, jf, 299)
#' confint(boo1, method="all")
#' 
#' @export
##



jack_func <- function(func,...) {
  jf <- function(X) {
    jv <- jack_var(X,func,...)
    # diag() expects a matrix
    if (!is.matrix(jv)) {jv <- as.matrix(jv)}
    return(c(func(X,...),diag(jv)))
  }
  return(jf)
}
