## 
# ------------------------------------------------------------------------
# 
# "bandw1(y)" --
# 
# Compute the bandwidth for the Nadaraya-Watson estimators.
# 
# ------------------------------------------------------------------------
##
#' @aliases bandw1
#' @title Computing the bandwidth of the process
#' @description The function compute the bandwidth for the process using the 
#' Silverman's rule.
#' @param y A numeric vector representing a Markov process.
#' @details The function compute the optimal bandwidth of the given process \code{y}
#' using the following formula: 
#' \deqn{h=0.9An^{-1,5},}
#' where \eqn{An=\min{sample standard deviation, (sample interquartile range)/1.34}}.
#' @return A value of the optimal bandwidth. 
#' @seealso \code{\link{findBestEpsilon}},
#' \code{\link{fastNadaraya}},
#' @keywords regenerative, bootstrap, Markov chains, small ensembles
#' @export
#' @examples 
#' n=200# the length of the process
#' # Generating the AR(1) process
#' coeff=0.75
#' X = arima.sim(n=n, list(ar = c(coeff)))
#' h = bandw1(X)

bandw1 <- function(y) {
  if (!is.numeric(y)) {
    stop("Error: 'y' must be a numeric vector.")
  }
  # IQR with type 4 corresponds to the linear interpolation
  # of the empirical cdf
  C=(2*pi*sqrt(2))^(-0.2)
  iqr <- IQR(y,type=4)
  n <- length(y)
  s <- sd(y)
  return(C*min(s,(iqr/1.34)/n^0.2))
}
