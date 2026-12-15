## 
# ------------------------------------------------------------------------
# 
# "bandw1(y)" --
# 
# Compute the bandwidth for the kernel density estimators.
# 
# ------------------------------------------------------------------------
##
#' Computing the Bandwidth of the Kernel Density Estimators.
#' 
#' The function computes the bandwidth of a smoothed kernel density estimator
#' using Silverman's rule.
#' 
#' The function computes the bandwidth with Silverman's rule of thumb
#' (Silverman, 1986, eq. 3.31): \deqn{h = 0.9 \, A \, n^{-1/5},} where \eqn{n}
#' is the length of \code{y} and \eqn{A = \min\{\hat{\sigma}, IQR/1.34\}},
#' \eqn{\hat{\sigma}} being the empirical standard deviation of the data and
#' \eqn{IQR} the empirical interquartile range (computed with \code{quantile}
#' type 4, i.e. by linear interpolation of the empirical cdf). The factor
#' \eqn{n^{-1/5}} applies to the whole of \eqn{A}. If \eqn{A} is zero (for
#' instance when more than half of the observations are equal),
#' \eqn{\hat{\sigma}} is used instead, then \eqn{|y_1|}, then 1, as in
#' \code{\link[stats]{bw.nrd0}}.
#' 
#' @param x A numeric vector representing a Markov process or a vector of
#' points.
#' @param y Former name of the argument \code{x} (deprecated, still accepted
#' with a warning).
#' @return A positive number; the Silverman's rule of thumb bandwidth.
#' @seealso \code{\link{find_best_epsilon}}, \code{\link{fast_nadaraya}}.
#' @references Silverman, B. W. (1986). \emph{Density Estimation for Statistics
#' and Data Analysis}. Chapman and Hall, London.
#' 
#' Tsybakov, A. B. (2009). \emph{Introduction to Nonparametric Estimation}.
#' Springer, New York.
#' @keywords "Markov "Regenerative "Small bootstrap" chains" ensembles"
#' @examples
#' 
#' n=200# the length of the process
#' # Generating the AR(1) process
#' coeff=0.75
#' X = arima.sim(n=n, list(ar = c(coeff)))
#' h = bandw1(X)
#' 
#' @export

bandw1 <- function(x, y) {
  # Former argument names (deprecated) are still accepted
  if (!missing(y)) { .boodd_deprecated_arg("y", "x"); x <- y }
  if (!missing(x)) y <- x
  if (!is.numeric(y)) {
    stop("Error: 'x' must be a numeric vector.")
  }
  n <- length(y)
  if (n < 2) {
    stop("Error: 'x' must contain at least 2 observations.")
  }
  s <- sd(y)
  # IQR with type 4 corresponds to the linear interpolation
  # of the empirical cdf
  iqr <- IQR(y,type=4)
  A <- min(s,iqr/1.34)
  # Same fallbacks as stats::bw.nrd0 when the spread estimate is zero
  if (!(A > 0)) A <- s
  if (!(A > 0)) A <- abs(y[1])
  if (!(A > 0)) A <- 1
  return(0.9*A*n^(-1/5))
}
