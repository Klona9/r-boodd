
##
# ------------------------------------------------------------------------
#
# "tboot_dist(boot_obj,comp,PLT,nn,recenter)" --
#
#
# ------------------------------------------------------------------------
##
#' Computation of the Bootstrap-t Distribution
#' 
#' Computes and plots the bootstrap-t distribution of a statistic when an
#' estimator of the variance is available.
#' 
#' The \code{tboot_dist} function is designed to work with bootstrap samples
#' that include estimates of both the parameters of interest and their
#' variances. The function calculates a studentized version of the bootstrap
#' distribution (the bootstrap-t distribution) and optionally plots this
#' distribution and the normal approximation.
#' 
#' @param boot_obj A \code{boodd} object containing the bootstrap values of
#' eventually a multivariate statistic of size \eqn{p} (first \eqn{p} columns)
#' and its variance (last \eqn{p} columns).
#' @param comp The index of the component of the statistic to be plotted.
#' @param plot Logical. If \code{TRUE} (default), then the function plots the
#' bootstrap-t distribution, otherwise it only returns the computed
#' distribution.
#' @param nn Logical. If \code{TRUE} (default), then a normal approximation is
#' superimposed on the histogram.
#' @param recenter Logical. If \code{TRUE}, then the data is recentered by the
#' bootstrap mean of the statistic. By default it is \code{FALSE}.
#' @param return_values Logical. If \code{TRUE}, the function returns the
#' values obtained using \code{tboot_dist}. By default it is \code{FALSE}.
#' @param ... Additional arguments affecting the plot produced (e.g., nclass,
#' main, ylim,...).
#' @param PLT Former name of the argument \code{plot} (deprecated, still
#' accepted with a warning).
#' @return Optionally returns a numeric vector representing the bootstrap-t
#' distribution of the selected component.
#' @seealso \code{\link{boots}}, \code{\link{class.boodd}},
#' \code{\link{jack_var}}, \code{\link{confint.boodd}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Efron, B., Tibshirani, R. (1993). \emph{An Introduction to the Bootstrap},
#' Chapman and Hall.
#' @keywords "Bootstrap-t" Studentization
#' @examples
#' 
#' set.seed(5)
#' m=0
#' n=100
#' X=rnorm(n,mean=m)
#' mv=function(X){
#'   c(mean(X), var(X)/length(X))}
#' # the function mv computes the estimates of the mean and variance of the mean
#' resb=boots(X,mv,B=999)
#' # compare distributions
#' tboot_dist(resb,1)
#' 
#' 
#' @export

tboot_dist=function(boot_obj, comp = 1, plot = TRUE, nn = TRUE, recenter = FALSE, return_values=FALSE,..., PLT) 
{
  # Former argument names (deprecated) are still accepted
  if (!missing(PLT)) { .boodd_deprecated_arg("PLT", "plot"); plot <- PLT }
  PLT <- plot
  boot_obj$s = as.matrix(boot_obj$s)
  d = dim(boot_obj$s)
  dhalf = d[2]/2
  if (comp > dhalf) {
    message("Impossible to compute the bootstrap-t distribution for these components")
  }
  if (recenter) {
    bb = (boot_obj$s[, comp] - mean(boot_obj$s[, comp]))/sqrt(boot_obj$s[, 
                                                                         comp + dhalf])
  }
  else {
    bb = (boot_obj$s[, comp] - boot_obj$Tn[comp])/sqrt(boot_obj$s[, 
                                                                  comp + dhalf])
  }
  if (PLT == TRUE) {
    hist(bb, freq = FALSE, nclass = 35, main = "Bootstrap-t distribution",...)
    lines(density(bb), col = "red", type = "l")
  }
  # the normal density is added to the histogram, so only when PLT = TRUE
  if (PLT == TRUE && nn == TRUE) 
    curve(dnorm, from = -3, to = 3, add = TRUE, col = "green", 
          type = "l")
  if(return_values==TRUE)
    return(bb)
}
