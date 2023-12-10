##
# ------------------------------------------------------------------------
#
# "freqboot(x,XI,g,B,kernel="normal")" --
#
# Bootstrap in frequency domain (FDB).
#
# ------------------------------------------------------------------------
##
#' @aliases freqboot
#' @title Frequency Domain Bootstrap
#' @description 	This function implements the Frequency Domain Bootstrap (FDB).
#' @param x a vector or time series.
#' @param XI a list of functions defined on the interval \eqn{[0,\pi]}.
#' @param g a numeric function taking \code{length(XI)} arguments.
#' @param B the number of bootstrap samples.
#' @param kernel a character string which determines the smoothing kernel.
#' @param bandwidth the kernel bandwidth smoothing parameter.
#' @details The series \code{x} is supposed to be a sample of a real valued zero-mean
#' stationary time series.
#' 
#' The \code{XI} argument is a list of functions \eqn{\xi_i} (i=1,\dots,p)
#' used to define a linear functional of the form 
#' \deqn{A(\xi,f)=(  \int_{0}^{\pi}\xi_{1}(\omega)f(\omega)d\omega,\int_{0}^{\pi
#' }\xi_{2}(\omega)f(\omega)d\omega,...,\int_{0}^{\pi}\xi_{p}(\omega
#' )f(\omega)d\omega)
#' }
#' 
#' The \code{g} argument is a numeric function with \emph{p} arguments so that the statistic
#' computed by bootstrap is \eqn{T(f)=g(A(\xi,f))}.
#' 
#' An estimate of the spectral density is obtained by smoothing the periodograms of the series. The 
#' \code{kernel} argument specifies the smoothing kernel. The possible values
#' are (the names can be abbreviated):
#'   \describe{
#'     \item{\emph{"normal"}}{the Gaussian density function (the default). }
#'     \item{\emph{"epanechnikov"}}{the centered beta(2,2) density.}
#'     \item{\emph{"box"}}{the uniform density on [-1,1].}
#'   }
#' 
#' If the \code{bandwidth} argument is not specified, an optimal value is computed.
#' Refer to the package for the optimal value.
#' @return \code{freqboot} returns an object of class \code{boodd} (see \link{class.boodd}).
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' P. Bertail and A.E. Dudek (2021). Consistency of the Frequency Domain
#' Bootstrap for differentiable functionals, \emph{Electron. J. Statist.}, 15(1), 1-36.
#' 
#' Lahiri, S.N. (2003). \emph{Resampling Methods for Dependent Data}. Springer,
#' New York.
#' @seealso \code{\link{aidedboot}}.
#' @keywords frequency domain, fft, periodogram
#' @export
#' @examples 
#' set.seed(123)
#' n <- 120
#' x <- arima.sim(list(order=c(1,0,0),ar=0.7),n=n)
#' B <- 299
#' one <- function(x) {1}
#' XI <- list(cos,one)
#' g <- function(x,y) {return(x/y)}
#' # This gives an estimate for the autocorrelation of order 1
#' freqboot(x,XI,g,B,"normal")

##
freqboot <- function(x,XI,g,B,kernel="normal",bandwidth) {
  n <- length(x)
  p <- length(XI)
  # Check the arguments
  for (i in 1:p) {
    if (!is.list(XI) | !is.function(XI[[i]])) {
      stop("XI must be a list of functions")
    }
  }
  if (length(formalArgs(g)) != p) {
    stop("g must be a numeric function with as many arguments as the length of XI (",p,")")
  }
  y <- do.call(g,as.list(rep(1,p)))
  if (!is.vector(y)) {
    stop("Function 'g' must return a vector")
  }
  # 	if (missing(bandwidth)) {h <- bandw1(x)}
  if (missing(bandwidth)) {h <- sd(x)*n^(-1/3)}
  
  # Periodograms
  x <- ts(x,frequency=1)
  # Compute via FFT
  P <- spec.pgram(x,plot=FALSE,taper=0,fast=FALSE,detrend=FALSE)
  # The returned object P is scaled with factor 1/frequency(x) and without
  # the 1/(2*pi) prefix. It contains the periodograms for the positive
  # Fourier frequencies
  specs <- P$spec/(2*pi)
  freqs <- P$freq*2*pi
  n0 <- length(specs)
  
  # Precompute the \xi_i(\lambda_{jn})
  xiljn <- matrix(nrow=p,ncol=n0)
  for (i in 1:p) {
    xiljn[i,] <- XI[[i]](freqs)
  }
  
  # Precompute the smoothing coefficients
  smc <- smoothingCoefficients(n,h,kernel)
  
  # Initial statistic
  V <- numeric(p)
  for (i in 1:p) {
    V[i] <- mean(xiljn[i,]*specs)
  }
  y <- do.call(g,as.list(V))
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  cnames <- names(y)
  
  # Extend periodograms and frequencies to ]-pi,pi[
  P0 <- sum(x)^2/(2*pi*n)
  In <- c(rev(specs),P0,specs)
  ljn <- c(-rev(freqs),0,freqs)
  
  # Compute \hat{f_n} for positive Fourier frequencies
  fnhat <- numeric(n0)
  for (i in 1:n0) {
    K <- smc[(n0-i+1):(3*n0-i+1)]
    fnhat[i] <- 2*pi*mean(K*In)/h
  }
  
  # Compute \hat{\epsilon_jn}
  eps_hat <- specs/fnhat
  # Normalize by the mean
  eps_tilde <- eps_hat/mean(eps_hat)
  # Bootstrap
  for (j in 1:B) {
    # Draw epsilon values randomly with replacement
    eps_star <- sample(eps_tilde,n0,replace=TRUE)
    I_star <-fnhat*eps_star
    for (i in 1:p) {
      V[i] <- mean(xiljn[i,]*I_star)
    }
    res[j,] <- do.call(g,as.list(V))
  }
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "frequency"
  attr(obj,"func") <- g
  return(obj)
}
