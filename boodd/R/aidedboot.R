##
# ------------------------------------------------------------------------
#
# "aidedboot(x,XI,g,B,order,kernel,bandwidth)" --
#
# Aided Frequency Bootstrap (AFB).
#
# ------------------------------------------------------------------------
##
#' @aliases aidedboot
#' @title Aided Frequency Bootstrap
#' @description The Aided Frequency Bootstrap (AFB) is a variation of the Frequency
#' Domain Bootstrap (FDB). The idea is to fit a sieve AR(p) model and to generate
#' the corresponding bootstrapped time series (by resampling centered residuals) with 
#' periodogram \eqn{I^{\ast}_{AR}}.
#' Then we estimate the quotient of the two 
#' spectral densities \eqn{q(\omega)=\frac{f(\omega)}{f_{AR}(\omega)}} and generate 
#' bootstrap periodogram by multiplying \eqn{I^{\ast}_{AR}} by this quantity 
#' \eqn{q(\omega)=\frac{f(\omega)}{f_{AR}(\omega)}}.
#' 
#' @param x A numeric vector representing a time series.
#' @param XI A list of functions defined on the interval \eqn{[0, \pi]}.
#' @param g A numeric function taking \code{length(XI)} as arguments.
#' @param B A positive integer; the number of bootstrap samples.
#' @param order The order of the autoregressive sieve process (integer). 
#'        If not specified, it is set by default as
#'        \deqn{\left \lfloor  4 * (length(x) \log(length(x)))^{1/4}\right \rfloor.}
#' @param kernel A character string specifying the smoothing kernel. The possible choices are: 
#' \code{"normal"}, \code{"box"} and \code{"epanechnikov"}.
#' @param bandwidth The kernel bandwidth smoothing parameter. If missing, the bandwidth 
#' is automatically computed by \code{\link{bandw1}}.
#' @details 
#' The idea underlying the Aided Frequency Bootstrap is
#' importance sampling. It was introduced by Kreiss and Paparoditis (2003) and
#' allows to better mimic the asymptotic covariance structure of the
#' periodogram in the bootstrap world. Kreiss and Paparoditis (2003)
#' considered a spectral density which is easy to estimate (typically based on
#' a sieve AR representation of the time series), say \eqn{f_{AR}(\omega)}.
#' The integrals are approximated by the Riemann sums
#' \eqn{\frac{2\pi}{n}\sum_{j}\xi_i(\lambda_j)I_n(\lambda_j)} over the positive
#' Fourier frequencies \eqn{\lambda_j=2\pi j/n}, \eqn{0<\lambda_j<\pi}, where \eqn{I_n}
#' is the periodogram. Since \eqn{\gamma(h)=2\int_0^\pi\cos(h\omega)f(\omega)d\omega},
#' the choice \eqn{\xi_i(\omega)=\cos(h\omega)} gives half of the autocovariance
#' of order \eqn{h}.
#' The argument \code{x} is supposed to be a sample of a real valued zero-mean
#' stationary time series.
#'
#' The autoregressive sieve process of order \eqn{l=l(n)} is modelled as
#' \deqn{X_{t}=\sum_{k=1}^{l}\psi_{k}X_{t-k}+\epsilon_{t}}
#' with \eqn{E(\epsilon_{t})=0, Var(\epsilon_{t})=\sigma^{2}(l)}.
#'
#' We estimate functionals of the spectral density \eqn{T(f)} of the form
#' \deqn{
#'  T(f)=g(A(\xi,f))
#' }
#' where \eqn{g} is a third order differentiable function,
#' \deqn{A(\xi,f)=\left(  \int_{0}^{\pi}\xi_{1}(\omega)f(\omega)d\omega,\int_{0}^{\pi
#' }\xi_{2}(\omega)f(\omega)d\omega,\dots,\int_{0}^{\pi}\xi_{p}(\omega
#' )f(\omega)d\omega\right)
#' }
#' and
#' \deqn{
#'  \xi=(\xi_{1},\dots,\xi_{p}): [0,\pi] \rightarrow R^p.
#' } 
#'
#' If the \code{order} argument is not specified, its default value is
#' \eqn{l=\left \lfloor  (4*(n\log(n))^{1/4})\right \rfloor}, where \code{n} is the length of \code{x}.
#'
#' The \code{kernel} argument has the same meaning as in the \code{\link{freqboot}}
#' function.
#' @return \code{aidedboot} returns an object of class \code{boodd} 
#' (see \link{class.boodd}).
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#'
#' Kreiss, J.-P. and Paparoditis, E. (2003). Autoregressive aided
#' periodogram bootstrap for time series. \emph{Ann. Stat.} \bold{31} 1923--1955.
#' 
#' @seealso \code{\link{freqboot}}.
#' @keywords Bootstrap "Frequency domain" Periodogram
#' @export
#' @examples 
#' n <- 200
#' x <- arima.sim(list(order=c(4,0,0),ar=c(0.7,0.4,-0.3,-0.1)),n=n)
#' B <- 299
#' one <- function(x) {1}
#' XI <- list(cos,one)
#' g <- function(x,y) {return(x/y)}
#' ord <- 2*floor(n^(1/3))
#' boo <- aidedboot(x,XI,g,B,order=ord) 
#' plot(boo)
##
aidedboot <- function(x,XI,g,B,order=NULL,kernel="normal",bandwidth) {
  # Check the arguments
  .boodd_check_data(x)
  .boodd_check_func(g,"g")
  .boodd_check_count(B)
  # Centre the series: the periodogram at frequency 0, which enters the
  # smoothed spectral density, depends on the level of the series
  x <- x - mean(x)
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
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'g' must return a vector")
  }
  if (missing(bandwidth)) {h <- bandw1(x)} else {h <- bandwidth}
  if (is.null(order)) {
    #ln <- floor(n^0.25/sqrt(log(n)))
    ln <- floor(4*(n/log(n))^0.25)
  } else {
    ln <- order
  }
  if (n <= ln) {
    stop("length of series must be greater than order")
  }
  
  # Initial periodograms
  x <- ts(x,frequency=1)
  P <- spec.pgram(x,plot=FALSE,taper=0,fast=FALSE,detrend=FALSE)
  specs <- P$spec/(2*pi)
  freqs <- P$freq*2*pi
  n0 <- length(specs)
  P0 <- sum(x)^2/(2*pi*n)
  I_n <- c(rev(specs),P0,specs)
  
  # Precompute the \xi_i(\lambda_{jn})
  xiljn <- matrix(nrow=p,ncol=n0)
  for (i in 1:p) {
    xiljn[i,] <- XI[[i]](freqs)
  }
  
  # Precompute the smoothing coefficients
  smc <- smoothingCoefficients(n,h,kernel)
  smc_windows <- lapply(seq_len(n0), function(i) {
    smc[(n0-i+1):(3*n0-i+1)]
  })
  
  # Initial statistic
  # Riemann sum (2*pi/n) * sum_j xi(lambda_j) I_n(lambda_j) approximating
  # A(xi,f) = int_0^pi xi(w) f(w) dw (it was the mean of the terms before,
  # i.e. the integral divided by pi)
  V <- numeric(p)
  for (i in 1:p) {
    V[i] <- (2*pi/n)*sum(xiljn[i,]*specs)
  }
  y <- do.call(g,as.list(V))
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  cnames <- names(y)
  
  # Fit the linear autoregressive sieve process
  fit <- arima(x, order=c(ln,0,0))
  coeffs <- coef(fit)
  psi <- coeffs[1:ln]
  J <- 1:ln
  ar_transfer <- numeric(n0)
  for (i in 1:n0) {
    f <- freqs[i]
    eijf <- complex(modulus=1,argument=-f*J)
    ar_transfer[i] <- Mod(1-sum(psi*eijf))^(-2)
  }
  ar_transfer0 <- Mod(1-sum(psi))^(-2)
  eps_hat <- residuals(fit)
  # Remove the first ln values and center on the mean
  eps_hat <- eps_hat[-(1:ln)]
  eps_tilde <- eps_hat - sum(eps_hat)/(n-ln)
  
  # Bootstrap
  for (j in 1:B) {
    # Draw epsilon values randomly with replacement
    eps_star <- sample(eps_tilde,n-ln,replace=TRUE)
    
    # Reconstruct the bootstrapped series
    xstar <- numeric(n)
    xstar[1:ln] <- x[1:ln]
    for (i in (ln+1):n) {
      xstar[i] <- sum(psi*xstar[(i-1):(i-ln)]) + eps_star[i-ln]
    }
    
    # Compute the periodograms of the xstar series
    P <- spec.pgram(ts(xstar,frequency=1),plot=FALSE,taper=0,fast=FALSE,detrend=FALSE)
    I_star_tilde <- P$spec/(2*pi)
    
    # Compute \hat{f} for the Fourier frequencies
    sigma2 <- sum(eps_star^2)/(n-ln)
    fhat <- ar_transfer*sigma2/(2*pi)
    # Complete fhat by symmetry
    fhat0 <- ar_transfer0*sigma2/(2*pi)
    fhat <- c(rev(fhat),fhat0,fhat)
    
    # Compute \hat{q} for the Fourier frequencies
    QIf <- I_n/fhat
    qhat <- numeric(n0)
    for (i in 1:n0) {
      K <- smc_windows[[i]]
      qhat[i] <- 2*pi*mean.default(K*QIf)/h
    }
    I_star <- I_star_tilde*qhat
    V <- numeric(p)
    for (i in 1:p) {
      V[i] <- (2*pi/n)*sum(xiljn[i,]*I_star)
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
  attr(obj,"kind") <- "aided"
  attr(obj,"func") <- g
  return(obj)
}
