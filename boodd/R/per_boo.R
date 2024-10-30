## ------------------------------------------------------------------------
# 
# "per_boo(x, B, taper0=0) " 
# 
# Function compute the bootstrap periodograms at Fourier frequencies 
#
# ------------------------------------------------------------------------
##


#' @aliases per_boo
#' @title Bootstrap Periodogram Computation
#' @description Computes periodograms at Fourier frequencies for a time series, smooths 
#'              the periodogram to estimate the spectral density, and creates bootstrap 
#'              periodogram samples.
#' @param x Numeric vector representing the time series.
#' @param B Integer specifying the number of bootstrap replications.
#' @param taper0 Numeric value for the taper parameter in periodogram calculation (default is 0)
#' @details The function first centers the input time series and calculates its periodogram 
#' at Fourier frequencies using \code{spec.pgram}. Spectral density is then estimated by applying 
#' a kernel smoother to the periodogram values, with the smoothing bandwidth computed as 
#' \eqn{sd(x) * n^(-1/3)}. Bootstrap resampling is then performed by creating resamples 
#' of standardized residuals from the spectral density estimation.
#' @return A list containing:
#' \itemize{
#'   \item `obj`: A list with class "boodd" containing the bootstrap periodograms.
#'   \item `freqs`: A vector of Fourier frequencies used in periodogram estimation.
#' }
#' @seealso \code{\link{tft_boot}}, \code{\link{boot_res}},
#' \code{\link{boot_wild}}, \code{\link{boot_local}} 
#' @keywords regenerative, bootstrap, Time Frequency Toggle 
#' @export
#' @examples 
#' # add example


per_boo<-function (x, B, taper0=0) {
  x=x-mean(x)
  n <- length(x)
  bandwidth <- sd(x) * n^(-1/3)
  kernel="epanechnikov"
  x <- ts(x, frequency = 1)
  # computation of periodogram at Fourier frequencies
  P <- spec.pgram(x, plot = FALSE, taper = taper0, fast = FALSE, 
                  detrend = FALSE)
  # values of Periodogram
  specs <- P$spec/(2 * pi)
  # values of frequencies
  freqs <- P$freq * 2 * pi
  n0 <- length(specs)
  # estimation of density by smoothing
  smc <- smoothingCoefficients(n, bandwidth, kernel)
  # P0 <- sum(x^2)/(2 * pi * n)
  In <- c(rev(specs), specs)
  ljn <- c(-rev(freqs), freqs)
  fnhat <- numeric(n0)
  # compute smoothing weights for spectral density estimator
  for (i in 1:n0) {
    K <- smc[(n0 - i + 1):(3 * n0 - i)]
    fnhat[i] <- 2 * pi * mean(K * In)/bandwidth
  }
  res <- matrix(nrow = B, ncol = n0)
  eps_hat <- specs/fnhat
  eps_tilde <- eps_hat/mean(eps_hat)
  
  hist(eps_tilde,nclass=35,freq =FALSE)
  
  for (j in 1:B) {
    fnhat_star <- numeric(n0)
    eps_star <- sample(eps_tilde, n0, replace = TRUE)
    I_star <- fnhat * eps_star
    res[j,] = I_star[1:n0]
  }
  # returns results and frequencies
  obj <- list(s = res, Tn =specs )
  class(obj) <- "boodd"
  attr(obj, "kind") <- "Periodogram"
  attr(obj, "func") <- "spec.gram"
  return(list(obj, freqs))
}
