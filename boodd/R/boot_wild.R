## ------------------------------------------------------------------------
# 
# "boot_wild(X, n, h, kernel,t)" 
# 
# TFT wild bootstrap
#
# ------------------------------------------------------------------------
##


#' @aliases boot_wild
#' @title TFT wild bootstrap.
#' @description This function performs wild bootstrap resampling by computing Fourier coefficients 
#'              for a centered version of the input series \code{X}, estimating spectral densities, and 
#'              using these densities to construct bootstrapped time series.
#' @param X A numeric vector representing the input time series.
#' @param n An integer indicating the sample size used to compute the Fourier transform.
#'  By default it is the length of \code{X}.
#' @param h A numeric value specifying the bandwidth used to compute kernel in case of local bootstrap. 
#' By default it is equal \eqn{n^{-2/3}}.
#' @param kernel An integer value indicating the kernel type. Use \code{0} 
#' for the Daniell kernel or any other value for the Bartlett-Priestley (Epanechnikov) kernel.
#' @param t An integer specifying the number of bootstrap replicates to generate.
#' @details  The function centers process \code{X} by subtracting its mean, 
#' then computes the Fourier coefficients using 
#' the Fast Fourier Transform (FFT). These coefficients are used to compute periodograms, which 
#' are then smoothed using a spectral density estimation method based on the chosen kernel and bandwidth \code{h}.
#' Random normal samples are scaled by these smoothed spectral densities to generate bootstrapped replicates.
#' @return A matrix where each column contains a bootstrapped replicate of the time series `X`.
#' @seealso \code{\link{tft_boot}}, \code{\link{boot_res}},
#' \code{\link{boot_local}}
#' @keywords regenerative, bootstrap, Time Frequency Toggle 
#' @export
#' @examples 
#' # add example

boot_wild<-function(X,n=length(X),h,kernel,t){
  # Test if n is even /odd
  if (n %%2 ==1){ n=n-1
  X=X[2:n]
  }
  Z<-X-mean(X)
  fourier<-fft(Z)/sqrt(n)
  
  foucoef<-c(Re(fourier[2:(n/2)]),Im(fourier[2:(n/2)]))
  
  periodograms<-((Re(fourier[2:(n/2)]))^2+(Im(fourier[2:(n/2)]))^2)/(2*pi)
  
  sdens<-sdens_est(periodograms,kernel,n,h)
  
  sqrtfreq<-sqrt(pi)*c(sqrt(sdens),sqrt(sdens))
  erg<-array(rep(0,times=t*n),dim=c(n,t))
  
  N<-(n/2-1)
  for(i in 1:t){
    neu<-rnorm(n-2)
    neu<-sqrtfreq*neu
    neu2<-neu[1:(n/2-1)]+1i*neu[(n/2):(n-2)]
    erg[,i]<-Re(fft(c(0,neu2,0,Conj(neu2[N:1])),inverse=TRUE)/sqrt(n))
    # Notice that by construction Z is centered , see Kirch and Politis for bootstrapping the mean in this context
  }
  return(erg)
}
