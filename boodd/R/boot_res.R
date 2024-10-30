## ------------------------------------------------------------------------
# 
# "boot_res(X,n,h,kernel,t)" 
# 
# TFT Residual bootstrap
#
# ------------------------------------------------------------------------
##


#' @aliases boot_res
#' @title TFT Residual bootstrap.
#' @description TThis function generates standardized residual bootstrap replicates by transforming 
#'              Fourier coefficients of \code{X}, estimating the spectral density, and resampling.
#' @param X A numeric vector representing the input time series.
#' @param n An integer indicating the sample size used to compute the Fourier transform.
#'  By default it is the length of \code{X}.
#' @param h A numeric value specifying the bandwidth used to compute kernel in case of local bootstrap. 
#' By default it is equal \eqn{n^{-2/3}}.
#' @param kernel An integer value indicating the kernel type. Use \code{0} 
#' for the Daniell kernel or any other value for the Bartlett-Priestley (Epanechnikov) kernel.
#' @param t An integer specifying the number of bootstrap replicates to generate.
#' @details The function first centers \code{X} and calculates its Fourier coefficients. It then estimates 
#' the spectral density using \code{sdens_est} and standardizes the residuals accordingly. These 
#' standardized residuals are resampled with replacement to create bootstrap replicates.
#' @return  A matrix where each column contains a bootstrap replicate of the time series \code{X}.
#' @seealso \code{\link{tft_boot}}, \code{\link{boot_local}},
#' \code{\link{boot_wild}}
#' @keywords regenerative, bootstrap, Time Frequency Toggle 
#' @export
#' @examples 
#' # add example


boot_res<-function(X,n=length(X),h,kernel,t){
  # Test if n is even /odd
  if (n %%2 ==1){ n=n-1
  X=X[2:n]
  }
  Z<-X-mean(X)
  fourier<-fft(Z)/sqrt(n)
  foucoef<-c(Re(fourier[2:(n/2)]),Im(fourier[2:(n/2)]))
  
  periodograms<-((Re(fourier[2:(n/2)]))^2+(Im(fourier[2:(n/2)]))^2)/(2*pi)
  sdens<-sdens_est(periodograms,kernel,n,h)
  
  #attention: if n and h are such that trunc(n*h)=1, then sdens_est[1]=NA
  sqrtfreq<-sqrt(pi)*c(sqrt(sdens),sqrt(sdens))
  err<-foucoef/(sqrtfreq)
  err<-(err-mean(err))/sqrt(var(err))
  
  erg<-array(rep(0,times=t*n),dim=c(n,t))
  
  N<-(n/2-1)
  for(i in 1:t){
    neu<-sample(err,replace=TRUE)
    neu<-sqrtfreq*neu
    neu2<-neu[1:N]+1i*neu[(N+1):(n-2)]
    
    erg[,i]<-Re(fft(c(0,neu2,0,Conj(neu2[N:1])),inverse=TRUE)/sqrt(n))
    # Notice that by construction Z is centered , see Kirch and Politis for bootstrapping the mean in this context
  }
  return(erg)
}
