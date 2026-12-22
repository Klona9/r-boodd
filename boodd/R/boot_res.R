## ------------------------------------------------------------------------
# 
# "boot_res(X,n,h,kernel,t)" 
# 
# TFT Residual bootstrap
#
# ------------------------------------------------------------------------
##


#' TFT Residual Bootstrap.
#' 
#' The residual bootstrap is used to bootstrap the Fourier coefficients for the
#' Time Frequency Toggle (TFT)-Bootstrap (see Kirch and Politis (2011)).
#' 
#' The function first centers \code{X} and calculates its Fourier coefficients.
#' It then estimates the spectral density using a kernel density estimator with
#' parameters kernel \code{kernel} and bandwidth \code{h}, which standardizes
#' the residuals accordingly. These standardized residuals are resampled with
#' replacement to create bootstrap replicates.
#' 
#' @param x A numeric vector representing a time series.
#' @param n An integer; by default is the length of time series \code{x} but
#' allows for a smaller sample size m to perform moon bootstrap.
#' @param bandwidth A positive numeric value specifying the bandwidth used to
#' compute the kernel estimator in case of local bootstrap. By default it is
#' equal to \eqn{n^{-2/3}}.
#' @param kernel An integer value indicating the kernel type. Use \code{0} for
#' the Daniell kernel or any other value for the Bartlett-Priestley
#' (Epanechnikov) kernel (by default).
#' @param t An integer indicating the number of bootstrap replications.
#' @param X,h Former names of the arguments \code{x}, \code{bandwidth}
#' (deprecated, still accepted with a warning).
#' @return A matrix where each column contains a bootstrap replicate of the
#' time series \code{X}.
#' @author We are grateful to Claudia Kirch for providing the original code in
#' \code{R}.
#' @seealso \code{\link{tft_boot}}, \code{\link{boot_local}},
#' \code{\link{boot_wild}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Kirch, C. and Politis, D. N. (2011). TFT-Bootstrap: Resampling time series
#' in the frequency domain to obtain replicates in the time domain,
#' \emph{Annals of Statistics}, \bold{39}, 1427-1470.
#' @keywords "Fast "Frequency Bootstrap Fourier Transform" and domain" time
#' @examples
#' 
#' # see the mother function tft_boot
#' 
#' @export


boot_res<-function(x,n=length(x),bandwidth,kernel,t, X, h){
  # Former argument names (deprecated) are still accepted
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  if (!missing(h)) { .boodd_deprecated_arg("h", "bandwidth"); bandwidth <- h }
  if (!missing(bandwidth)) h <- bandwidth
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
