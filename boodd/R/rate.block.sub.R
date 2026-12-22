##
# ------------------------------------------------------------------------
#
# "rate_block_sub(X, func, B=999, n_b=99, q=0.75, PLT=TRUE, ...)" --
#
# Block subsampling for time series with rate of convergence estimation
#
# ------------------------------------------------------------------------
##
#' Block Subsampling for Time Series with Convergence Rate Estimation
#' 
#' Performs block subsampling for a time series with an estimation of the
#' convergence rate of a given statistic. The function constructs subsampling
#' distributions of specified sizes, estimates the convergence rate and
#' asymptotic bias, and provides optional diagnostic plots.
#' 
#' The function \code{rate_block_sub} performs block subsampling, specifically
#' suited for time series data, estimates the convergence rate
#' \eqn{n^{-\alpha}} and the approximation rate \eqn{n^{-\beta}} between the
#' true distribution and the asymptotic one.
#' 
#' @param x A numeric vector or a time series.
#' @param func The function to be estimated using block subsampling.
#' @param n_b A positive integer; the number of subsampling distributions to be
#' constructed, with block sizes ranging from \eqn{\lfloor n^{1/3}\rfloor} to
#' \eqn{\lfloor n^{3/4}\rfloor}, where \eqn{n} is the sample size. A warning is issued if \code{n_b} is smaller than 6, since the
#' estimation of the rate may then fail or be unreliable.
#' @param q A numeric value in the interval \eqn{(0.5, 1)}; it is used to
#' calculate the interquantile range which estimates the rate of convergence.
#' @param plot A logical value; By default it is \code{TRUE}, plots graphics
#' and intermediate regression results. It must be given with its full name, since it follows the \code{...} argument.
#' @param ... Additional arguments for the \code{func} function.
#' @param X,PLT Former names of the arguments \code{x}, \code{plot}
#' (deprecated, still accepted with a warning).
#' @return A list containing: \item{alpha}{The estimated rate of convergence.}
#' \item{beta}{The estimated approximation rate.} \item{obj}{An object of class
#' \code{boodd} with the optimized subsampling distribution.}
#' @seealso \code{\link{rate_sub}}, \code{\link{best_block_sub_size}},
#' \code{\link{best_sub_size_iid}}, \code{\link{block_sub}},
#' \code{\link{boots}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P., Politis, D., Romano, J. (1999). On Subsampling Estimators with
#' Unknown Rate of Convergence. \emph{ Journal of the American Statistical
#' Association}, \bold{94}, 569-579.
#' @keywords "Convergence Subsampling estimation" rate
#' @examples
#' 
#' set.seed(12345)
#' n = 500 # sample size
#' ts = arima.sim(n=n,model=list(ar=c(0.4)))*sqrt(1-0.4^2) # Generating an AR(1) 
#' # process with variance 1
#' # Moon MBB without replacement with estimated rate
#' reb=rate_block_sub(ts,mean,plot=TRUE)
#' 
#' @export


rate_block_sub<-function(x, func, n_b=99, q=0.75, ..., plot=TRUE, X, PLT) {
  # Former argument names (deprecated) are still accepted
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  if (!missing(PLT)) { .boodd_deprecated_arg("PLT", "plot"); plot <- PLT }
  PLT <- plot
  # Check the arguments
  .boodd_check_data(X,"x")
  .boodd_check_func(func)
  # With very few subsampling sizes the regressions used to estimate the
  # rate cannot be computed or are unreliable
  if (n_b < 6) {
    warning("Argument 'n_b' is too small (n_b < 6): the estimation of the rate ",
            "may fail or be unreliable. Use a larger value of 'n_b' (default 99).")
  }

  N=length(X)
  TN=func(X,...)
  s = N^(1/(n_b-1)*4/7)
  l_b = floor(N^(1/3)*c(1,cumprod(rep(s,n_b-1))))
  n_b = length(l_b)
  
  if ((q<=1/2) | (q>=1)) stop("Higher quantile for interquantile range estimation should be bigger than 1/2")
  
  q2=q
  q1=1-q
  T_matrix=matrix(0,n_b,N)
  # Estimation of the rate of convergence n^alpha,  that is  alpha
  
  qq=matrix(0,n_b,3) # computation of quantiles of subsampling distribution resp. median , q1 and q2 quantiles
  
  for (i in 1:n_b) {
    T_matrix[i,]=.block_sub_values(X,func,l_b[i],method="circular",...)
    qq[i,]=quantile(T_matrix[i,],c(0.5,q1,q2))
  }
  # Plot data and print results of estimation only of PLT=TRUE
  llb=-log(l_b)
  diff=log(qq[,3]-qq[,2])
  rate_est=lm(diff~llb)
  if (PLT == TRUE) {
    oldpar <- par(no.readonly = TRUE)  
    on.exit(par(oldpar))               
    
    par(mfrow = c(1, 2))               
    plot(llb, diff)
    abline(rate_est$coeff, col = "red")
    summary(rate_est)
  }
  
  alpha=lm(log(qq[,3]-qq[,2])~llb)$coeff[2]
  
  # Estimation of bias : rate of convergence to asymptotic ( beta) 
  
  datareg= matrix(0,nrow=n_b/2, ncol=2)
  l1=floor(0.7*N)
  l2=floor(0.8*N)+1
  for (i in 1:(n_b/2)) {
    i1=i
    i2 =i+n_b/2
    
    # Recenter and standardize the subsampling distribution (with the range)
    # Use range instead of variance to have more robust standardisation
    
    Z1 = (T_matrix[i1,]-qq[i1,1])/sd(T_matrix[i1,])
    Z2 = (T_matrix[i2,]-qq[i2,1])/sd(T_matrix[i2,])
    
    a=t(cbind(rbind(Z1,1),rbind(Z2,2)))
    a=a[order(a[,1]),]
    Kb_n1n2 = (cumsum(a[,2]==2)-cumsum(a[,2]==1))/(2*N)
    
    # Mean at several point close to 0.75 quantile
    
    MM=mean(log(abs(Kb_n1n2[l1:l2])))
    datareg[i,]=c(MM,llb[i])
    
  }
  
  d=data.frame(yy=datareg[,1],xx=datareg[,2])
  reg = lm(yy ~xx, data=d,subset = !apply(d, 1, is.bad))
  beta = coef(reg)[2]
  
  if (PLT == TRUE) { 
    oldpar <- par(no.readonly = TRUE)  
    on.exit(par(oldpar)) 
    
    plot(d$xx,d$yy)
    T1 = seq(min(d$xx),max(d$xx),length=100)
    grille = data.frame(xx = T1)
    # intervalles de confiance sur les 100 valeurs 
    ICdte = predict(reg,newdata=grille,interval="confidence",level=0.95)
    # confidence intervals for slope
    matlines(grille$xx,cbind(ICdte),lty=c(1,2,2),col=1) 
    par(mfrow=c(1,1))
  }
  # determination of the closest subsampling distribution, close to asymptotically optimal choice of b
  b_opt=N^(1/(2*abs(alpha)+1))
  ind=which.min(abs(l_b-b_opt))
  # reconstruction of the subsampling distribution on the right scale (so that confint.boodd is valid
  sub_opt=sort(TN+(T_matrix[ind,]-qq[ind,1])*l_b[ind]^alpha/N^alpha)
  obj <- list(s = sub_opt, Tn = TN )
  class(obj) <- "boodd"
  attr(obj, "kind") <- "subsampling with rates estimation"
  attr(obj, "func") <- func
  
  names(alpha)="alpha"
  names(beta)="beta"                   
  return(list(alpha,beta,obj))
}


