##
# ------------------------------------------------------------------------
#
# "rate.block.sub(X, func, B=999, n_b=99, q=0.75, PLT=TRUE, ...)" --
#
# Block subsampling for time series with rate of convergence estimation
#
# ------------------------------------------------------------------------
##
#' @aliases rate.block.sub
#' @title Block subsampling for time series with rate of convergence estimation
#' @description Performs block subsampling on time series data with an estimated rate of convergence. 
#' The function constructs subsampling distributions of specified sizes, estimates the convergence rate 
#' and asymptotic bias, and provides optional visualization.
#' @param X A vector of time series data.
#' @param func The function to be estimated using block subsampling.
#' @param n_b An integer specifying the number of subsampling distributions to be constructed, 
#' with block sizes approximately ranging from \eqn{N^{1/3}} to \eqn{N^{3/4}}.
#' @param q A quantile in the interval \eqn{(0.5, 1)}; used to construct the interquantile 
#' range as an estimator of the rate of convergence.
#' @param PLT A logical value; if TRUE, plots graphics and intermediate regression results.
#' @param ... Additional arguments for the \code{func} function.
#' @details TThe function \code{rate.block.sub} performs block subsampling, specifically 
#' suited for time series data, estimating the convergence rate \eqn{(n^\alpha)} and bias rate 
#' \eqn{(\beta)} based on the block size sequences. 
#'
#' The parameter \code{q} specifies the quantile used in calculating the interquantile range 
#' to estimate the rate of convergence. If \code{PLT} is TRUE, intermediate regression results 
#' and diagnostic plots are displayed to visualize the rate estimation.
#' 
#' The block subsampling sizes are chosen as a sequence of lengths, ranging from \eqn{N^{1/3}} 
#' to \eqn{N^{3/4}} based on the \code{n_b} parameter.
#' @return A list containing:
#' \item{alpha}{The estimated rate of convergence.}
#' \item{beta}{The estimated bias rate of convergence.}
#' \item{obj}{An object of class \code{boodd} with the optimized subsampling distribution.}
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' B. Efron, R. Tibshirani(1993). \emph{An Introduction to the
#' Bootstrap}, Chapman and Hall.
#' 
#' A. C. Davison, D. Hinkley (1997). \emph{Bootstrap Methods and Their
#'  Application}, Cambridge Series in Statistical and Probabilistic Mathematics.
#' @seealso \code{\link{plot.boodd}}, \code{\link{confint.boodd}}, 
#' \code{\link{rate.sub}}, \code{\link{block.sub}}.
#' @keywords bootstrap
#' @export
#' @examples 
#' #some example


rate.block.sub<-function(X, func, n_b=99, q=0.75, PLT=TRUE, ...) {
  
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
    T_matrix[i,]=block.sub(X,func,l_b[i],method="circular",...)
    qq[i,]=quantile(T_matrix[i,],c(0.5,q1,q2))
  }
  # Plot data and print results of estimation only of PLT=TRUE
  llb=-log(l_b)
  diff=log(qq[,3]-qq[,2])
  rate_est=lm(diff~llb)
  if (PLT == TRUE) { 
    par(mrow=c(1,2))
    plot(llb,diff)
    abline(rate_est$coeff,col="red")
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
    plot(d$xx,d$yy)
    T1 = seq(min(d$xx),max(d$xx),length=100)
    grille = data.frame(xx = T1)
    # intervalles de confiance sur les 100 valeurs 
    ICdte = predict(reg,newdata=grille,interval="confidence",level=0.95)
    # confidence intervals for slope
    matlines(grille$xx,cbind(ICdte),lty=c(1,2,2),col=1) 
    par(mrow=c(1,1))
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


