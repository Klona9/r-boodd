##
# ------------------------------------------------------------------------
#
# best.sub.size.iid(X, func, B=999, PLT=TRUE, qq=0.75,rep=FALSE, ...) 
#
#
#
# ------------------------------------------------------------------------
##
#' @aliases best.sub.size.iid
#' @title Optimal Block Subsampling Size for IID Data
#' @description TThis function determines the optimal block size for subsampling 
#' using a distance-based method, specifically applying subsampling techniques 
#' for independent and identically distributed (i.i.d.) data. It computes 
#' Kolmogorov distances between consecutive subsampling distributions to 
#' select the most suitable block size.
#' @param X A numeric vector or data representing i.i.d. observations.
#' @param func A function to be applied to the subsamples, estimating a statistic.
#' @param B An integer; the number of bootstrap replications to be used for each subsample.
#'  Default is 999.
#' @param PLT Logical. If \code{TRUE} (default), plots the Kolmogorov distances 
#' versus subsampling sizes and intermediate regression results.
#' @param qq A numeric value in the interval (0, 1). Determines the scaling 
#' factor for subsampling sizes. Higher values result in more subsampling 
#' distributions being computed. Default is \code{0.75}.
#' @param rep Logical. If \code{TRUE}, performs moon bootstrap (subsampling with replacement). 
#' If \code{FALSE} (default), performs subsampling without replacement.
#' @param ... Optional additional arguments passed to the \code{func} function.
#' @details This function implements a procedure based on the method proposed by 
#' Bickel and Sakov (2008) for determining optimal subsampling sizes. It computes 
#' a range of subsampling distributions for sizes proportional to powers of \code{qq}. 
#' The function then evaluates the Kolmogorov distance between consecutive distributions 
#' to identify the optimal block size.
#'
#' The subsampling is done using either replacement (if \code{rep = TRUE}) or 
#' without replacement (if \code{rep = FALSE}).
#' @return Returns the optimal block size for subsampling. If \code{PLT = TRUE}, a plot of Kolmogorov 
#' distances versus subsampling sizes is also displayed. 
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Künsch, H. (1989). The jackknife and the bootstrap for
#' general stationary observations. \emph{Ann. Statist.}, 17, 1217-1241.
#' 
#' Liu, R. and Singh, K. (1992). Moving block jackknife and
#' bootstrap capture weak dependence. Exploring the Limits of Bootstrap, Wiley
#' Ser. Probab. Math. Statist. Probab. Math. Statist. Wiley, New York, pp 225-248.
#' 
#' Politis, D.N. and Romano, J.P. (1994). The stationary
#' bootstrap. \emph{J. Amer. Statist. Assoc.}, 89, 1303--1313.
#' 
#' Politis, D.N. and Romano, J.P. (1992).
#' A circular block-resampling procedure for stationary data.
#' \emph{Exploring the Limits of Bootstrap},
#' Wiley Ser. Probab. Math. Statist. Probab. Math. Statist. Wiley, New York, pp 263-270.
#' 
#' 
#' Dudek, A.E., Leśkow, J., Paparoditis, E. and Politis, D. (2014a). A
#' generalized block bootstrap for seasonal time series. \emph{J. Time Ser.
#' Anal.}, 35, 89-114.
#' 
#' Carlstein E. (1986). The use of subseries methods for
#' estimating the variance of a general statistic from a stationary time series.
#' \emph{Annals of Statist.}, 14, 1171-1179.
#' 
#' @seealso {\code{\link{block.sub}},
#' \code{\link{rate.sub}},
#' \code{\link{rate.block.sub}},
#' \code{\link{best.block.sub.size}}}.
#' @keywords bootstrap
#' @export
#' @examples 
#'  #eample
#'  #....
##


best.sub.size.iid<-function(X, func, B=999, PLT=TRUE, qq=0.75,rep=FALSE, ...)  {
  N=length(X)
  if (floor(-log(N)/log(qq))<3)  stop("choose an higher value for qq<1 (default=0.75)")                 
  TN=func(X,...)
  nb=floor(-log(N)/log(qq))
  l_b = floor((1/qq)^(4:nb))
  n_b = length(l_b)
  
  # Estimation of the rate of convergence n^alpha,  that is  alpha
  
  T_table=matrix(0,n_b,B) # matrix with subsampling distribution for subsampling sizes l_b
  
  for (i in 1:n_b)  T_table[i,]=sapply(rep(l_b[i],B), FUN=function(x){func(sample(X,size=x, replace=rep,...))})
  
  dist2= matrix(0,nrow=n_b-1, ncol=2)
  
  for (i in 2:n_b)      {
    i1=i
    i2 =i-1
    
    # Recenter and standardize the subsampling distribution (with the range)
    # Use range instead of variance to have more robust standardisation
    Z1 = T_table[i1,]
    Z2 = T_table[i2,]
    
    #	Z1 = (T[i1,]-TN)/sd(T[i1,])
    #	Z2 = (T[i2,]-TN)/sd(T[i2,])
    
    a=t(cbind(rbind(Z1,1),rbind(Z2,2)))
    a=a[order(a[,1]),]
    Kb_n1n2 = (cumsum(a[,2]==2)-cumsum(a[,2]==1))/B
    
    # compute the Kolmogorov distance between two consecutive moon (or subsampling) distribution  
    MM=max(abs(Kb_n1n2))
    dist2[i2,]=c(l_b[i1],MM)
  }
  
  # Plot distance as a function of subsampling size 
  if (PLT == TRUE) {
    plot(dist2[,1],dist2[,2])
  }
  ind=which.min(dist2[,2])
  
  return(dist2[ind,1])
}
