
##
# ------------------------------------------------------------------------
#
# "boot_dist(boot_obj,comp,PLT,nn,recenter)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases boot_dist
#' @title Bootstrap distribution
#' @description A function to compute the rescaled and reentered bootstrap 
#' distribution and print it. Should be compared with the normal approximation 
#' (green line)
#' @param boot_obj bootstrap sample
#' @param comp umber of the component of the vector to be plotted
#' @param PLT bool, if =TRUE, then the plot is effective else it just return 
#' the centered (rescaled) bootstrap distribution (to be compared to 
#' the gaussian one)
#' @param nn bool, if =TRUE, then the normal approximation is superposed 
#' to the histogram
#' @param recenter bool, it =TRUE, then the data is center.
#' @details more details
#' @returns The histograms with curves which compare the rescale centered 
#' bootstrap distribution with the normal one.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{bootglm}}
#' @keywords bootstrap
#' @export
#' @examples
#' \dontrun{
#' #m=0
#' #n=30
#' #alpha=0.75
#' #X=rnorm(n,mean=m)
#' #mv=function(X){
#'  # dist=(abs(density(X)$x-quantile(X,alpha)));
#'  # mm=min(dist);
#'  # ind=which(dist==mm);
#'  # v=density(X)$y[ind];
#'  # return(c(quantile(X,alpha),alpha*(1-alpha)/(v^2*n)))}
#' ## the function mv computes the estimates of the mean and variance of the 
#' ## quantile
#' ## generate a Monte Carlo approximation of the true distribution of the 
#' ## studentized quantile
#' #dt=c()
#' #trueqt=qnorm(alpha)+m
#' #for (i in 1:9999){
#'  # X0=rnorm(n,mean=m)
#'  # est=mv(X0)
#'  # dt[i]=(est[1]-trueqt)/sqrt(est[2])}
#' #ressm=boots(X,mv,B=999,smooth=TRUE)
#'  ## compute the smooth bootstrap distribution of the quantile and the 
#'  ## variance of the quantile
#' ## compare distributions
#' #plot(ecdf(tboot_dist(ressm,1)),do.points=FALSE)
#' #}


boot_dist=function(boot_obj,comp=1,PLT=TRUE,nn=TRUE,recenter=FALSE){
  boot_obj$s=as.matrix(boot_obj$s)
  d=dim(boot_obj$s)
  var_star=var(boot_obj$s[,comp])
  
  if (recenter) {bb=(boot_obj$s[,comp]-mean(boot_obj$s[,comp]))/sqrt(var_star)}
  else  {bb=(boot_obj$s[,comp]-boot_obj$Tn[comp])/sqrt(var_star)}
  if (PLT==TRUE){
    hist(bb,nclass=35,freq=FALSE,main="Standardized bootstrap distribution")
    lines(density(bb),col="red",type="l")}
  if (nn==TRUE) curve(dnorm,from=-3,to=3,add=TRUE,col="green",type="l")
  return(bb)
}

