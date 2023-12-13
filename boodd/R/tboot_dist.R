
##
# ------------------------------------------------------------------------
#
# "tboot_dist(boot_obj,comp,PLT,nn,recenter)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases tboot_dist
#' @title t-bootstrap distribution
#' @description  A function to compute and plot the t-bootstrap distribution 
#' of a statistics, when an estimator of the variance is available
#' @param boot_obj bootstrap sample
#' @param comp number of the component of the vector to be plotted
#' @param PLT bool, if =TRUE, then the bootstrap histogram and the corresponding
#'  kernel estimator of the density are printed on the same graphics else it 
#'  just return the t-bootstrap distribution
#' @param nn bool, if =TRUE, then the normal approximation is superposed 
#' to the histogram
#' @param recenter bool, it =TRUE, then the data is center.
#' @details more details
#' @returns The histogram with curves which compare the rescale centered 
#' bootstrap distribution with the normal one.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{boots}}
#' @keywords bootstrap
#' @export
#' @examples
#' \dontrun{
#' #m=0
#' #n=30
#' #alpha=0.75
#' #X=rnorm(n,mean=m)
#' #mv=function(X){
#'  #   dist=(abs(density(X)$x-quantile(X,alpha)));
#'  #   mm=min(dist);
#'  #   ind=which(dist==mm);
#'  #   v=density(X)$y[ind];
#'  #   return(c(quantile(X,alpha),alpha*(1-alpha)/(v^2*n)))}
#' ## the function mv computes the estimates of the mean and variance of the 
#' ## quantile
#' ## generate a Monte Carlo approximation of the true distribution of the 
#' ## studentized quantile
#' #dt=c()
#' #trueqt=qnorm(alpha)+m
#' #for (i in 1:9999){
#'  #   X0=rnorm(n,mean=m)
#'  #   est=mv(X0)
#'  #   dt[i]=(est[1]-trueqt)/sqrt(est[2])}
#' #resb=boots(X,mv,B=999)
#' ## compare distributions
#' #plot(ecdf(tboot_dist(resb,1)),do.points=FALSE)
#' #}

tboot_dist=function(boot_obj,comp=1,PLT=TRUE,nn=TRUE,recenter=FALSE){
  boot_obj$s=as.matrix(boot_obj$s)
  d=dim(boot_obj$s)
  dhalf=d[2]/2
  
  if (comp > dhalf) { print("Impossible to compute the bootstrap-t distribution for these components")
  }
  if (recenter){ bb=(boot_obj$s[,comp]-mean(boot_obj$s[,comp]))/sqrt(boot_obj$s[,comp+dhalf])}
  else {bb=(boot_obj$s[,comp]-boot_obj$Tn[comp])/sqrt(boot_obj$s[,comp+dhalf])}
  if (PLT==TRUE){
    hist(bb,nclass=35,freq=FALSE,main="Bootstrap-t distribution")
    lines(density(bb),col="red",type="l")}
  if (nn==TRUE) curve(dnorm,from=-3,to=3,add=TRUE,col="green",type="l")
  return(bb)
}

