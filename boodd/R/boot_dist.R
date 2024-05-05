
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
#' @description This function computes the rescaled and recentered bootstrap
#'  distribution from a given bootstrap object. It optionally plots this 
#'  distribution and superimposes a normal approximation for comparison.
#' @param boot_obj A bootstrap object containing the bootstrap samples.
#' @param comp The index of the component of the vector to be plotted or analyzed.
#' @param PLT (logical) TRUE if the function plots the distribution, 
#'        otherwise it returns only the computed distribution.
#' @param nn (logical) TRUE if a normal approximation is superimposed 
#'        on the histogram.
#' @param recenter (logical) TRUE if  the data is recentered.
#' @param return_values (logical) TRUE if we want, that function return the vales 
#' obtained using \code{boot_dist}.
#' @details The function adjusts the bootstrap samples based on the \code{recenter} 
#' parameter and computes a standardized version of the selected component of 
#' the bootstrap samples. If \code{PLT} is \code{TRUE}, it generates a histogram of the 
#' standardized distribution with optional normal approximation overlay if \code{nn} 
#' is \code{TRUE}.
#' @returns  A numeric vector representing the rescaled and optionally recentered 
#'         bootstrap distribution of the selected component.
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


boot_dist=function(boot_obj,comp=1,PLT=TRUE,nn=TRUE,recenter=FALSE, return_values=FALSE){
  boot_obj$s=as.matrix(boot_obj$s)
  d=dim(boot_obj$s)
  var_star=var(boot_obj$s[,comp])
  
  if (recenter) {bb=(boot_obj$s[,comp]-mean(boot_obj$s[,comp]))/sqrt(var_star)}
  else  {bb=(boot_obj$s[,comp]-boot_obj$Tn[comp])/sqrt(var_star)}
  if (PLT==TRUE){
    hist(bb,nclass=35,freq=FALSE,main="Standardized bootstrap distribution")
    lines(density(bb),col="red",type="l")}
  if (nn==TRUE) curve(dnorm,from=-3,to=3,add=TRUE,col="green",type="l")
  if (return_values==TRUE)
    return(bb)
}