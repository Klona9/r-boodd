
##
# ------------------------------------------------------------------------
#
# "tboot_dist(boot_obj,comp,PLT,nn,recenter)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases tboot_dist
#' @title t-Bootstrap Distribution Estimation
#' @description  
#' Computes and plots the t-bootstrap distribution of a statistic when an estimator of 
#' the variance is available. This function is useful for assessing the distribution of 
#' bootstrap estimates, particularly when comparing them to a normal approximation.
#' @param boot_obj A bootstrap object containing the bootstrap samples.
#' @param comp The index of the component of the vector to be plotted or analyzed.
#' @param PLT (logical) TRUE if the function plots the t-bootstrap 
#'        distribution, otherwise it only returns the computed distribution.
#' @param nn (logical) TRUE if a normal approximation is superimposed 
#'        on the histogram.
#' @param recenter (logical) TRUE if the data is recentered.
#' @param return_values (logical) TRUE if we want, that function return the vales 
#' obtained using \code{tboot_dist}.
#' @param ... A additional arguments which can be used to obtain better plot.
#'
#' @details
#' The \code{tboot_dist} function is designed to work with bootstrap samples that 
#' include estimates of both the parameter of interest and its variance. 
#' The function calculates a standardized version of the bootstrap estimates 
#' (the t-bootstrap distribution) and optionally plots this distribution.
#'
#' If \code{PLT} is TRUE, the function generates a histogram of the t-bootstrap 
#' distribution with optional normal approximation overlay if \code{nn} is TRUE. 
#' The \code{recenter} parameter controls whether the distribution is centered 
#' around the mean of the bootstrap samples.
#'
#' @return Returns a numeric vector representing the t-bootstrap distribution of 
#'         the selected component.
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

tboot_dist=function(boot_obj, comp = 1, PLT = TRUE, nn = TRUE, recenter = FALSE, return_values=FALSE,...) 
{
  boot_obj$s = as.matrix(boot_obj$s)
  d = dim(boot_obj$s)
  dhalf = d[2]/2
  if (comp > dhalf) {
    print("Impossible to compute the bootstrap-t distribution for these components")
  }
  if (recenter) {
    bb = (boot_obj$s[, comp] - mean(boot_obj$s[, comp]))/sqrt(boot_obj$s[, 
                                                                         comp + dhalf])
  }
  else {
    bb = (boot_obj$s[, comp] - boot_obj$Tn[comp])/sqrt(boot_obj$s[, 
                                                                  comp + dhalf])
  }
  if (PLT == TRUE) {
    hist(bb, freq = FALSE, nclass = 35, main = "Bootstrap-t distribution",...)
    lines(density(bb), col = "red", type = "l")
  }
  if (nn == TRUE) 
    curve(dnorm, from = -3, to = 3, add = TRUE, col = "green", 
          type = "l")
  if(return_values==TRUE)
    return(bb)
}
