## ------------------------------------------------------------------------
# 
# "para.boot(X,func,rdist,param,B,...)" 
# 
# Parametric Bootstrap for Statistical Functions
#
# ------------------------------------------------------------------------
##

#' @aliases para.boot
#' @title Parametric Bootstrap for Statistical Functions
#' @description It is a flexible function for bootstrapping a specified statistical 
#' function \code{func} using a parametric distribution \code{rdist} generated 
#' with estimated parameters \code{param}. The function returns a \code{boodd}
#'  object containing the values of the function over all bootstrap samples and
#'   the statistic computed over the original sample.
#' @param X The numeric vector of the observed data.
#' @param func The function, which is a statistic of interest to be bootstrapped.
#'  It should returns a vector of size `p >= 1`.
#' @param rdist  A parametric distribution generator that produces bootstrap data based on `n` 
#' (size of data) and `\code{param} (distribution parameters).
#' @param param Numeric vector. Values of parameters used to generate the bootstrap data. These can be:
#' 
#'   - the true parameter values for Monte Carlo approximation of the true distribution, or
#' 
#'   - estimated parameters, typically obtained by the maximum likelihood estimation (MLE) method.
#' @param B Number of bootstrap replications. Default is 999.
#' @param ... An additional arguments passed to \code{func}.
#' @details Function performs a parametric bootstrap, a technique that resamples 
#' data based on an assumed distribution rather than resampling the original data directly.
#'  This function generates bootstrap samples by simulating from a parametric distribution
#'  \code{rdist} with parameters \code{param} (either true or estimated).
#' 
#' The function \code{func} is computed on each bootstrap sample, generating a d
#' istribution of the statistic of interest across \code{B} replications. 
#' The resulting \code{boodd} object includes the computed statistic over the 
#' original data (\code{Tn}) and a matrix \code{s} containing the statistic values
#'  across bootstrap samples.
#' 
#' @return A \code{boodd} object containing:
#'   - \code{s}: Matrix of bootstrap replicates of \code{func}, with dimensions \code{B x p}.
#'   - \code{Tn}: Vector of \code{func} evaluated on the original data \code{X}.
#' @seealso \code{\link{tft_boot}}, \code{\link{GetBlocks}},
#' \code{\link{thetaRB}}
#' @keywords bootstrap 
#' @export
#' @examples 
#' # some example


# a flexible function to bootstap a function func using a a random generator rdist with estimated parameters "param"
# X : the data 
# func : the statistics of iterest : should ve a vector of size p>=1
# rdist : the parametric distribution used to generate the bootstrap data
# rdist is a function of two parameter n =the size of the data, param= the values of all necessary parameters
# param : value of the parameters used to generate the date (can be true value in that case the obtained distribution is a Monte-Carlo pproximation of the true distribution
#                                                            or the estimated parameters typically by m.l.e. method)
# B : number of replications
# the function return a boodd object containing s the value of the function func over all bootstrap samples and Tn the statistics over the original sample. 
para.boot<-function(X,func,rdist,param,B=999,...) {
  # Compute original function of X, of size p
  Tn=func(X)
  p=length(Tn)
  # define matrix of bootstrap results Bxp
  resb=matrix(0,B,p)
  n=length(X)
  for (i in (1:B)) {
    # generate distribution with estimated parameters
    Xb=rdist(n,par=param)
    resb[i,]=func(Xb)
  }
  resboot <- list(s = resb, Tn =Tn)
  class(resboot) <- "boodd"
  attr(resboot, "kind") <- "parametric"
  attr(resboot, "func") <- func
  return(resboot)
}