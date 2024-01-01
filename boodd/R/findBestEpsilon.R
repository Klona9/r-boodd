## 
# ------------------------------------------------------------------------
# 
# "findBestEpsilon(x,s)" --
# 
# Find the best radius epsilon for the truncatures in small ensembles. The
# function returns a list with the following computed values:
#     * optimal epsilon
#     * corresponding lower bound delta
#     * estimated transition densities of Markov chain p_n(X_i,X_{i+1})
# 
# ------------------------------------------------------------------------
#' @aliases findBestEpsilon
#' @title Optimal Epsilon for Small Ensembles
#' @description 
#' Determines the optimal radius epsilon for truncatures in small ensembles. 
#' Useful for identifying the ideal small ensemble radius in a Markov process.
#' @param x A numeric vector representing a Markov process.
#' @param s A real number specifying the center of the small ensemble. 
#' Default is the median of x.
#' @param plotIt Logical; if TRUE, plots the number of regenerations as a 
#' function of the small ensemble radius.
#' @details The \code{findBestEpsilon} calculates the optimal radius epsilon and its 
#' corresponding lower bound delta for small ensembles in a Markov process. 
#' It utilizes the \code{fastNadaraya} function for estimating 
#' the transition densities \eqn{p_n(X_i,X_{i+1})} of the Markov chain. 
#' The function aims to maximize the number of regenerative blocks in the ensemble.
#' 
#' @return 
#'  Returns an object of class \code{smallEnsemble}, which is a list containing:
#'   \itemize{
#'     \item \code{s}: Center of the small ensemble.
#'     \item \code{epsilon}: Estimated optimal radius of the ensemble.
#'     \item \code{delta}: Estimated lower bound of the transition probability.
#'     \item \code{trans}: Estimated transition densities \eqn{p_n(X_i,X_{i+1})}.
#'   }
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{regenboot}}
#' @keywords regenerative, bootstrap, Markov chains, small ensembles
#' @export
#' @examples
#' \dontrun{
#' #n=2000 # the length of the process
#' ## Generating the AR(1) process
#' #sigma=1
#' #mu=0
#' #coeff=0.75
#'  #X=rep(0,n)
#'   #for (i in 2:n-1){
#'    #  X[i+1]=coeff*X[i]+rnorm(1,mu,sigma)}
#'     #  # Find the small ensemble with the largest number of regeneration
#'      #  sm <- findBestEpsilon(X,s=0,plotIt=FALSE)
#'       # }
##
findBestEpsilon <- function(x,s=median(x),plotIt=FALSE) {
  n <- length(x)-1
  y <- x-s
  q <- quantile(abs(y),0.9)
  eps <- seq(from=0,q,len=200)[-1]
  leps <- length(eps)
  
  delta <- numeric(leps)
  N_eps <- numeric(leps)
  h <- bandw1(x)
  
  # Estimator of the transition densities p_n(X_i,X_{i+1})
  p_XiXip1 <- fastNadaraya(x,h)
  if (min(p_XiXip1) == 0) {
    loc0 <- (p_XiXip1 == 0)
    # To avoid NaN when dividing by p_XiXip1
    p_XiXip1[loc0] <- 1
    p_XiXip1[loc0] <- min(p_XiXip1)/10
  } 
  
  # Kernel estimator of the transition. S is a subdivision of the
  # interval [s-q,s+q] (q is max(eps)).
  S <- seq(from=s-q,to=s+q,len=500)
  f <- naradamar(S,S,x,h)
  
  # Compute the estimation of the number of blocks for all the values of
  # epsilon
  for (j in 1:leps) {
    e <- eps[j]
    l_eps <- sum(S <= s-e)
    u_eps <- sum(S <= s+e)
    delta[j] <- min(f[l_eps:u_eps,l_eps:u_eps])
    # Indicator if pairs (X_i,X_{i+1}) located inside the interval [s-epsilon,s+epsilon]
    voisin <- (x[1:n]>=s-e)*(x[2:(n+1)]>=s-e)*(x[1:n]<=s+e)*(x[2:(n+1)]<=s+e)
    # Estimator of the number of regenerative blocks
    N_eps[j]=delta[j]*sum(voisin/p_XiXip1)
  }
  
  optidx <- which.max(N_eps)
  
  if (plotIt) {
    plot(eps,N_eps,type="l",xlab="epsilon",ylab=expression(N[eps]))
    abline(h=0,col="gray")
    abline(v=eps[optidx],col="red")
    text(eps[optidx],1,round(eps[optidx],4))
  }
  res <- list(s=s,epsilon=eps[optidx],delta=delta[optidx],trans=p_XiXip1)
  class(res) <- "smallEnsemble"
  return(res)
}

