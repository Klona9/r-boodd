## 
# ------------------------------------------------------------------------
# 
# "find_best_epsilon(x,s)" --
# 
# Find the best radius epsilon for the truncatures in small ensembles. The
# function returns a list with the following computed values:
#     * optimal epsilon
#     * corresponding lower bound delta
#     * estimated transition densities of Markov chain p_n(X_i,X_{i+1})
# 
# ------------------------------------------------------------------------
#' Optimal Size of Small Sets
#' 
#' Determines the optimal radius \eqn{\epsilon} of small sets, which maximizes
#' the expected number of regeneration blocks. Useful for identifying the
#' parameters for splitting a Markov chain into almost independent blocks.
#' 
#' The \code{find_best_epsilon} calculates the optimal radius \eqn{\epsilon}
#' and the corresponding lower bound \eqn{\delta} of the transition density for
#' choosing the optimal small set of a Markov chain given the center \code{s}
#' of a small set. It uses the \code{fast_nadaraya} function to estimate the
#' transition density \eqn{p_n(X_i,X_{i+1})} taken at points
#' \eqn{(X_i,X_{i+1})}.
#' 
#' @param x A numeric vector representing a Markov chain.
#' @param s A real number specifying the center of the small set. Default is
#' the median of \code{x}.
#' @param plot Logical. If \code{TRUE} plots the estimated expected number of
#' regenerations as a function of the radius \eqn{\epsilon}.
#' @param plotIt Former name of the argument \code{plot} (deprecated, still
#' accepted with a warning).
#' @return Returns an object of class \code{smallEnsemble}, which is a list
#' containing: \itemize{ \item \code{s}: the chosen center of the small set,
#' \item \code{epsilon}: estimated optimal radius of the small set, \item
#' \code{delta}: estimated lower bound of the transition density over the
#' optimal small set, \item \code{trans}: estimated values of
#' \eqn{p_n(X_i,X_{i+1})}. }
#' @seealso \code{\link{regenboot}}, \code{\link{fast_nadaraya}},
#' \code{\link{naradamar}}, \code{\link{get_blocks}},
#' \code{\link{get_pseudo_blocks}}, \code{\link{small_ensemble}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P. and Clémençon, S. (2006). Regenerative block bootstrap for
#' Markov chains. \emph{Bernoulli}, \bold{12}, 689-712.
#' @keywords "Markov "Optimal "Regenerative Block Bootstrap" chains" set" small
#' @examples
#' 
#' \donttest{
#' n=200 # the length of the process
#' # Generating the AR(1) process
#' sigma=1
#' coeff=0.75
#' X=arima.sim(n=n,list(ar=coeff, sd=sigma))
#' # Find the small ensemble with the largest number of regeneration
#' sm <- find_best_epsilon(X,s=0,plot=FALSE)
#' }
#' 
#' @export
##
find_best_epsilon <- function(x,s=median(x),plot=FALSE, plotIt) {
  # Former argument names (deprecated) are still accepted
  if (!missing(plotIt)) { .boodd_deprecated_arg("plotIt", "plot"); plot <- plotIt }
  plotIt <- plot
  n <- length(x)-1
  y <- x-s
  q <- quantile(abs(y),0.9)
  eps <- seq(from=0,q,len=200)[-1]
  leps <- length(eps)
  
  delta <- numeric(leps)
  N_eps <- numeric(leps)
  h <- bandw1(x)
  
  # Estimator of the transition densities p_n(X_i,X_{i+1})
  p_XiXip1 <- fast_nadaraya(x,h)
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
  
  if (is.loaded("boodd_epsilon_stats")) {
    eps_stats <- .Call("boodd_epsilon_stats", S, f, x, s, eps, p_XiXip1,
                       PACKAGE="boodd")
    delta <- eps_stats$delta
    N_eps <- eps_stats$N_eps
  } else {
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
