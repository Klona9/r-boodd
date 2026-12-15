
# ------------------------------------------------------------------------
# 
# "thetaARRB<-function(X)" 
# 
# Compute the Extremal Index for non-Atomic Harris Markov Chains Using Pseudo-Blocks Division
#
# ------------------------------------------------------------------------
##'

#' Compute the Extremal Index for Non-Atomic Markov Chains Using
#' Pseudo-Regenerative Blocks
#' 
#' This function divides the input dataset into pseudo-blocks for a non-atomic
#' Markov chain using a Nummelin splitting trick with estimated parameters. We
#' use the optimal small set computed by \code{\link{find_best_epsilon}}
#' function and calculate the extremal index using quantile-based thresholds.
#' 
#' The function uses \code{\link{get_pseudo_blocks}} to divide \code{X} into
#' blocks using the estimated Nummelin splitting trick. High quantiles from
#' \code{X} are generated and used as thresholds to compute statistics on each
#' block, including sub-maximums and block indices. These statistics are then
#' used to calculate the extremal index, a measure of extreme value clustering,
#' across the blocks.
#' 
#' @aliases theta_arbb thetaARRB
#' @param x A numeric vector representing the Markov chain.
#' @param X Former name of the argument \code{x} (deprecated, still accepted
#' with a warning).
#' @return A numeric vector representing the extremal index at various quantile
#' thresholds.
#' @seealso \code{\link{get_pseudo_blocks}}, \code{\link{fast_nadaraya}},
#' \code{\link{regenboot}},
#' \code{\link{small_ensemble}},\code{\link{find_best_epsilon}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P. and Clémençon, S. (2006). Regeneration-based statistics for
#' Harris recurrent Markov chains. \emph{Lecture notes in Statistics}, vol.
#' \bold{187}, pp. 1-54, Springer.
#' @keywords "Approximate "Extremal "Markov "Small Block" Regenerative chains" index" set"
#' @examples
#' 
#' \donttest{
#' coeff=0.75
#' X = arima.sim(n=200, list(ar = c(coeff)))
#' thetaB <- theta_arbb(X)
#' plot(thetaB)
#' }
#' 
#' @export

theta_arbb<-function(x, X)
{
  # Former argument names (deprecated) are still accepted
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  # find best small-set
  # Compute corresponding estimator of the kernel density estimator of the transition of time series 
  med = median(X)
  sm <- find_best_epsilon(X,s=med,plot=FALSE)
  h = bandw1(X)
  f=sm$trans   
  eps = sm$epsilon
  delta = sm$delta
  m = sm$s
  
  # Compute pseudo-regeneration blocks and the value of the maximum on each blocks 
  n=length(X)
  if (is.loaded("boodd_theta_submax")) {
    n_pairs <- n - 1
    pregen_opt <- delta * (X[1:n_pairs] >= m - eps) *
      (X[1:n_pairs] <= m + eps) *
      (X[2:n] >= m - eps) *
      (X[2:n] <= m + eps) / f
    regen <- pregen_opt > runif(n_pairs)
    Submax <- .Call("boodd_theta_submax", X, regen, m, max(X),
                    PACKAGE="boodd")
  } else {
    RES=get_pseudo_blocks(X, m, eps_opt = eps, delta_opt = delta, p_XiXip1 = f,func=max) # no truncation
    Block=RES[[2]]
    Submax=Block[,3]
  }
  
  # Take high level quantiles ( the extremal index is computed as a function of u)
  perc=seq(from=0.9,by=0.001,length.out=100)
  u=quantile(X,perc)
  # compute statistics on blocks
  n_u=length(u)
  n_b=length(Submax)
  # compute extremal index based on blocks
  
  num <- n_b-findInterval(u,sort(Submax))
  den <- pmax(1,n-findInterval(u,sort(X)))
  thetaB=num/den
  return(thetaB)
}
