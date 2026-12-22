# ------------------------------------------------------------------------
# 
# "theta_rb<-function(X,ato)" 
# 
# Compute the Extremal Index for Atomic Markov Chains Using Block Division
#
# ------------------------------------------------------------------------
##

#' Compute the Extremal Index for Atomic Markov Chains Using Regenerative
#' Blocks
#' 
#' This function divides the input dataset into blocks for an atomic Markov
#' chain and calculates the extremal index using quantile-based thresholds.
#' 
#' The function uses \code{get_blocks} to divide \code{X} into blocks according
#' to the atom \code{atom}. High quantiles from \code{X} are generated and used
#' as thresholds to compute statistics on each block, including sub-maximums
#' and block indices. These statistics are then used to calculate the extremal
#' index, a measure of extreme value clustering, across the blocks.
#' 
#' @param x A numeric vector representing the Markov chain.
#' @param ato A numeric value; the atom of the Markov chain. The name differs
#' from the argument \code{atom} of \code{\link{regenboot}}, so that
#' \code{theta_rb} can be bootstrapped by \code{regenboot} (see the example).
#' @param X,atom Former names of the arguments \code{x}, \code{ato}
#' (deprecated, still accepted with a warning).
#' @return A numeric vector representing the extremal index at various quantile
#' thresholds.
#' @seealso \code{\link{get_blocks}}, \code{\link{regenboot}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P. and Clémençon, S. (2006). Regeneration-based statistics for
#' Harris recurrent Markov chains. \emph{Lecture notes in Statistics}, vol.
#' \bold{187}, pp. 1-54, Springer.
#' 
#' Bertail, P., Clémençon, S. and Tressou, J. (2009). Extreme values statistics
#' for Markov chains via the (pseudo-) regenerative method. \emph{Extremes},
#' \bold{12}, 327–360.
#' @keywords "Atom" "Extremal "Markov "Regenerative Block" chains" index"
#' @examples
#' 
#' X = gen_mm1(1000, 1, 2)
#' thetaB <- theta_rb(X, ato=0)
#' plot(thetaB)
#' # Regenerative bootstrap of the extremal index: 'atom' is the argument of
#' # regenboot, 'ato' is passed to theta_rb
#' \donttest{
#' boo <- regenboot(X, theta_rb, B=99, atom=0, ato=0)
#' }
#' 
#' @export


theta_rb<-function(x, ato, X, atom)
{
  # The atom is called 'ato' (not 'atom'), so that it can be passed to
  # theta_rb through the ... argument of regenboot(), whose own argument
  # is 'atom'. 'atom' (used in boodd 0.2.0) is still accepted with a warning.
  if (!missing(X)) { .boodd_deprecated_arg("X", "x"); x <- X }
  if (!missing(x)) X <- x
  if (!missing(atom)) { .boodd_deprecated_arg("atom", "ato"); ato <- atom }
  # Take high level quantiles ( the extremal index is computed as a function of u
  perc=seq(from=0.9,by=0.001,length.out=100)
  u=quantile(X,perc)
  if (is.numeric(X) && is.numeric(ato) && length(ato) == 1L &&
      !anyNA(X) && !anyNA(ato) && is.loaded("boodd_theta_rb_submax")) {
    Submax <- .Call("boodd_theta_rb_submax", as.numeric(X),
                    as.numeric(ato), PACKAGE="boodd")
  } else {
    RES=get_blocks(X, ato, func=max)
    Block=RES[[2]]
    Submax=Block[,3]
  }
  n=length(X)
  n_u=length(u)
  n_b=length(Submax)
  # compute extremal index based on blocks
  num <- n_b-findInterval(u,sort(Submax))
  den <- pmax(1,n-findInterval(u,sort(X)))
  thetaB=num/den
  return(thetaB)
}
