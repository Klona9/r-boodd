## 
# ------------------------------------------------------------------------
# 
# "GetPseudoBlocks(x,s,eps_opt, delta_opt, p_XiXip1,m=min(X),M=max(X),func=sum,...)" 
# 
# Compute the division into the blocks for the general Markov chains.
#
# ------------------------------------------------------------------------
##
#' @aliases GetPseudoBlocks
#' @title Computing the pseudo-regenerative blocks
#' @description The function compute the splitting into the pseudo-regenerative 
#' blocks for general Markov chains. Also, this function derive a information 
#' about the regeneration times, regeneration blocks for a given parameters for 
#' thew small set.
#' @param x A numeric vector representing a Markov process.
#' @param s A center of the small ensemble.
#' @param eps_opt A radius of the ensemble.
#' @param delta_opt A lower bound of the transition probability.
#' @param p_XiXip1 A vector of the estimated transition density kernel.
#' @param m Optional numeric, the lower truncation threshold (default is min of 
#' \code{x}, no truncation of small value).
#' @param M Optional numeric, the upper truncation threshold (default is max of 
#' \code{x}, no truncation of large value).
#' @param func a function to be computed on pseudo-regeneration blocks, by default the sum.
#' @param ... Additional arguments passed to the function \code{func}.
#' @details The function begins by determining which elements of \code{x} are
#'  within an interval \eqn{[s-esp,s+eps]}. For each point meeting this criterion 
#'  we calculate a probability of regeneration 
#'  (\code{delta_opt} multiplied by conditions on \code{x} divided by \code{p_XiXip1}).
#'   The function then determines block assignments using a cumulative sum of 
#'   regeneration flags (\code{regen}). For each block, statistics such as maximum values]
#'   and lengths are calculated.
#' @return Returns a list containing:
#' \enumerate{
#'   \item A data frame with columns:
#'   \itemize{
#'     \item \code{x}: The values of the process.
#'     \item \code{Bnumber}: Block numbers assigned to each point in \code{x}.
#'     \item \code{regen}: Indicator (1 or 0) of regeneration times.
#'   }
#'   \item A matrix with columns:
#'   \itemize{
#'     \item Block number.
#'     \item Block length (number of observations).
#'     \item Truncated sum of \code{func} applied to block values.
#'     \item Total observations per block within truncation bounds.
#'     \item Winsorized sum of \code{func} on block values.
#'     \item Start index of the block.
#'     \item End index of the block.
#'   }
#'   \item Total number of regeneration times.
#' }
#' @seealso \code{\link{findBestEpsilon}},
#' \code{\link{fastNadaraya}},
#' \code{\link{regenboot}},
#' \code{\link{smallEnsemble}},
#' @keywords regenerative, bootstrap, Markov chains, small ensembles
#' @export
#' @examples 
#' n=200# the length of the process
#' # Generating the AR(1) process
#' coeff=0.75
#' X = arima.sim(n=n, list(ar = c(coeff)))
#' # Find the small ensemble with the largest number of regeneration
#' sm <- findBestEpsilon(X,s=0,plotIt=FALSE)
#' # The kernel density estimator
#' s = median(X)
#' y = X-s
#' q = quantile(abs(y),0.9)
#' S = seq(from=s-q,to=s+q,len=500)
#' h = bandw1(X)
#' f=fastNadaraya(X,h)   
#' eps = sm$epsilon
#' delta = sm$delta
#' m = sm$s
#' Pseudo_blocks=GetPseudoBlocks(X, m, eps_opt = eps, delta_opt = delta, p_XiXip1 = f,func=sum)

GetPseudoBlocks <- function(x, s, eps_opt, delta_opt, p_XiXip1,m=min(x),M=max(x),func=sum,...) {
  # Check if 'x' is a numeric vector
  
  # Check if 's', 'eps_opt', 'delta_opt', and 'p_XiXip1' are numeric and of length 1
  if (!is.numeric(s) || length(s) != 1) {
    stop("Error: 's' must be a single numeric value.")
  }
  
  if (!is.numeric(eps_opt) || length(eps_opt) != 1) {
    stop("Error: 'eps_opt' must be a single numeric value.")
  }
  
  if (!is.numeric(delta_opt) || length(delta_opt) != 1) {
    stop("Error: 'delta_opt' must be a single numeric value.")
  }
  
  if (!is.numeric(p_XiXip1)) {
    stop("Error: 'p_XiXip1' must be a single numeric value.")
  }
  
  # Proceed with the rest of the function after passing all checks
  n = NROW(x) - 1
  pregen_opt = delta_opt * (x[1:n] >= s - eps_opt) * (x[1:n] <= s + eps_opt) * 
    (x[2:(n + 1)] >= s - eps_opt) * (x[2:(n + 1)] <= s + eps_opt) / p_XiXip1
  regen = c((pregen_opt > runif(n)), 0)
  Bnumber = cumsum(c(0, regen[1:n]))
  
  if (regen[n] == 1) {
    NN = max(Bnumber)
  } else {
    NN = max(Bnumber) - 1
  }
  if (NN<=0) stop(" Not enough regeneration blocks : check stationarity or the choice of the small-set")
  
  l_n = max(Bnumber)
  dataset = cbind(1:(n + 1), x, Bnumber, regen)
  
  Submax = matrix(0, NN, 1)
  lB = matrix(0, NN, 1)
  Submax_1 = matrix(0, NN, 1)
  First = matrix(0, NN, 1)
  
  debX=matrix(0,NN,1)
  finX=matrix(0,NN,1)
  
  for (i in 1:NN) {
    aux = matrix(dataset[dataset[, 3] == i, 1:2], ncol = 2)
    First[i]=sum((aux[,2]<=M)&(m<=aux[,2])) #number of non-truncated points outside [m,M]
    Submax[i]=func(aux[(aux[,2]<=M)&(aux[,2]>=m),2])  # truncated version of function func on blocks  if m and M are different from min and max
    Submax_1[i]=func(aux[(aux[,2]<=M)&(aux[,2]>=m),2])+func((aux[,2]>M)*M) +func((aux[,2]<m)*m) # winzorized value of the function func on blocks (large value replaced by M, small value replace by m)
    lB[i] = nrow(aux)
    debX[i]=aux[1,1]
    finX[i]=aux[nrow(aux),1]
  }  
  Block=cbind(1:NN,lB,Submax,First,Submax_1,debX,finX)
  return(list(dataset, Block, l_n))
}
