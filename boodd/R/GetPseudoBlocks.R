## 
# ------------------------------------------------------------------------
# 
# "GetPseudoBlocks(x,s,eps_opt, delta_opt, p_XiXip1)" 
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
#' @details The function begins by determining which elements of \code{x} are
#'  within an interval \eqn{[s-esp,s+eps]}. For each point meeting this criterion 
#'  we calculate a probability of regeneration 
#'  (\code{delta_opt} multiplied by conditions on \code{x} divided by \code{p_XiXip1}).
#'   The function then determines block assignments using a cumulative sum of 
#'   regeneration flags (\code{regen}). For each block, statistics such as maximum values]
#'   and lengths are calculated.
#' @return Returns a list containing:
#' \enumerate{
#'   \item A matrix with columns:
#'   \itemize{
#'     \item \code{x}: The values of the process \code{x}.
#'     \item \code{Bnumber}: A cumulative sum that effectively assigns a block number to each point in \code{x}.
#'     \item \code{regen}: If 1, it denotes the regeneration times.
#'   }
#'   \item A matrix with columns:
#'   \itemize{
#'     \item Number of regenerations.
#'     \item Number of observations in each regenerative block.
#'     \item Maximum value of \code{x} in each regenerative block.
#'     \item First value of the process \code{x} in each regenerative block.
#'     \item Maximum value of \code{x} for each regenerative block, excluding the first element of the block. This is computed only if the block contains more than one element.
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
#' Pseudo_blocks=GetPseudoBlocks(X, m, eps_opt = eps, delta_opt = delta, p_XiXip1 = f )

GetPseudoBlocks <- function(x, s, eps_opt, delta_opt, p_XiXip1) {
  # Check if 'x' is a numeric vector
  if (!is.numeric(x)) {
    stop("Error: 'x' must be a numeric vector.")
  }
  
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
  
  l_n = max(Bnumber)
  dataset = cbind(1:(n + 1), x, Bnumber, regen)
  
  Submax = matrix(0, NN, 1)
  lB = matrix(0, NN, 1)
  Submax_1 = matrix(0, NN, 1)
  First = matrix(0, NN, 1)
  for (i in 1:NN) {
    aux = matrix(dataset[dataset[, 3] == i, 1:2], ncol = 2)
    First[i] = aux[1, 2]
    Submax[i] = max(aux[, 2])
    lB[i] = nrow(aux)
    if (nrow(aux) > 1) { Submax_1[i] = max(aux[2:nrow(aux), 2]) }
  }
  # 
  Block = cbind(1:NN, lB, Submax, First, Submax_1)
  return(list(dataset, Block, l_n))
}

