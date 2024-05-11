## ------------------------------------------------------------------------
# 
# "GetBlocks(X, atom, m, M)" 
# 
# Compute the division into the blocks for the atomic Markov chains.
#
# ------------------------------------------------------------------------
##'

#' @aliases GetBlocks
#' @title Compute Block Splitting for Atomic Markov Chains
#' @description Computes the splitting into pseudo-regenerative blocks for general 
#' Markov chains, deriving information about regeneration times and block characteristics
#' for a specified atom of the chain.
#' @param X A numeric vector representing a Markov process.
#' @param atom An integer specifying an atom of the Markov chain.
#' @param m Optional numeric, the lower truncation threshold (default is the 5th percentile of X).
#' @param M Optional numeric, the upper truncation threshold (default is the 95th percentile of X).
#' @details Identifies points in \code{X} where the value equals \code{atom} to determine regeneration points. 
#' The function then assigns block numbers, counts observations, and calculates various statistics for each block.
#' @return Returns a list containing:
#' \enumerate{
#'   \item A data frame where:
#'     \itemize{
#'       \item Time of the observation.
#'       \item \code{X}: Values of the process.
#'       \item \code{Bnumber}: Block number assigned to each observation.
#'       \item \code{regen}: Indicator (1 or 0) of regeneration times.
#'     }
#'   \item A matrix detailing each block with columns for:
#'     \itemize{
#'       \item Block number.
#'       \item Block length.
#'       \item Sum of observations in each block within thresholds.
#'       \item Total observations per block.
#'       \item Adjusted sum with truncation handling.
#'       \item Starting index of the block.
#'       \item Ending index of the block.
#'     }
#'   \item Total count of regeneration times.
#' }
#' @seealso \code{\link{findBestEpsilon}}, \code{\link{fastNadaraya}},
#' \code{\link{regenboot}}, \code{\link{smallEnsemble}}
#' @keywords regenerative, bootstrap, Markov chains, small ensembles
#' @export
#' @examples 
#' X = genMM1(1000, 1, 2)
#' blocks = GetBlocks(X, 0)


GetBlocks<-function(X, atom,m=quantile(X,0.05),M=quantile(X,0.95)) {
  # Fix a level of truncation for robustified estimators, by default 0.05 and 0.95 quantiles
  # Check if 'x' is a numeric vector
  if (!is.numeric(X)) {
    stop("Error: 'X' must be a numeric vector.")
  }
  
  # Check if 'atom' is numeric and not empty
  if (!is.numeric(atom) || length(atom) != 1) {
    stop("Error: 'atom' must be a single numeric value.")
  }
  
  # Check if 'm' is numeric and of length 1
  if (!is.numeric(m) || length(m) != 1) {
    stop("Error: 'm' must be a single numeric value.")
  }
  
  # Check if 'M' is numeric and of length 1
  if (!is.numeric(M) || length(M) != 1) {
    stop("Error: 'M' must be a single numeric value.")
  }
  
  regen=(X==atom)
  n=length(X)-1
  Bnumber=cumsum(c(0,regen[1:n]))
  
  l_n=max(Bnumber)
  if (regen[n+1]) {nb=l_n} else {nb=l_n-1}
  
  dataset=cbind(1:(n+1), X, Bnumber, regen)
  Submax=matrix(0,nb,1)
  lB=matrix(0,nb,1)
  Submax_1=matrix(0,nb,1)
  First=matrix(0,nb,1)
  debX=matrix(0,nb,1)
  finX=matrix(0,nb,1)
  
  for (i in 1:nb)
  {
    aux=matrix(dataset[dataset[,3]==i,1:2], ncol=2)
    First[i]=sum((aux[,2]<=M)&(m<=aux[,2])) #number of non-truncated points outside [m,M]
    Submax[i]=sum(aux[(aux[,2]<=M)&(aux[,2]>=m),2])   # truncated sum on blocks
    Submax_1[i]=sum(aux[(aux[,2]<=M)&(aux[,2]>=m),2])+sum((aux[,2]>M))*M +sum((aux[,2]<m))*m
    # winzorized sum on blocks  
    
    lB[i]=nrow(aux)
    debX[i]=aux[1,1]
    finX[i]=aux[nrow(aux),1]
  }
  Block=cbind(1:nb,lB,Submax,First,Submax_1,debX,finX)
  return(list(dataset, Block, l_n))
}
