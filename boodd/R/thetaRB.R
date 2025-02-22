# ------------------------------------------------------------------------
# 
# "thetaRB<-function(X,ato)" 
# 
# Compute the Extremal Index for Atomic Markov Chains Using Block Division
#
# ------------------------------------------------------------------------
##

#' @aliases thetaRB
#' @title Compute the Extremal Index for Atomic Markov Chains Using Block Division.
#' @description his function divides the input dataset into blocks for an 
#' atomic Markov chain and calculates the extremal index using quantile-based thresholds.
#' @param X A numeric vector representing the Markov chain data.
#' @param ato Am atom of the  Markov chain used by the \code{GetBlocks}
#' function to segment the data into blocks.
#' @details The function uses \code{GetBlocks} to divide \code{X} into blocks 
#' according to the atomic criterion provided by \code{ato}. 
#' High quantiles from \code{X} are generated and used as thresholds to compute 
#' statistics on each block, including sub-maximums 
#' and block indices. These statistics are then used to calculate the extremal index
#' , a measure of extreme value clustering, across the blocks.
#' @return A numeric vector, `thetaB`, representing the extremal index at various quantile thresholds.
#' @seealso \code{\link{GetBlocks}}, \code{\link{fastNadaraya}},
#' \code{\link{regenboot}}, \code{\link{smallEnsemble}}
#' @keywords regenerative, bootstrap, Markov chains, small ensembles
#' @export
#' @examples 
#' X = genMM1(1000, 1, 2)
#' thetaB <- thetaRB(X, 0)


thetaRB<-function(X,ato)
{
  RES=GetBlocks(X, ato, func=max)
  dataset=RES[[1]]
  Block=RES[[2]]
  l_n=RES[[3]]
  
  # Take high level quantiles ( the extremal index is computed as a function of u
  perc=seq(from=0.9,by=0.001,length.out=100)
  u=quantile(X,perc)
  # compute statistics on blocks
  Bnumber=Block[,1]
  lB=Block[,2]
  Submax=Block[,3]
  #First=Block[,4]
  #Submax_1=Block[,5]
  n=length(X)
  n_u=length(u)
  n_b=length(Submax)
  # compute extremal index based on blocks
  thetaB=(colSums((matrix(rep(Submax,n_u),n_b,n_u)>matrix(rep(u,n_b),n_b,n_u,byrow=TRUE)))
          /apply (rbind(matrix(1,1,n_u), colSums((matrix(rep(X,n_u),n,n_u)>matrix(rep(u,n),n,n_u,byrow=TRUE)))),2,max))
  return(thetaB)
}
