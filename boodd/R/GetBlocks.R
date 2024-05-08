## 
# ------------------------------------------------------------------------
# 
# "GetBlocks(X,atom, m, M)" 
# 
# Compute the division into the blocks for the atomic Markov chains.
#
# ------------------------------------------------------------------------
##
#' @aliases GetBlocks
#' @title Computing the splitting into the blocks for atomic Markov chains.
#' @description The function compute the splitting into the pseudo-regenerative 
#' blocks for general Markov chains. Also, this function derive a information 
#' about the regeneration times, regeneration blocks for a given parameters for 
#' thew small set.
#' @param X A numeric vector representing a Markov process.
#' @param atom A integer value, that is, an atom of the Markov chain.
#' @param m Optional parameter, representing the lower threshold for truncation 
#'   (default is the 5th percentile of x). 
#' @param M Optional parameter, representing the upper threshold for truncation 
#'   (default is the 95th percentile of x).
#' @details The function identifies elements in \code{X} that equals \code{atom} to 
#'   determine regeneration points. It assigns block numbers by cumulatively 
#'   summing these regeneration flags, determine the number of 
#'   observations, maximum and minimum values, and other 
#'   block characteristics.
#' @return Returns a list containing:
#' \enumerate{
#'   \item 
#'   \itemize{
#'     \item First column is a time.
#'     \item \code{X}: The values of the process \code{X}.
#'     \item \code{Bnumber}: A cumulative sum that effectively assigns a block 
#'     number to each point in \code{X}.
#'     \item \code{regen}: If 1, it denotes the regeneration times.
#'   }
#'   \item A matrix with each row representing an observation from \code{X} and columns including:
#'   \itemize{
#'     \item The first column - number of the block.
#'     \item The second column - the length of the corresponding block.
#'     \item The third column - the sum of observation in each of the blocks
#'      that fall between the specified thresholds \code{m} and \code{M}.
#'     \item The fourth column - the number of variables in each block (without truncation).
#'     \item The fifth column - the sum of observation in each of the blocks 
#'     that fall between the specified thresholds \code{m} and \code{M}. Moreover,
#'     if the observation are bigger than the \code{M} we a add to the sum \code{M}. 
#'     Analogous situation we have if the observation is smaller than the threshold.
#'     \item The sixth column - the index of the beggining of the corresponding block.
#'     \item The seventh column - the index of the ending of the corresponding block.
#'     }
#'   \item Total number of regeneration times.
#' }
#' @seealso \code{\link{findBestEpsilon}},
#' \code{\link{fastNadaraya}},
#' \code{\link{regenboot}},
#' \code{\link{smallEnsemble}},
#' @keywords regenerative, bootstrap, Markov chains, small ensembles
#' @export
#' @examples 
#' X=genMM1(1000,1,2)
#' GetBlocks(X,0)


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
