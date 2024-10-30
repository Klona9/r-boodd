## 
# ------------------------------------------------------------------------
# 
# "ftrunc(x, atom_f, m, M trunc)" --
# 
# Computes the mean size of the blocks, the mean , median, truncated and winzorized mean based on blocks.
# 
# ------------------------------------------------------------------------
##
#' @aliases ftrunc
#' @title Computes the mean size of the blocks, the mean , median, truncated and 
#' winzorized mean based on blocks.
#' @description
#' The function calculates various statistics (mean, median, truncated, and Winsorized mean)
#' based on regeneration blocks obtained from the data. It also computes the mean block size 
#' (taumean) and relies on block-based calculations for robust statistics.
#' @param x A numeric vector representing the input data.
#' @param atom_f An integer specifying an atom of the Markov chain.
#' @param m Optional numeric, the lower truncation threshold 
#' (by default is the 5th percentile of \code{x}).
#' @param M Optional numeric, the upper truncation threshold 
#' (by default is the 95th percentile of \code{x}).
#' @param trunc A numeric value specifying the truncation threshold for the 
#' truncated and Winsorized means.
#' @details This function uses blocks obtained from the input data to compute 
#' several descriptive statistics, including the mean size of blocks, 
#' overall mean, median, and robust estimates like truncated and Winsorized means. 
#' The function internally uses \code{\link{GetBlocks}} to divide the input data 
#' into regenerative blocks when the process hit \code{atom_f},
#'  which are then used to compute the required statistics.
#' 
#' The parameters \code{m} and \code{M} represent the lower and upper truncation 
#' thresholds, respectively. By default, these are set to the 5th and 95th percentiles 
#' of the input data, but they can be manually adjusted by the user to perform customized truncation.
#' 
#' @return A numeric vector containing the following elements:
#' \itemize{
#'   \item \code{taumean} - The mean block size.
#'   \item \code{fmean} - The mean of the input data.
#'   \item \code{fmed} - The median of the input data.
#'   \item \code{tmean} - The truncated mean of the blocks based on the truncation threshold.
#'   \item \code{wmean} - The Winsorized mean of the blocks based on the truncation threshold.
#' }
#' @seealso \code{\link{GetBlocks}},
#' \code{\link{regenboot}}
#' @keywords regenerative, bootstrap, Markov chains, robust statistics
#' @export
#' @seealso \code{\link{GetBlocks}},
#' \code{\link{regenboot}},
#' @keywords regenerative, bootstrap, Markov chains
#' @export
#' @examples 
#' n=500 # the length of the process
#' lambda=0.6 # arrival rate
#' mu=0.8 # departure rat
#' X = genMM1(n,lambda,mu) # generate random data
#' atom = 0 # specify the atom
#' trunc = 30 # set truncation threshold
#' result = ftrunc(x=X, atom_f=atom, m=0, trunc = trunc) # apply function
#' print(result)
#'


ftrunc<-function(x,atom_f,m=quantile(x,0.05),M=quantile(x,0.95),trunc){
  if (!is.numeric(x)) {
    stop("Error: 'x' must be a numeric vector.")
  }
  # Check if 'trun' is numeric and not empty
  if (!is.numeric(trunc) || length(trunc) != 1) {
    stop("Error: 'trunc' must be a single numeric value.")
  }
  
  n=length(x)
  GB=GetBlocks(x, atom_f,0)
  Blocks=GB[[2]]
  l_n=GB[[3]]
  
  taumean=n/l_n
  fmed=quantile(x,0.5)
  fmean=mean(x)
  tmean=sum(Blocks[(Blocks[,2]<=trunc),3])/sum(Blocks[(Blocks[,2]<=trunc),4])
  wmean=sum(Blocks[(Blocks[,2]<=trunc),5])/sum(Blocks[(Blocks[,2]<=trunc),2])
  c(taumean,fmean,fmed,tmean,wmean)
}

