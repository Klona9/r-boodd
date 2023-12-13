

## 
# ------------------------------------------------------------------------
# 
# "jackVarRegen.atom(x,func,atom,...)" --
# 
# Regenerative jackknife estimator of the variance of function
# 'func' for finite states Markov chains.
# 
# ------------------------------------------------------------------------
##
#' @aliases jackVarRegen.atom
#' @title Jackknife Variance for finite states Markov chains.
#' @description Regenerative jackknife estimator of the variance of function
#' func' for finite states Markov chains.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param atom atom used to cut finite states Markov chains.
#' @param ... optional additional arguments for the ‘func’ function.
#' @details 	more details
#' @return return a scalar or a variance-covariance matrix depending on whether 
#' the function ‘func’ is univariate or multivariate. If the function ‘func’
#' returns a vector of length ‘p’, the variance-covariance matrix has
#' size ‘p x p’.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B. (1979). Bootstrap methods: an other look at the jackknife,
#' \emph{Ann. Statist.}, 7, 1-26.
#'
#' Gray, H., Schucany, W. and Watkins, T. (1972). 
#' \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,.
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords Jackknife
#' @export
#' @examples
#' #B=10000
#' #bb=0*(1:B)
#' #cc=0*(1:B)
#' #dd=0*(1:B)
#' #for (i in 1:B) {
#' #   ts=genMM1(100,2,4)
#' #   vv=function(ts){as.numeric(var(ts))}
#' #   bb[i]=mean(ts)
#' #   cc[i]=jackVarRegen.atom(ts,mean,atom=0)}
#' #var(bb)  #true variance of the mean (evaluated by Monte-Carlo)
#' #mean(cc) #mean of the estimators of the variance over the 
#' # Mont-Carlo simulations
#' #mean(dd) 
##

jackVarRegen.atom <- function(x,func,atom,...) {
  if (length(atom) != 1) {
    stop("atom must be a single value")
  }
  if ( !(atom %in% x) ) {
    stop("atom must be an element of x")
  }
  Tn <- func(x,...)
  if (!is.vector(Tn)) {
    stop("Function 'func' must return a vector")
  }
  n <- length(x)
  nTn <- n*Tn
  p <- length(Tn)
  Tnames <- names(Tn)	
  
  idx <- which(x==atom)
  li <- length(idx)
  starts <- idx+1
  lens <- diff(c(idx,n))
  # Drop the last block, either because it is incomplete or because it is
  # past the last position
  nb <- li - 1
  if(nb>0){
    
    J <- matrix(nrow=nb,ncol=p)
    for (i in 1:nb) {
      start <- starts[i]
      len <- lens[i]
      # Indices of the block to remove
      bidx <- start:(start+len-1)
      Tni <- func(x[-bidx],...)
      J[i,] <- (nTn - (n-len)*Tni)/(n/nb)
    }
    muJ <- colMeans(J)
    V <- matrix(0,nrow=p,ncol=p)
    for (i in 1:nb) {
      L <- J[i,]-muJ
      V <- V + L%*%t(L)
    }
    V <- V/nb^2
    if (!is.null(Tnames)) {
      rownames(V) <- Tnames
      colnames(V) <- Tnames
    }
    if (p == 1) {V <- as.vector(V)}		
    return(V)}
  else{
    print("There is no regenerative blocks, the variance is 0")
    return(0)}
}