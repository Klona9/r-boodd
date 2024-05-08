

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
#' @title Jackknife Variance Estimator for Finite States Markov Chains
#' @description Provides a regenerative jackknife estimator of the variance 
#'              of a function applied to finite state Markov chains.
#' @param x A vector or a matrix representing the Markov chain.
#' @param func The function to apply to each sample.
#' @param atom The atom used to segment finite state Markov chains.
#' @param ... Optional additional arguments for the \code{func} function.
#' @details This function uses a regenerative approach to estimate the 
#'          jackknife variance of a statistic for finite state Markov chains. 
#'          It segments the chain at the specified \code{atom} and applies the \code{func} 
#'          to these segments to estimate the variance.
#' @return Returns a scalar or a variance-covariance matrix depending on 
#'         whether the function \code{func} is univariate or multivariate. For a function 
#'         returning a vector of length \code{p}, the variance-covariance matrix 
#'         will be of size p x p.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#'             Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#'             Efron, B. (1979). Bootstrap methods: another look at the jackknife,
#'             \emph{Ann. Statist.}, 7, 1-26.
#'             Gray, H., Schucany, W. and Watkins, T. (1972). 
#'             \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#'             Quenouille, M.H. (1949). Approximate tests of correlation in time-series.
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords jackknife, variance estimation, Markov chains
#' @export
#' @examples
#' # B=10000
#' # bb=0*(1:B)
#' # cc=0*(1:B)
#' # for (i in 1:B) {
#' #   ts=genMM1(100,2,4)
#' #   vv=function(ts){as.numeric(var(ts))}
#' #   bb[i]=mean(ts)
#' #   cc[i]=jackVarRegen.atom(ts,mean,atom=0)}
#' # var(bb)  # true variance of the mean (evaluated by Monte-Carlo)
#' # mean(cc) # mean of the variance estimators over the Monte-Carlo simulations

jackVarRegen.atom <- function(x,func,atom,...) {
  # Ensure func is a function
  func <- match.fun(func)
  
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

  p <- length(Tn)
  Tnames <- names(Tn)	
  
  idx <- which(x==atom)
  li <- length(idx)
  starts <- idx+1
  lens <- diff(c(idx,n))
  # Drop the last block, either because it is incomplete or because it is
  # past the last position
  nb <- li - 1
  nbTn <- nb*Tn
  if(nb>0){
    
    J <- matrix(nrow=nb,ncol=p)
    for (i in 1:nb) {
      start <- starts[i]
      len <- lens[i]
      # Indices of the block to remove
      bidx <- start:(start+len-1)
      Tni <- func(x[-bidx],...)
      J[i,] <- (nbTn - (nb-1)*Tni)
    }
    muJ <- colMeans(J)
    V <- matrix(0,nrow=p,ncol=p)
    for (i in 1:nb) {
      L <- J[i,]-muJ
      V <- V + L%*%t(L)
    }
    V <- V/(nb*(nb-1))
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