## 
# ------------------------------------------------------------------------
# 
# "jackVarRegen.smallEnsemble(x,func,small,...)" --
# 
# Regenerative jackknife estimator of the variance of function
# 'func' for homogeneous Markov chains.
# 
# ------------------------------------------------------------------------
##
#' @aliases jackVarRegen.smallEnsemble
#' @title Jackknife Variance for homogeneous Markov chains.
#' @description Regenerative jackknife estimator of the variance of function
#' 'func' for homogeneous Markov chains.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param small an object of class ‘smallEnsemble’ (see ‘regenboot’).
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
#' #   cc[i]=jackVarRegen.smallEnsemble(ts,mean, small= findBestEpsilon(ts))}
#' #var(bb)  
#' #mean(cc) 
#' # Mont-Carlo simulations
#' #mean(dd) 
jackVarRegen.smallEnsemble <- function(x,func,small,...) {
  if (class(small)[1] != "smallEnsemble") {
    stop("expecting an object of class 'smallEnsemble'.")
  }
  
  Tn <- func(x,...)
  if (!is.vector(Tn)) {
    stop("Function 'func' must return a vector")
  }
  n <- length(x)
  nTn <- n*Tn
  p <- length(Tn)
  Tnames <- names(Tn)	
  
  s <- small$s
  eps <- small$epsilon
  delta <- small$delta
  p_XiXip1 <- small$trans	
  
  # Find indices of pairs (X_i,X_{i+1}) belonging to the small ensemble
  isInSmall <- (x[1:(n-1)]>=s-eps)*(x[1:(n-1)]<=s+eps)*(x[2:n]>=s-eps)*(x[2:n]<=s+eps)
  
  # Compute the Bernoulli parameter if (X_i,X_{i+1}) \in S
  prob_regen <- delta*isInSmall/p_XiXip1
  
  # Simulate the Bernoulli drawing
  regen <- c((prob_regen>runif(n-1)),0)
  
  # Build the partition in blocks (ignoring first and last blocks)
  blocknums <- cumsum(c(0,regen[1:(n-1)]))
  if (regen[n-1]==1) {
    nb <- max(blocknums)
  } else {
    nb <- max(blocknums)-1
  }
  if (nb>0){
    data <- cbind(1:n,blocknums)
    # S: start index of block - L: block length
    S <- numeric(nb)
    L <- numeric(nb)
    for (i in 1:nb) {
      aux <- subset(data,data[,2]==i,1)
      S[i] <- aux[1]
      L[i] <- nrow(aux)
    }
    
    J <- matrix(nrow=nb,ncol=p)
    for (i in 1:nb) {
      start <- S[i]
      len <- L[i]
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


