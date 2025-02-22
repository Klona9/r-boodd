##
# ------------------------------------------------------------------------
#
# "regenboot(x,func,B,...,atom,s=mean(x),eps)" --
#
# Regenerative bootstrap for Markov chains.
#
# ------------------------------------------------------------------------
##
#' @aliases regenboot
#' @title Regenerative Bootstrap.
#' @description Performs regenerative bootstrap on a Markov chain, either in the atomic case 
#'              or an approximate regenerative bootstrap in the general Harris case.
#' @param x A vector representing a Markov chain.
#' @param func The function to apply to each sample.
#' @param B A positive integer; the number of bootstrap samples.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param atom Either a real number or a string denoting the atom used to cut 
#'        finite state Markov chains.
#' @param s A real number representing the center of the small ensemble.
#' @param small Optional, an object of class \code{smallEnsemble}.
#' @param plotIt (logical) TRUE if the function returns a plot of the optimal 
#'        value of epsilon.
#' @param moon An optional agument for moon bootstrap. By default it is equal to 
#' the length of process \code{x}.
#' @details This function \code{regenboot} implements two different kinds of 
#' regenerative bootstrap:
#' \itemize{
#'   \item \emph{A regenerative atomic bootstrap} used for finite state Markov 
#'   chains.
#'   \item \emph{An approximate regenerative bootstrap} used to bootstrap 
#'   continuous Markov chains 
#'   based on a given small set of the form \eqn{[s-eps,s+eps]} where \emph{s} 
#'   is the center and \emph{eps} the radius.
#' }
#' 
#' One must specify either the \code{atom} argument or the \code{small}
#' argument. In the first case, \code{atom} is the state used to split the
#' Markov chain into blocks ending with the atom. In the second case,
#' \code{small} is an object of class \code{smallEnsemble} representing the
#' small ensemble (see the \emph{Value} section). Such objects are typically
#' obtained using the \code{findBestEpsilon} function but may also be constructed
#' manually using the \code{smallEnsemble} function. By default, \code{s}
#' is the median of the original vector.
#' 
#' The function \code{fastNadaraya} computes the estimated transition
#' densities \eqn{p_n(X_i,X_{i+1})} of the Markov chain. It is used in
#' particular by \code{findBestEpsilon}. It is a Nadaraya kernel type
#' estimator of the transition density, with a bandwith \emph{h} provided by the
#' user. The optimal \emph{h} is automatically computed inside the function
#' \code{findBestEpsilon}.
#' @return returns an object of class \code{boodd} (see \link{class.boodd}).
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Bertail, P., Clémençon, S. (2006a).\emph{Regenerative Block
#'   Bootstrap for Markov Chains}. Bernoulli,  12(4):689--712.
#' 
#' P. Bertail and S. Clémençon.
#' \emph{Regeneration-based statistics for Harris recurrent
#'   Markov chains}, pages 1--54.
#' Number 187 in Lecture notes in Statistics. Springer.
#' 
#' Radulović, D. Renewal type bootstrap for Markov chains. Test 13, 147-192.
#' @seealso \code{\link{boots}},
#' \code{\link{blockboot}},
#' \code{\link{plot.boodd}},
#' \code{\link{confint.boodd}}.
#' @keywords Bootstrap
#' @export
#' @examples 
#' \dontrun{
#' #B <- 299
#' #n <- 200
#' 
#' ## Atomic Boostrap
#' #acgt <- c("A","C","G","T")
#' #probs <- c(.3,.1,.3,.3)
#' #atom <- "C"
#' #set.seed(1)
#' #x <- sample(acgt,n,prob=probs,repl=TRUE)
#' #propAtom <- function(x) {
#' #  tbl <- as.vector(table(x))
#' #  prop <- tbl[3]/length(x)
#' #   return(prop)
#' #}
#' #boo <- regenboot(x,propAtom,B,atom=atom)
#' #plot(boo)
#' 
#' ## Approximate regenerative bootstrap with estimated small set
#' #ar <- arima.sim(list(c(1,0,0),ar=0.6),n=500)
#' ## Find the small ensemble with the largest number of regenerations
#' #sm <- findBestEpsilon(ar,s=0,plotIt=TRUE)
#' ## Approximate regenerative bootstrap of the mean
#' #rboo <- regenboot(ar,mean,small=sm,B=999)
#' ## Plot the corresponding bootstrap distribution
#' #plot(rboo)
#' ## Compute the bootstrap percentile confidence interval
#' #confint(rboo)
#' #}
##
regenboot <- function(x,func,B,...,atom,small=NULL,s=median(x),plotIt=FALSE,moon=length(x)) {
  # Test the value returned by func
  y <- func(x,...)
  if (!is.vector(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  
  if (!missing(atom)) {
    # This is the atomic case
    res <- regenboot.atom(x,func,B,atom=atom,m=moon,...)
  } else {
    if (is.null(small)) {
      small <- findBestEpsilon(x,s)
    }
    res <- regenboot.smallEnsemble(x,func,B,small,m=moon,...,plotIt=plotIt)
  }
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "regenerative"
  attr(obj,"func") <- func
  return(obj)
}


##
# ------------------------------------------------------------------------
#
# "regenboot.atom <- function(x,func,B,atom,m,...)" --
#
# Atomic regenerative bootstrap for finite states Markov chains.
#
# ------------------------------------------------------------------------
##
regenboot.atom <- function(x,func,B,atom,m=length(x),...) {
  n <- length(x)
  
  if (m>n)  {
    stop(" moon size must be much smaller than n")
  }
  if (length(atom) != 1) {
    stop("atom must be a single value")
  }
  if ( !(atom %in% x) ) {
    stop("atom must be an element of x")
  }
  n <- length(x)
  y <- func(x,...)
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  idx <- which(x==atom)
  li <- length(idx)
  starts <- idx+1
  lens <- diff(c(idx,n))
  # Drop the last block, either because it is incomplete or because it is
  # past the last position
  nb <- li - 1
  
  for (i in 1:B) {
    nx <- numeric(n+max(lens)-1)
    tot <- 0
    pos <- 1
    while (pos <= n) {
      # Draw a block
      bi <- sample(1:nb,1)
      start <- starts[bi]
      len <- lens[bi]
      nx[pos:(pos+len-1)] <- x[start:(start+len-1)]
      pos <- pos + len
    }
    res[i,] <- func(nx[1:m],...)
  }
  
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "regenboot.smallEnsemble <- function(x,func,B,small,m=length(x),...)" --
#
# Small ensemble regenerative bootstrap for homogeneous Markov chains.
#
# ------------------------------------------------------------------------
##
regenboot.smallEnsemble <- function(x,func,B,small,m=length(x),...,plotIt=FALSE) {
  
  n=length(x)
  if (m>n)  {
    stop("moon size must be much smaller than n")
  }
  
  if (class(small)[1] != "smallEnsemble") {
    stop("expecting an object of class 'smallEnsemble'.")
  }
  
  y <- func(x,...)
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  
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
  data <- cbind(1:n,blocknums)
  # S: start index of block - L: block length
  S <- numeric(nb)
  L <- numeric(nb)
  for (i in 1:nb) {
    aux <- subset(data,data[,2]==i,1)
    S[i] <- aux[1]
    L[i] <- nrow(aux)
  }
  
  # Bootstrap now
  for (i in 1:B) {
    nx <- numeric(n+max(L)-1)
    tot <- 0
    pos <- 1
    while (pos <= n) {
      # Draw a block
      bi <- sample(1:nb,1)
      start <- S[bi]
      len <- L[bi]
      nx[pos:(pos+len-1)] <- x[start:(start+len-1)]
      pos <- pos + len
    }
    res[i,] <- func(nx[1:(n-1)],...)
  }
  
  if (plotIt) {
    # Display the series
    plot(x,type="l",col="gray",xlab="",ylab="x",pch=16,main="(a)RBB Blocks")
    abline(h=s,col="gray")
    abline(h=c(s-eps,s+eps),lty=2,col="red")
    
    #  Draw the blocks
    for (i in 1:nb) {
      b <- S[i]
      l <- L[i]
      lines(b:(b+l),x[b:(b+l)],col=i)
      abline(v=b,lty=3,col="blue")
    }
  }
  if (m==n) return(res)
  else return(res[1:m,])
}