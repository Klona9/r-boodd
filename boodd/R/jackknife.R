# ===========================================================================
# File: "jackknife.R"
#                        Created: 2020-10-20 12:18:43
#              Last modification: 2020-11-19 11:23:42
# Author: Bernard Desgraupes
# e-mail: <bernard.desgraupes@parisnanterre.fr>
# This file is part of the boodd project.
# ===========================================================================


## 
 # ------------------------------------------------------------------------
 # 
 # "jackVar(x,func)" --
 # 
 # Jackknife estimator for the variance of function 'func'.
 # 
 # ------------------------------------------------------------------------
#' @aliases jackVar
#' @title Jackknife Variance for statistics based on i.i.d data.
#' @description Estimate the variance of a statistic applied to a vector or 
#' a matrix using a jackknife procedure.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param ... optional additional arguments for the ‘func’ function.
#' @details If \code{x} is a vector of length \emph{n} or a matrix
#'  with \emph{n} rows, for all \emph{i} in \code{[[1,n]]}, the statistic 
#'  \code{func} is calculated on \code{x} with its \emph{i}-th element removed:
#'  \deqn{T_{n-1}^{i}=func(x[-i])}.
#'
#' Then, for \eqn{T_n=func(x)}:
#'   \deqn{J^{i}=nT_n - (n-1) T_{n-1}^{i},}
#' \deqn{\bar{J}=\frac{1}{n}\sum J^{i},}
#' \deqn{V=\frac{1}{n(n-p)}\sum_{i=1}^n (J^{i}-\bar{J}) {}^t(J^{i}-\bar{J}),}
#' where \emph{p} is the size of the vector returned by the function \code{func}.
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
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords Jackknife
#' @export
#' @examples
#' #set.seed(1)
#' #x <- rnorm(101)
#' ## Function returning a single value
#' #func <- function(x) {sum(abs(x))}
#' #jackVar(x,func)
#' ## Function returning a vector with two elements
#' #mfunc <- function(x) {c(mean(abs(x)),sd(x))}
#' #jackVar(x,mfunc)
#' ## Function with additional argument
#' #funca <- function(x,p) {sum(abs(x)^p)}
#' #jackVar(x,funca,3)


 ##
jackVar <- function(x,func,...) {
	# Test the value returned by func
	Tn <- func(x,...)
	if (!is.vector(Tn)) {
		stop("Function 'func' must return a vector")
	}
	p <- length(Tn)
	Tnames <- names(Tn)
	if (is.matrix(x)) {
		n <- nrow(x)
	} else {
		n <- length(x)
	}
	if (n <= p) {stop("length of x must be greater than length of func(x)")}
	J <- matrix(nrow=n,ncol=p)
	for (i in 1:n) {
		if (is.matrix(x)) {
			Tni <- func(x[-i,],...)
		} else {
			Tni <- func(x[-i],...)
		}
		J[i,] <- n*Tn - (n-1)*Tni
	}
	muJ <- colMeans(J)
	V <- matrix(0,nrow=p,ncol=p)
	for (i in 1:n) {
		L <- J[i,]-muJ
		V <- V + L%*%t(L)
	}
	V <- V/(n*(n-p))
	if (!is.null(Tnames)) {
		rownames(V) <- Tnames
		colnames(V) <- Tnames
	}
	if (p == 1) {V <- as.vector(V)}
	return(V)
}


## 
 # ------------------------------------------------------------------------
 # 
 # "jackVarBlock(x,func,blen,...)" --
 # 
 # Jackknife estimator by blocks for the variance of function 'func'.
 # 
 # ------------------------------------------------------------------------
#' @aliases jackVarBlock
#' @title Jackknife Variance for blocks.
#' @description Estimate the variance of a statistic applied to a vector or 
#' a matrix using a jackknife procedure.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param blen an integer or a vector of integers for the block lengths.
#' @param ... optional additional arguments for the ‘func’ function.
#' @details The \code{jackVarBlock} function computes the same kind of estimator
#' but using blocks of observations of length \code{blen}. The sample
#' \code{x} is split into \deqn{T_{n-1}^{i}=func(x[-B_i]).}
#' 
#' Then
#' \deqn{J^{i}=nT_n - (n-blen) T_{n-1}^{i},}
#' \deqn{\bar{J}=\frac{1}{bnum}\sum J^{i},}
#' \deqn{V=\frac{1}{n\ bnum}\sum_{i=1}^bnum (J^{i}-\bar{J})^t(J^{i}-\bar{J}).}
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
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords Jackknife
#' @export
#' @examples
#' #set.seed(1)
#' #x <- arima.sim(list(order=c(1,0,4),ar=0.5,ma=c(0.7,0.4,-0.3,-0.1)),n=101)
#' ## Jackknife variance estimator of 'func' with blocks of length blen
#' #blen <- 10
#' #V1 <- jackVarBlock(x,mean,blen)
##
jackVarBlock <- function(x,func,blen,...) {
  # Test the value returned by func
  Tn <- func(x,...)
  if (!is.vector(Tn)) {
    stop("Function 'func' must return a vector")
  }
  n <- length(x)
  if (n <= blen) {stop("blen must be less than length of x")}	
  bnum <- n%/%blen
  p <- length(Tn)
  Tnames <- names(Tn)	
  J <- matrix(nrow=bnum,ncol=p)
  for (i in 1:bnum) {
    # Indices of the block to remove
    bidx <- ((i-1)*blen+1):(i*blen)
    Tni <- func(x[-bidx],...)
    J[i,] <- (n*Tn - (n-blen)*Tni)/blen
  }
  muJ <- colMeans(J)
  V <- matrix(0,nrow=p,ncol=p)
  for (i in 1:bnum) {
    L <- J[i,]-muJ
    V <- V + L%*%t(L)
  }
  V <- blen*V/(n*bnum)
  if (!is.null(Tnames)) {
    rownames(V) <- Tnames
    colnames(V) <- Tnames
  }
  if (p == 1) {V <- as.vector(V)}
  return(V)
}


## 
 # ------------------------------------------------------------------------
 # 
 # "jackVarRegen(x,func,...,atom,small,s)" --
 # 
 # Jackknife estimator by regenerative blocks for the variance of function 'func'.
 # 
 # ------------------------------------------------------------------------
#' @aliases jackVarRegen
#' @title Jackknife Variance for regenerative processes.
#' @description Estimate the variance of a statistic applied to a vector or 
#' a matrix using a jackknife procedure.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param ... optional additional arguments for the ‘func’ function.
#' @param atom atom used to cut finite states Markov chains.
#' @param small an object of class ‘smallEnsemble’ (see ‘regenboot’).
#' @param s a real number which is the center for the small set.
#' @details 	The \code{jackVarRegen} function is similar to \code{jackVarBlock}
#'  in the case of regenerative statistics. It handles variable length blocks
#' and supports both the finite states and homogeneous Markov chains. See
#' details in the documentation of the \code{\link{regenboot}} and 
#' \code{\link{smallEnsemble}} functions.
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
#' #acgt <- c("A","C","G","T")
#' #probs <- c(.3,.1,.3,.3)
#' #n <- 100
#' #atom <- "A"
#' #set.seed(1)
#' #y <- sample(acgt,n,prob=probs,repl=TRUE)
#' #propAtom <- function(x) {
#' #   tbl <- as.vector(table(x))
#' #   prop <- tbl[1]/length(x)
#' #   return(prop)
#' #}
#" #jackVarRegen(y,propAtom,atom=atom)

 ##
jackVarRegen <- function(x,func,...,atom,small=NULL,s=median(x)) {
	if (!missing(atom)) {
		# This is the atomic case
		res <- jackVarRegen.atom(x,func,atom=atom,...)
	} else {
		if (is.null(small)) {
			small <- findBestEpsilon(x,s)
		}
		res <- jackVarRegen.smallEnsemble(x,func,small,...)
	}
	return(res)
}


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



## 
 # ------------------------------------------------------------------------
 # 
 # "jackFunc(func)" --
 # 
 # 
 # ------------------------------------------------------------------------
 ##
#' @aliases jackFunc
#' @title Create a function that calculates the statistic and the jackknife 
#' variance.
#' @description Create a vector-valued function that calculates both the 
#' statistics defined by 'func' and the estimated jackknife variance. 
#' @param func the function to apply to each sample.
#' @param ... optional additional arguments for the \code{func} function.
#' @details The \code{jackFunc} function creates a vector-valued function that
#' calculates both the statistics defined by 'func' and the estimated
#' jackknife variance. This function can then be used in generic bootstrap
#' procedure to construct bootstrap-t confidence intervals.
#' @return return a function object that takes a single vector argument.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B. (1979). Bootstrap methods: an other look at the jackknife,
#' \emph{Ann. Statist.}, 7, 1-26.
#' 
#' Gray, H., Schucany, W. and Watkins, T. (1972). 
#' \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#'
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,
#' \emph{J. Roy. Statist. Soc., Ser. B}, 11, 68-84.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,.
#' @seealso {\code{\link{regenboot}}, \code{\link{blockboot}},
#' \code{\link{fieldboot}}.}
#' @keywords Jackknife
#' @export
#' @examples
#' ## Create a function to compute both estimation and variance of the empirical skewness
#' #func <- function(x) {mean((x-mean(x))^3)/(mean((x-mean(x))^2)^(3/2))}
#' #x <- arima.sim(list(order=c(1,0,4),ar=0.5,ma=c(0.7,0.4,-0.3,-0.1)),n=101)
#' #jf <- jackFunc(func)
#' #boo1 <- boots(x,jf,299)
##



jackFunc <- function(func,...) {
  jf <- function(X) {
    jv <- jackVar(X,func,...)
    # diag() expects a matrix
    if (!is.matrix(jv)) {jv <- as.matrix(jv)}
    return(c(func(X,...),diag(jv)))
  }
  return(jf)
}


## 
 # ------------------------------------------------------------------------
 # 
 # "jackFuncBlock(func,blen)" --
 # 
 #
 # ------------------------------------------------------------------------
 ##
#' @aliases jackFuncBlock
#' @title Create a function that calculates the statistic and the jackknife
#' variance for blocks.
#' @description Create a vector-valued function that calculates both the 
#' statistics defined by 'func' and the estimated jackknife variance by blocks.
#' @param func The function for which we calculate statistic and the jackknife 
#' variance
#' @param blen (integer) block length.
#' @param ... optional additional arguments for the \code{func} function.
#' @details 	more details
#' @return return a function object that takes a single vector argument.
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
#' # Create a function to compute both estimation and variance of the empirical skewness
#' #func <- function(x) {mean((x-mean(x))^3)/(mean((x-mean(x))^2)^(3/2))}
#' #x <- arima.sim(list(order=c(1,0,4),ar=0.5,ma=c(0.7,0.4,-0.3,-0.1)),n=101)
#' #jfb <- jackFuncBlock(func,blen=5)
#' #boo2 <- boots(x,jfb,299)


jackFuncBlock <- function(func,blen=NULL,...) {
	jfb <- function(X) {
		if (is.null(blen)) {
			blen <- floor(length(X)^(1/3))
		}
		jv <- jackVarBlock(X,func,blen=blen,...)
		# diag() expects a matrix
		if (!is.matrix(jv)) {jv <- as.matrix(jv)}
		return(c(func(X,...),diag(jv)))
	}
	return(jfb)
}

# ------------------------------------------------------------------------
# 
# "jackFuncRegen(func,atom,small,...)
# 
# A function which return a function computing func and the regeneration 
# based jackknife estimator of the variance of func 
# ------------------------------------------------------------------------
##
#' @aliases jackFuncRegen
#' @title Jackknife Function in regenerative case.
#' @description A function which return a function computing func and the 
#' regeneration based jackknife estimator of the variance of func.
#' @param func The function for which we calculate statistic and the jackknife 
#' variance
#' @param atom Atom used to cut finite states Markov chains.
#' @param small An object of class ‘smallEnsemble’ (see ‘regenboot’).
#' @param ... Optional additional arguments for the \code{func} function
#' @details The \code{jackFuncBlock} function is similar but uses the estimated 
#' jackknife variance based on non-overlapping blocks (calculated with the
#' \code{jackVarBlock} function). If the \code{blen} argument is not
#' specified, the created function uses, as a default,
#' \code{floor(n^(1/3))} where \code{n} is the length of the vector it is
#' applied to.
#' @return Return a function object that takes a single vector argument.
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
#' #x=genMM1(100,0.2,.2)
#' #func <- function(x) {sum(abs(x))}
#' #    jfb <- jackFuncRegen(func, atom=0)
#' #     boo <- boots(x,jfb,99)
##

jackFuncRegen <- function(func,atom=atom,small=NULL,...) {
  jfb <- function(X) {
    if (is.null(small)) {
      jv <- jackVarRegen.atom(X,func,atom,...)}
    else  
      jv <- jackVarRegen.smallEnsemble(X,func,small,...)
    # diag() expects a matrix
    if (!is.matrix(jv)) {jv <- as.matrix(jv)}
    return(c(func(X,...),diag(jv)))
  }
  return(jfb)
}




## 
 # ------------------------------------------------------------------------
 # 
 # "jackVarField(arr,func,blocklens,...)" --
 # 
 # Jackknife estimator of the variance of function 'func' for random fields.
 # 
 # ------------------------------------------------------------------------
#' @aliases jackVarField
#' @title Jackknife Variance for random fields
#' @description Estimate the variance of a statistic applied
#'  to random fields with mutidimensional blocks.
#' @param arr a data array.
#' @param func the function to apply to each sample.
#' @param blocklens atom used to cut finite states Markov chains.
#' @param ... optional additional arguments for the ‘func’ function.
#' @details some details
#' @return return a scalar or a variance-covariance matrix depending on whether 
#' the function ‘func’ is univariate or multivariate. If the function ‘func’
#' returns a vector of length ‘p’, the variance-covariance matrix has
#' size ‘p x p’.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' Efron, B. (1979). Bootstrap methods: an other look at the jackknife,
#' \emph{Ann. Statist.}, 7, 1-26.
#'
#' Gray, H., Schucany, W. and Watkins, T. (1972). 
#' \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,
#' \emph{J. Roy. Statist. Soc., Ser. B}, 11, 68-84.
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords Jackknife
#' @export
#' 

 ##
jackVarField <- function(arr,func,blocklens,...) {
  if (any(is.nan(arr))) {
    stop("array contains NaNs")
  }
  # Test the value returned by func
  Tn <- func(arr,...)
  if (!is.vector(Tn)) {
    stop("Function 'func' must return a vector")
  }
  p <- length(Tn)
  Tnames <- names(Tn)	
  dlens <- dim(arr)
  n <- prod(dlens)
  ndims <- length(dlens)
  if (ndims < 2) {
    stop("expected at least 2-dimensional array")
  }
  if (length(blocklens) == 1) {
    blocklens = rep(blocklens,ndims)
  }
  if (length(blocklens) != ndims) {
    stop("wrong number of block lengths")
  }
  if (any(blocklens > dlens)) {
    stop("block lengths must be less than data lengths in all dimensions")
  }
  if (any(blocklens <= 0)) {
    stop("block lengths must be positive")
  }
  blens <- blocklens
  bsize <- prod(blens)
  
  # Build the tile indices as strings defining the covering
  # of the array (exceeding values are trimmed)
  tiles <- blockTiles(blens,dlens,canExceed=FALSE)
  tnum <- length(tiles)
  V <- as.vector(arr)
  
  J <- matrix(nrow=tnum,ncol=p)
  for (i in 1:tnum) {
    narr <- arr
    # Indices of the current tile as string
    tile <- tiles[i]
    # Replace values to remove by NaN
    cmd <- paste0("narr[",tile,"] <- NaN")
    eval(parse(text=cmd))
    # Indices of the items to remove		
    bidx <- which(is.nan(narr))
    Tni <- func(V[-bidx],...)
    J[i,] <- (n*Tn - (n-bsize)*Tni)/bsize
  }
  muJ <- colMeans(J)
  V <- matrix(0,nrow=p,ncol=p)
  for (i in 1:tnum) {
    L <- J[i,]-muJ
    V <- V + L%*%t(L)
  }
  V <- bsize*V/(n*tnum)
  if (!is.null(Tnames)) {
    rownames(V) <- Tnames
    colnames(V) <- Tnames
  }
  if (p == 1) {V <- as.vector(V)}
  return(V)
}

