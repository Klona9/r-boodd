# ===========================================================================
# File: "utils.R"
#                        Created: 2020-10-20 12:18:43
#              Last modification: 2020-11-19 10:25:08
# Author: Bernard Desgraupes
# e-mail: <bernard.desgraupes@parisnanterre.fr>
# This file is part of the boodd project.
# ===========================================================================


## 
 # ------------------------------------------------------------------------
 # 
 # "valueForPos(x,pos)" --
 # 
 # If pos is in [n,n+1[, calculate the linear interpolation between x[n] and
 # x[n+1]. The interpolated value is:
 #     x[n]+(x[n+1]-x[n])*(pos-n)
 # 
 # ------------------------------------------------------------------------
 ##
valueForPos <- function(x,pos) {
	len <- length(x)
	if (pos <= 1) {
		n <- 1
	} else if (pos >= len) {
		n <- len-1
	} else {
		n <- floor(pos)
	}
	l <- x[n]
	r <- x[n+1]
	res <- l+(r-l)*(pos-n)
	return(res)
}



## 
 # ------------------------------------------------------------------------
 # 
 # "small_ensemble(x,s=median(x),eps,delta)" --
 # 
 # Build manually an object of class 'smallEnsemble'. See also the function
 # find_best_epsilon which also computes the same kind of objects.
 # 
 # ------------------------------------------------------------------------
 ##
small_ensemble <- function(s,eps,delta,trans) {
	res <- list(s=s,epsilon=eps,delta=delta,trans=trans)
	class(res) <- "smallEnsemble"
    return(res)
}



# # See also in package stats
# # The Nadaraya–Watson kernel regression estimate.
# # ksmooth(x, y, kernel = c("box", "normal"), bandwidth = 0.5,
# #         range.x = range(x),
# #         n.points = max(100L, length(x)), x.points)





## 
 # ------------------------------------------------------------------------
 # 
 # "smoothingCoefficients <- function(n0,h,kernel)" --
 # 
 # Return the quantities K(\lambda_{jn}/h) for j= -n,...,+n. The returned
 # vector has length 2*(n%/%2)+1 and is symmetrical. The ((n%/%2)+1)-th value
 # corresponds to frequency 0.
 # 
 # ------------------------------------------------------------------------
 ##
smoothingCoefficients <- function(n,bandwidth,kernel="normal") {
  h=bandwidth
	N <- 2*(n%/%2)
	# Adjust the kernel name
	kernel <- match.arg(kernel,c("normal","box","epanechnikov"))
	kernel <- substr(kernel,1,3)
	# Compute the coefficients
	if (kernel == "nor") {
		Q <- 2*pi*(0:N)/(h*n)
		K <- dnorm(Q)
	} else {
		K <- numeric(N+1)
		jm <- floor(h*n/(2*pi))
		idx <- 0:jm
		Q <- 2*pi*idx/(h*n)
		if (kernel == "epa") {
			# Indices are 1-based
			K[idx+1] <- 0.75*(1-Q^2)
		} else {
			K[idx+1] <- rep(0.5,length(Q))
		}
	}
	# Complete by symmetry
	K <- c(rev(K[-1]),K)
	return(K)
}


 # ------------------------------------------------------------------------
 # 
 # "blockString(origs,blens)" --
 # 
 # Build a string representing a block extracted from an array. 'origs' is
 # the vector of start indices on all the dimensions. 'blens' is the vector
 # of block lengths.
 # 
 # Example:
 #     > blockString(c(4,9,5),c(2,3,5))
 #     [1] "4:5,9:11,5:9"
 # 
 # ------------------------------------------------------------------------
 ##
blockString <- function(origs,blens) {
	ndims <- length(blens)

	substr <- character(ndims)
	for (i in 1:ndims) {
		substr[i] <- paste0(as.character(origs[i]),":",as.character(origs[i]+blens[i]-1))
	}
	str <- paste0(substr,collapse=",")
	return(str)
}


## 
 # ------------------------------------------------------------------------
 # 
 # "blockTiles(blens,dlens,canExceed)" --
 # 
 # Build all the tile indices covering the array. 'blens' are the block
 # lengths and 'dlens' the data lengths. Return the indices as a vector of
 # strings. The 'canExceed' argument has the same meaning as with the
 # segmentStrings function.
 # 
 # Example:
 #     > blockTiles(c(3,4,5),c(9,10,10))
 #     "1:3,1:4,1:5"   "4:6,1:4,1:5"   "7:9,1:4,1:5"  
 #     "1:3,5:8,1:5"   "4:6,5:8,1:5"   "7:9,5:8,1:5"  
 #     "1:3,9:12,1:5"  "4:6,9:12,1:5"  "7:9,9:12,1:5" 
 #     "1:3,1:4,6:10"  "4:6,1:4,6:10"  "7:9,1:4,6:10" 
 #     "1:3,5:8,6:10"  "4:6,5:8,6:10"  "7:9,5:8,6:10" 
 #     "1:3,9:12,6:10" "4:6,9:12,6:10" "7:9,9:12,6:10"
 #     > blockTiles(c(3,4,5),c(9,10,10),FALSE)
 #     "1:3,1:4,1:5"  "4:6,1:4,1:5"  "7:9,1:4,1:5" 
 #     "1:3,5:8,1:5"  "4:6,5:8,1:5"  "7:9,5:8,1:5" 
 #     "1:3,1:4,6:10" "4:6,1:4,6:10" "7:9,1:4,6:10"
 #     "1:3,5:8,6:10" "4:6,5:8,6:10" "7:9,5:8,6:10"
 # 
 # ------------------------------------------------------------------------
 ##
blockTiles <- function(blens,dlens,canExceed=TRUE) {
	bl <- length(blens)
	dl <- length(dlens)
	if (bl < 2) {
		stop("expected at least 2 dimensions")
	}
	if (bl != dl) {
		stop("'blens' and 'dlens' must have same length")
	}
	out <- outer(segmentStrings(blens[1],dlens[1],canExceed),segmentStrings(blens[2],dlens[2],canExceed),FUN="paste",sep=",")
	if (bl > 2) {
		for (i in 3:bl) {
			out <- outer(out,segmentStrings(blens[i],dlens[i],canExceed),FUN="paste",sep=",")
		}
	}
	return(as.vector(out))
}


## 
 # ------------------------------------------------------------------------
 # 
 # "segmentStrings(bl,dl,canExceed)" --
 # 
 # Build a vector of strings corresponding to the successive intervals along a 
 # direction. 'bl' is the block length and 'dl' the data length. The last 
 # range may exceed the data length (it will be trimmed in the fieldboot 
 # function) unless the 'canExceed' argument is set to FALSE.
 # 
 # Example:
 #     > segmentStrings(3,10)
 #     [1] "1:3"   "4:6"   "7:9"   "10:12"
 #     > segmentStrings(3,10,canExceed=FALSE)
 #     [1] "1:3"   "4:6"   "7:9"
 # 
 # ------------------------------------------------------------------------
 ##
segmentStrings <- function(bl,dl,canExceed=TRUE) {
	nb <- (dl-1)%/%bl+1
	if (!canExceed & dl%%bl > 0) {
		nb <- nb-1
	}
	if (nb <= 0) {
		return(character(0))
	}
	start <- bl*(seq_len(nb)-1)+1
	str <- paste0(as.character(start),":",as.character(start+bl-1))
	return(str)
}


## 
 # ------------------------------------------------------------------------
 # 
 # "completeArray <- function(arr,blens)" --
 # 
 # Extend an array to handle circular blocks in random fields bootstrap. 
 # The function returns an array in which all the dimensions have been 
 # completed in order to be a multiple of the corresponding block length.
 # 
 # For instance, if 'arr' has dim 2x3x4 and if the block lengths are 2,2,3 
 # then the returned array has dim 2x4x6.
 # 
 # ------------------------------------------------------------------------
 ##
completeArray <- function(arr,blens) {
	dims <- dim(arr)
	idx <- Map(function(n,b) c(seq_len(n),seq_len(b-1)),dims,blens)
	return(do.call("[",c(list(arr),idx,list(drop=FALSE))))
}


## 
 # ------------------------------------------------------------------------
 # 
 # "completeLastDim(arr,bl)" --
 # 
 # Complete the last dimension of an array by circularity to make it a
 # multiple of 'bl' (block length). 
 # 
 # ------------------------------------------------------------------------
 ##
completeLastDim <- function(arr,bl) {
	dims <- dim(arr)
	ndim <- length(dims)
# 	dl <- dims[ndim]
# 	compl <- bl-dl%%bl
	compl <- bl-1
	len <- prod(dims[-ndim])
	v <- as.vector(arr)
	v <- c(v,v[1:(compl*len)])
	newdims <- c(dims[-ndim],dims[ndim]+compl)
	narr <- array(v,dim=newdims)
	return(narr)
}


## 
# ------------------------------------------------------------------------
# 
# "f_hat(x,X_1)" 
# 
# Estimator of the marginal distribution density of the tarnsition kernel
#
# ------------------------------------------------------------------------
##
f_hat=function(x,X1){
  n=length(X1)
  h=n^{-1/5}
  mean(dnorm((x-X1)/h))/h 
}

## 
# ------------------------------------------------------------------------
# 
# "f2_hat(x,y,X_1)" 
# 
# Compute the density of the transition Kernel starting from x
#
# ------------------------------------------------------------------------
##
f2_hat <- function(x,y,X) {
  n <- length(X)-1
  Xi <- X[1:n]
  Xip1 <- X[2:(n+1)]
  h=n^(-1/5)
  f <- numeric(n)
  for (i in 1:n) {
    f<- mean(dnorm((x-Xi)/h)*dnorm((y-Xip1)/h))/mean(dnorm((x-X)/h))/h
  }
  return(f)
}

## 
# ------------------------------------------------------------------------
# 
# "qd(f,cdf,p)" 
# 
# Compute the quantile of order p for 
#
# ------------------------------------------------------------------------
##
qd=function(f, cdf, p){
  lp=length(p)
  result_ind=rep(0,lp)
  for (i in 1:lp){
    result_ind[i]=which(cdf==min(cdf[cdf>p[i]]))
    result_ind[i]=f[result_ind[i]]
  }
  return(result_ind)
}

## 
# ------------------------------------------------------------------------
# 
# "sdens_est(per_norm,kernel,n,h)" 
# 
# Spectral Density Estimation from Normalized Periodogram
#
# ------------------------------------------------------------------------
##
sdens_est<-function(per_norm,kernel,n,h){
  #per_norm is the normalised periodogram such that its expectation is equal to the spectral density
  prob<-get_prob(n,h,kernel)
  N<-n/2-1  #n even
  wind<-trunc(n*h)
  prob2<-c(prob[(wind+1):2],prob)
  per<-c(per_norm[(N-wind+2):N],0,per_norm,0,per_norm[1:(wind-1)])
  ## attention: middle term set equal to 0
  sdens<-rep(0,times=N)
  
  for(j in 1:N){
    sdens[j]<-weighted.mean(per[j:(j+2*wind)],prob2)
  }
  return(sdens)
}

## 
# ------------------------------------------------------------------------
# 
# "get_prob(n,h,kernel)" 
# 
# Probability Weights for Spectral Density Estimation
#
# ------------------------------------------------------------------------
##

get_prob<-function(n,h,kernel){
  #kernel=0: daniell; else: bartlett-priestley (epanechnikov)
  wind<-trunc(n*h)
  prob<-rep(0,times=wind+1)
  if(kernel==0){
    prob<-rep(1/(2*wind+1),times=wind+1)
  }
  else{
    for(j in 1:(wind+1)){
      prob[j]<-1-((j-1)/wind)^2
    }
    prob<-prob/(1+2*sum(prob[2:(wind+1)]))
  }
  return(prob)
}



## 
# ------------------------------------------------------------------------
# 
# "qgh(q,g,h)" 
# 
# g-and-h distribution : random generation, quantile , cdf and density 
#
# ------------------------------------------------------------------------
##


qgh <- function(q,g,h) {
  Zp <- qnorm(q)
  ## not vectorized!
  if (g==0) Zp else (exp(g*Zp)-1)*exp((h*Zp^2/2))/g
}

## since the quantile function is defined, it makes generating
##  random values easy!
rgh <- function(n,g,h) {
  qgh(runif(n),g,h)
}


## 
# ------------------------------------------------------------------------
# 
# "pgh(q,g,h, eps=1e-7)" 
# 
# Cdf of g-h distribution
#
# ------------------------------------------------------------------------
##


pgh <- function(p,g,h,eps=1e-7) {
  uniroot(function(z) { qgh(z,g,h) - p}, interval=c(eps,1-eps))$root
}

## 
# ------------------------------------------------------------------------
# 
# "dgh(q,g,h, log=FALSE, ndep=1e-3,...)" 
# 
# Density function of g-h distribution
#
# ------------------------------------------------------------------------
##

dgh <- function(x,g,h,log=FALSE,ndep=1e-3,...) {
  ## crude vectorization in x (not g or h)
  if (length(x)>1) return(sapply(x,dgh,g=g,h=h,log=log,ndep=ndep,...))
  r <- (pgh(x+ndep,g,h)-pgh(x,g,h))/ndep
  if (log) log(r) else r
}


## 
# ------------------------------------------------------------------------
# 
# "is.bad(x)" 
# 
# Function to test for NA or INF values
#
# ------------------------------------------------------------------------
##

is.bad <- function(x) any(is.na(x) | is.infinite(x))


##
# ------------------------------------------------------------------------
#
# ".boodd_use_parallel(parallel,ncpus,cl)" --
# ".boodd_parallel_lapply(jobs,worker,parallel,ncpus,cl)" --
#
# Internal helpers for parallel computation. 'worker' is applied to each
# element of 'jobs', either in forked processes ("multicore") or on a socket
# cluster ("snow"). Forking is not available on Windows: "multicore" is
# replaced by "snow" there.
#
# ------------------------------------------------------------------------
##
.boodd_use_parallel <- function(parallel,ncpus,cl) {
  if (!is.numeric(ncpus) || length(ncpus) != 1 || is.na(ncpus) || ncpus < 1 ||
      ncpus != floor(ncpus)) {
    stop("Argument 'ncpus' must be a positive integer.")
  }
  if (!is.null(cl) && !inherits(cl,"cluster")) {
    stop("Argument 'cl' must be NULL or a cluster created by parallel::makeCluster().")
  }
  parallel != "no" && (ncpus > 1 || (parallel == "snow" && !is.null(cl)))
}

.boodd_parallel_lapply <- function(jobs,worker,parallel,ncpus,cl=NULL) {
  if (parallel == "multicore" && .Platform$OS.type == "windows") {
    parallel <- "snow"
  }
  if (parallel == "multicore") {
    res <- parallel::mclapply(jobs,worker,mc.cores=ncpus)
    failed <- vapply(res,function(r) inherits(r,"try-error") || is.null(r),
                     logical(1))
    if (any(failed)) {
      msg <- unlist(lapply(res[failed],function(r) {
        if (inherits(r,"try-error")) conditionMessage(attr(r,"condition")) else NULL
      }))
      stop("parallel computation failed",
           if (length(msg) > 0) paste0(": ",msg[1]) else ".",call.=FALSE)
    }
    return(res)
  }
  if (is.null(cl)) {
    cl <- parallel::makePSOCKcluster(ncpus)
    on.exit(parallel::stopCluster(cl))
  }
  parallel::parLapply(cl,jobs,worker)
}


##
# ------------------------------------------------------------------------
#
# ".boodd_par_eval(func,args,B,len,parallel,ncpus,cl)" --
#
# Parallel evaluation of the statistic on bootstrap samples built
# sequentially. Returns NULL when the computation is sequential, otherwise
# a list of three functions:
#   push(sample)  store a bootstrap sample; when enough samples are stored,
#                 func is evaluated on them in parallel;
#   finish()      evaluate the remaining samples and return the B x len
#                 matrix of results;
#   close()       stop the cluster if it was created here.
# The samples are built (and the random numbers drawn) by the caller, in the
# same order as in the sequential code: only the evaluations of func are
# distributed, so the result does not depend on the number of workers.
#
# ------------------------------------------------------------------------
##
.boodd_par_eval <- function(func,args,B,len,parallel="no",ncpus=1L,cl=NULL) {
  if (!.boodd_use_parallel(parallel,ncpus,cl)) {
    return(NULL)
  }
  if (parallel == "multicore" && .Platform$OS.type == "windows") {
    parallel <- "snow"
  }
  ownCluster <- FALSE
  if (parallel == "snow" && is.null(cl)) {
    cl <- parallel::makePSOCKcluster(ncpus)
    ownCluster <- TRUE
  }
  nw <- if (parallel == "snow") length(cl) else ncpus
  worker <- function(job) {
    lapply(job,function(s) do.call(func,c(list(s),args)))
  }
  # Minimal environment: only what the workers need is sent to them
  environment(worker) <- list2env(list(func=func,args=args),parent=globalenv())
  res <- matrix(nrow=B,ncol=len)
  buffer <- list()
  done <- 0L
  batch <- NULL
  flush <- function() {
    k <- length(buffer)
    if (k == 0L) return(invisible(NULL))
    jobs <- lapply(parallel::splitIndices(k,min(nw,k)),function(j) buffer[j])
    out <- unlist(.boodd_parallel_lapply(jobs,worker,parallel,ncpus,cl),
                  recursive=FALSE)
    for (j in seq_len(k)) {
      res[done+j,] <<- out[[j]]
    }
    done <<- done+k
    buffer <<- list()
    invisible(NULL)
  }
  push <- function(sample) {
    if (is.null(batch)) {
      # Number of samples kept in memory before they are evaluated
      size <- max(as.numeric(utils::object.size(sample)),1)
      batch <<- max(nw,min(B,floor(getOption("boodd.parallel.bytes",1e8)/size)))
    }
    buffer[[length(buffer)+1L]] <<- sample
    if (length(buffer) >= batch) flush()
    invisible(NULL)
  }
  finish <- function() {
    flush()
    res
  }
  close <- function() {
    if (ownCluster) {
      parallel::stopCluster(cl)
      ownCluster <<- FALSE
    }
    invisible(NULL)
  }
  list(push=push,finish=finish,close=close)
}


##
# ------------------------------------------------------------------------
#
# Input checking --
#
# Internal helpers used at the start of the exported functions, so that
# invalid arguments give a clear message naming the argument, instead of
# an obscure error raised later in the computation. They do not change the
# result for valid input: no random numbers are drawn before the checks.
#
# ------------------------------------------------------------------------
##
# Data: a non-empty numeric (or logical) vector, time series or matrix.
# 'numeric=FALSE' also accepts other atomic vectors or matrices (e.g. character
# data for the i.i.d. bootstrap, when 'func' can handle them). 'array.ok'
# accepts arrays with two or more dimensions (random fields).
.boodd_check_data <- function(x,name="x",numeric=TRUE,array.ok=FALSE,min.length=2L) {
  if (is.null(x) || length(x) == 0L) {
    stop(sprintf("'%s' must not be empty",name),call.=FALSE)
  }
  if (is.data.frame(x) || is.list(x)) {
    stop(sprintf("'%s' must be a vector%s, not a %s",name,
                 if (array.ok) " or an array" else " or a matrix",
                 if (is.data.frame(x)) "data frame" else "list"),call.=FALSE)
  }
  if (!is.atomic(x)) {
    stop(sprintf("'%s' must be a vector%s",name,
                 if (array.ok) " or an array" else " or a matrix"),call.=FALSE)
  }
  if (numeric && !(is.numeric(x) || is.logical(x))) {
    stop(sprintf("'%s' must be numeric, not of type '%s'",name,typeof(x)),call.=FALSE)
  }
  if (array.ok && length(dim(x)) < 2L) {
    stop(sprintf("'%s' must be an array with at least 2 dimensions",name),call.=FALSE)
  }
  n <- if (is.matrix(x) && !array.ok) nrow(x) else length(x)
  if (n < min.length) {
    stop(sprintf("'%s' must contain at least %d observations",name,min.length),call.=FALSE)
  }
  invisible(TRUE)
}

# A function argument (func, g, rdist, ...)
.boodd_check_func <- function(f,name="func") {
  if (!is.function(f)) {
    stop(sprintf("'%s' must be a function (not a character string or a value)",name),
         call.=FALSE)
  }
  invisible(TRUE)
}

# A single positive integer, e.g. the number of replications B
.boodd_check_count <- function(v,name="B") {
  if (!is.numeric(v) || length(v) != 1L || !is.finite(v) || v < 1 || v != round(v)) {
    stop(sprintf("'%s' must be a positive integer",name),call.=FALSE)
  }
  invisible(TRUE)
}

# A block length: positive number(s) at least 1 and smaller than the
# corresponding data length(s) 'n' (at most 'n' if strict = FALSE, which is
# used for random fields, where a block may cover a whole dimension). Non-integer values, which were already
# accepted, are still accepted. 'n' may be a vector (one length per
# dimension of a random field); 'len' is then the required number of block
# lengths (1 is also accepted, the value is then used for every dimension).
.boodd_check_block <- function(v,n,name="length.block",len=1L,strict=TRUE) {
  if (!is.numeric(v) || !(length(v) %in% unique(c(1L,len))) || any(!is.finite(v)) || any(v < 1)) {
    stop(sprintf("'%s' must be %s greater than or equal to 1",name,
                 if (len > 1L) sprintf("a number or a vector of %d numbers",len) else "a number"),
         call.=FALSE)
  }
  if (if (strict) any(v >= n) else any(v > n)) {
    stop(sprintf("'%s' must be %s the %s (%s)",name,if (strict) "smaller than" else "at most",
                 if (length(n) > 1L) "dimensions of the data" else "length of the data",
                 paste(n,collapse=", ")),call.=FALSE)
  }
  invisible(TRUE)
}
