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
 # "smallEnsemble(x,s=median(x),eps,delta)" --
 # 
 # Build manually an object of class 'smallEnsemble'. See also the function
 # findBestEpsilon which also computes the same kind of objects.
 # 
 # ------------------------------------------------------------------------
 ##
smallEnsemble <- function(s,eps,delta,trans) {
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
 # "naradamar(Sx,Sy,x,h)" --
 # 
 # Compute the Naradamar kernel on a grid given by subdivisions Sx and Sy.
 # 
 # ------------------------------------------------------------------------
 ##

naradamar <- function(Sx,Sy,x,h) {
	n <- length(x)-1
	Xi <- x[1:n]
	Xip1 <- x[2:(n+1)]
	lx <- length(Sx)
	ly <- length(Sy)
	f <- matrix(0,lx,ly)
	for (k in 1:lx) {
		for (l in 1:ly) {
			f[k,l] <- mean(dnorm((Sx[k]-Xi)/h)*dnorm((Sy[l]-Xip1)/h))/mean(dnorm((Sx[k]-Xi)/h))/h
		}
	}
	return(f)
}


## 
 # ------------------------------------------------------------------------
 # 
 # "bandw1(y)" --
 # 
 # Compute the bandwith for the Nadaraya-Watson and the Naradamar estimators.
 # 
 # ------------------------------------------------------------------------
 ##
bandw1 <- function(y,C=(2*pi*sqrt(2))^(-0.2)) {
	# IQR with type 4 corresponds to the linear interpolation
	# of the empirical cdf
	iqr <- IQR(y,type=4)
	n <- length(y)
	s <- sd(y)
	return(C*min(s,(iqr/1.34)/n^0.2))
}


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
smoothingCoefficients <- function(n,h,kernel="normal") {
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

	substr <- character(0)
	for (i in 1:ndims) {
		substr <- c(substr,paste0(as.character(origs[i]),":",as.character(origs[i]+blens[i]-1)))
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
	str <- character(0)
	for (i in 1:nb) {
		str <- c(str,paste0(as.character(bl*(i-1)+1),":",as.character(bl*i)))
	}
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
	ndim <- length(blens)
	perm <- seq(along=blens)
	perm <- c(perm[2:ndim],perm[1])
	perm <- c(2:ndim,1)

	for (i in 1:ndim) {
		arr <- completeLastDim(arr,blens[ndim])
		blens <- c(blens[2:ndim],blens[1])
		arr <- aperm(arr,perm)
	}
	return(arr)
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
# "GetPseudoBlocks(X,s,eps_opt, delta_opt, p_XiXip1)" 
# 
# Compute the division into the blocks for the general Markov chains.
#
# ------------------------------------------------------------------------
##
GetPseudoBlocks<-function(X, s, eps_opt, delta_opt,p_XiXip1)
{
  n=NROW(X)-1
  pregen_opt=delta_opt*(X[1:n]>=s-eps_opt)*(X[1:n]<=s+eps_opt)*(X[2:(n+1)]>=s-eps_opt)*(X[2:(n+1)]<=s+eps_opt)/p_XiXip1
  regen=c((pregen_opt>runif(n)),0)
  Bnumber=cumsum(c(0,regen[1:n]))
  if (regen[n]==1)
  {NN=max(Bnumber)}
  else
  {NN=max(Bnumber)-1}
  
  l_n=max(Bnumber)
  
  dataset=cbind(1:(n+1),X,Bnumber,regen)
  
  Submax=matrix(0,NN,1)
  lB=matrix(0,NN,1)
  Submax_1=matrix(0,NN,1)
  First=matrix(0,NN,1)
  for (i in 1:NN)
  {aux=matrix(dataset[dataset[,3]==i,1:2], ncol=2)
  First[i]=aux[1,2]
  Submax[i]=max(aux[,2])
  lB[i]=nrow(aux)
  if (nrow(aux)>1) {Submax_1[i]=max(aux[2:nrow(aux),2])}
  }
  Block=cbind(1:NN,lB,Submax,First,Submax_1)
  return(list(dataset, Block, l_n))
}
