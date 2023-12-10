# ===========================================================================
# File: "main.R"
#                        Created: 2017-05-30 09:18:44
#              Last modification: 2022-02-01 11:30:37
# Author: Bernard Desgraupes
# e-mail: <bernard.desgraupes@parisnanterre.fr>
# This file is part of the boodd project.
# ===========================================================================



##
 # ------------------------------------------------------------------------
 #
 # "bootglm(model,data,func,B,...)" --
 #
 # Bootstrap of generalized linear model parameters.
 #
 # ------------------------------------------------------------------------
 ##
bootglm <- function(model,data,func,B,...) {
	if (class(model)[1] != "glm" & class(model)[1] != "lm") {
		stop("'model' must be an object of class 'glm' or 'lm'")
	}

	# Test the value returned by func
	y <- func(data,...)
	if (!is.vector(y)) {
		stop("Function 'func' must return a vector")
	}
	len <- length(y)
	cnames <- names(y)
	res <- matrix(nrow=B,ncol=len)
	# Get the name of the response variable
	if (class(model)[1] == "glm") {
		repname <- all.vars(model$formula)[[1]]
	} else {
		repname <- all.vars(model$terms)[[1]]
	}

	# Generate B simulations
	sims <- simulate(model,nsim=B)
	for (i in 1:B) {
		data[[repname]] <- sims[[i]]
		res[i,] <- func(data,...)
	}

	obj <- list(s=res,Tn=y)
	class(obj) <- "boodd"
	attr(obj,"kind") <- "bootglm"
	attr(obj,"func") <- func
    return(obj)
}


##
 # ------------------------------------------------------------------------
 #
 # "fieldboot(arr,func,B,blocklens,method,...)" --
 #
 # Bootstrap of discrete multidimensional random fields.
 #
 # ------------------------------------------------------------------------
 ##
fieldboot <- function(arr,func,B,blocklens,...,method=c("movingblock","nonoverlapping","circular")) {
	# Test the value returned by func
	y <- func(arr,...)
	if (!is.vector(y)) {
		stop("Function 'func' must return a vector")
	}
	len <- length(y)
	cnames <- names(y)
	res <- matrix(nrow=B,ncol=len)

	# Data lengths n_1, n_2, ..., n_d
	dlens <- dim(arr)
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
	method <- match.arg(method)
	# Block lengths b_1, b_2, ..., b_d
	blens <- blocklens
	last <- dlens-blens+1
	fulldims <- ((dlens-1)%/%blens +1)*blens

	# Array indices as string "1:n_1,1:n_2,...,1:n_d"
	indstr <- blockString(rep(1,ndims),dlens)

	# Build the tile indices (as strings) defining the covering
	# of the reconstructed array
	tiles <- blockTiles(blens,dlens)
	tnum <- length(tiles)

	# Initialize the new array (a slightly bigger array containing an
	# entire number of tiles that will be trimmed later)
	narr <- array(0,dim=fulldims)
	origs <- integer(ndims)
	if (method[1] == "circular") {
		# Ensure circularity
		arr <- completeArray(arr,blens)
	}

	for (i in 1:B) {
		for (j in 1:tnum) {
			tile <- tiles[j]

			# Draw a random block in the original array
			for (k in 1:ndims) {
				if (method[1] == "movingblock") {
					last <- dlens[k]-blens[k]+1
					origs[k] <- sample(1:last,1)
				} else if (method[1] == "nonoverlapping") {
					origs[k] <- sample(1+blens[k]*(0:(dlens[k]%/%blens[k]-1)),1)
				} else if (method[1] == "circular") {
					last <- dlens[k]
					origs[k] <- sample(1:last,1)
				}
			}
			rndblock <- blockString(origs,blens)

			# Build the command string
			cmd <- paste0("narr[",tile,"] <- ","arr[",rndblock,"]")
			# Eval the command
			eval(parse(text=cmd))
		}

		# Apply the statistics to the rebuilt array (trimmed to the
		# original dimensions)
		resCmd <- paste0("res[",i,",] <- func(narr[",indstr,"],...)")
		eval(parse(text=resCmd))
	}

	if (len == 1) {
		res <- as.vector(res)
	} else if (!is.null(cnames)) {
		colnames(res) <- cnames
	}
	obj <- list(s=res,Tn=y)
	class(obj) <- "boodd"
	attr(obj,"kind") <- c("randomfield",method[1])
	attr(obj,"func") <- func
    return(obj)
}


## 
# ------------------------------------------------------------------------
# 
# "fieldbootP(arr,blocklens,method,...)" --
# 
# return a bootstrap sample of the random field 
# ------------------------------------------------------------------------
##

fieldbootP <- function(arr,blocklens,method=c("movingblock","nonoverlapping","circular")) {
  
  # Data lengths n_1, n_2, ..., n_d
  dlens <- dim(arr)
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
  method <- match.arg(method)
  # Block lengths b_1, b_2, ..., b_d
  blens <- blocklens
  last <- dlens-blens+1
  fulldims <- ((dlens-1)%/%blens +1)*blens
  
  # Array indices as string "1:n_1,1:n_2,...,1:n_d"
  indstr <- blockString(rep(1,ndims),dlens)
  
  # Build the tile indices (as strings) defining the covering
  # of the reconstructed array
  tiles <- blockTiles(blens,dlens)
  tnum <- length(tiles)
  
  # Initialize the new array (a slightly bigger array containing an 
  # entire number of tiles that will be trimmed later)
  narr <- array(0,dim=fulldims)
  origs <- integer(ndims)
  if (method[1] == "circular") {
    # Ensure circularity
    arr <- completeArray(arr,blens)	
  }
  
  for (j in 1:tnum) {
    tile <- tiles[j]
    
    # Draw a random block in the original array
    for (k in 1:ndims) {
      if (method[1] == "movingblock") {
        last <- dlens[k]-blens[k]+1
        origs[k] <- sample(1:last,1)
      } else if (method[1] == "nonoverlapping") {
        origs[k] <- sample(1+blens[k]*(0:(dlens[k]%/%blens[k]-1)),1)
      } else if (method[1] == "circular") {
        last <- dlens[k]
        origs[k] <- sample(1:last,1)
      }  
    }
    rndblock <- blockString(origs,blens)
    
    # Build the command string
    cmd <- paste0("narr[",tile,"] <- ","arr[",rndblock,"]")
    # Eval the command
    eval(parse(text=cmd))
  }		
  return(narr)
}





##
# ------------------------------------------------------------------------
#
# "tboot_dist(boot_obj,comp,PLT,nn,recenter)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases tboot_dist
#' @title t-bootstrap distribution
#' @description  A function to compute and plot the t-bootstrap distribution 
#' of a statistics, when an estimator of the variance is available
#' @param boot_obj bootstrap sample
#' @param comp number of the component of the vector to be plotted
#' @param PLT bool, if =TRUE, then the bootstrap histogram and the corresponding
#'  kernel estimator of the density are printed on the same graphics else it 
#'  just return the t-bootstrap distribution
#' @param nn bool, if =TRUE, then the normal approximation is superposed 
#' to the histogram
#' @param recenter bool, it =TRUE, then the data is center.
#' @details more details
#' @returns The histogram with curves which compare the rescale centered 
#' bootstrap distribution with the normal one.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{boots}}
#' @keywords bootstrap
#' @export
#' @examples
#'  m=0
#' n=30
#' alpha=0.75
#' X=rnorm(n,mean=m)
#' mv=function(X){
#'     dist=(abs(density(X)$x-quantile(X,alpha)));
#'     mm=min(dist);
#'     ind=which(dist==mm);
#'     v=density(X)$y[ind];
#'     return(c(quantile(X,alpha),alpha*(1-alpha)/(v^2*n)))}
#' # the function mv computes the estimates of the mean and variance of the 
#' # quantile
#' # generate a Monte Carlo approximation of the true distribution of the 
#' # studentized quantile
#' dt=c()
#' trueqt=qnorm(alpha)+m
#' for (i in 1:9999){
#'     X0=rnorm(n,mean=m)
#'     est=mv(X0)
#'     dt[i]=(est[1]-trueqt)/sqrt(est[2])}
#' resb=boots(X,mv,B=999)
#' # compare distributions
#' plot(ecdf(tboot_dist(resb,1)),do.points=FALSE)

tboot_dist=function(boot_obj,comp=1,PLT=TRUE,nn=TRUE,recenter=FALSE){
  boot_obj$s=as.matrix(boot_obj$s)
  d=dim(boot_obj$s)
  dhalf=d[2]/2
  
  if (comp > dhalf) { print("Impossible to compute the bootstrap-t distribution for these components")
  }
  if (recenter){ bb=(boot_obj$s[,comp]-mean(boot_obj$s[,comp]))/sqrt(boot_obj$s[,comp+dhalf])}
  else {bb=(boot_obj$s[,comp]-boot_obj$Tn[comp])/sqrt(boot_obj$s[,comp+dhalf])}
  if (PLT==TRUE){
    hist(bb,nclass=35,freq=FALSE,main="Bootstrap-t distribution")
    lines(density(bb),col="red",type="l")}
  if (nn==TRUE) curve(dnorm,from=-3,to=3,add=TRUE,col="green",type="l")
  return(bb)
}


##
# ------------------------------------------------------------------------
#
# "boot_dist(boot_obj,comp,PLT,nn,recenter)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases boot_dist
#' @title Bootstrap distribution
#' @description A function to compute the rescaled and reentered bootstrap 
#' distribution and print it. Should be compared with the normal approximation 
#' (green line)
#' @param boot_obj bootstrap sample
#' @param comp umber of the component of the vector to be plotted
#' @param PLT bool, if =TRUE, then the plot is effective else it just return 
#' the centered (rescaled) bootstrap distribution (to be compared to 
#' the gaussian one)
#' @param nn bool, if =TRUE, then the normal approximation is superposed 
#' to the histogram
#' @param recenter bool, it =TRUE, then the data is center.
#' @details more details
#' @returns The histograms with curves which compare the rescale centered 
#' bootstrap distribution with the normal one.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{bootglm}}
#' @keywords bootstrap
#' @export
#' @examples
#' m=0
#' n=30
#' alpha=0.75
#' X=rnorm(n,mean=m)
#' mv=function(X){
#'   dist=(abs(density(X)$x-quantile(X,alpha)));
#'   mm=min(dist);
#'   ind=which(dist==mm);
#'   v=density(X)$y[ind];
#'   return(c(quantile(X,alpha),alpha*(1-alpha)/(v^2*n)))}
#' # the function mv computes the estimates of the mean and variance of the 
#' # quantile
#' # generate a Monte Carlo approximation of the true distribution of the 
#' # studentized quantile
#' dt=c()
#' trueqt=qnorm(alpha)+m
#' for (i in 1:9999){
#'   X0=rnorm(n,mean=m)
#'   est=mv(X0)
#'   dt[i]=(est[1]-trueqt)/sqrt(est[2])}
#' ressm=boots(X,mv,B=999,smooth=TRUE)
#'  # compute the smooth bootstrap distribution of the quantile and the 
#'  # variance of the quantile
#' # compare distributions
#' plot(ecdf(tboot_dist(ressm,1)),do.points=FALSE)


boot_dist=function(boot_obj,comp=1,PLT=TRUE,nn=TRUE,recenter=FALSE){
  boot_obj$s=as.matrix(boot_obj$s)
  d=dim(boot_obj$s)
  var_star=var(boot_obj$s[,comp])
  
  if (recenter) {bb=(boot_obj$s[,comp]-mean(boot_obj$s[,comp]))/sqrt(var_star)}
  else  {bb=(boot_obj$s[,comp]-boot_obj$Tn[comp])/sqrt(var_star)}
  if (PLT==TRUE){
    hist(bb,nclass=35,freq=FALSE,main="Standardized bootstrap distribution")
    lines(density(bb),col="red",type="l")}
  if (nn==TRUE) curve(dnorm,from=-3,to=3,add=TRUE,col="green",type="l")
  return(bb)
}

##
# ------------------------------------------------------------------------
#
#  "pkc(nul_dist,alt_dist, alpha,ad=FALSE)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases pkc
#' @title Plot Kernel density
#' @description Function to plot kernel density estimates of null and 
#' alternative distributions, with acceptance region of the test an type II 
#' error againts an alternative
#' @param nul_dist is the (bootstrap or simulated) distribution under the null
#' @param alt_dist is the (bootstrap or simulated) distribution under an 
#' alternative
#' @param alpha is the level error of the test
#' @param ad something
#' @details some details
#' @return the plot of the kernel density estimates of null and alternative 
#' distributions
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{compute_power}}
#' @keywords bootstrap
#' @export
##

pkc<- function(nul_dist,alt_dist, alpha,ad=FALSE) {

  # compute Kernel estimators of distribution under the null and the alternative
  density_est <- density(nul_dist)
  density_alt <- density(alt_dist)

  # Compute quantiles of the null distribution of order alpha/2 and 1-alpha/2
  q_low <- quantile(nul_dist, alpha/2)
  q_high <- quantile(nul_dist, 1-alpha/2)

  # Plot kernel density estimate of null distribution
  plot(density_est, main = "Kernel Density Estimates and error of type I and II", xlab = "Confidence intervals under H0 (blue) and error of type II (orange)", ylab = "Density",col="blue")
  # Add distribution under the alternative
  lines(density_alt,col="red")

  # Highlight area between quantiles under the H0 density curve in red
  polygon(c(density_est$x, rev(density_est$x)),
          c(ifelse(density_est$x < q_low, density_est$y, 0),
            rev(ifelse(density_est$x < q_high, density_est$y, 0))),
          col = rgb(red=0,green = 0, blue = 1,alpha=0.50), border = NA)

  # Highlight area between quantiles under H1 = type II error in red

  polygon(c(density_alt$x, rev(density_alt$x)),
          c(ifelse(density_alt$x < q_low, density_alt$y, 0),
            rev(ifelse(density_alt$x < q_high, density_alt$y, 0))),
          col = rgb(red=1,green = 0, blue = 0,alpha=0.50), border = NA)


  # Add legend
  legend("topleft", legend = c("Smoothed Bootstrap distribution under the null","Smoothed Bootstrap distribution under the alternative"),
         fill =c("blue","red"), border = NA)
}



##
# ------------------------------------------------------------------------
#
#  "compute_power(null_dist, alt_dist, alpha)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases compute_power
#' @title Computing the power of the test
#' @description Function to compute the power function against an alternative 
#' distribution
#' @param null_dist s the (bootstrap or simulated) distribution under the null
#' @param alt_dist is the (bootstrap or simulated) distribution under an alternative
#' @param alpha is the level error of the test
#' @details some details
#' @return the power of the test
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{pkc}}
#' @keywords bootstrap
#' @export
##
compute_power <- function(null_dist, alt_dist, alpha) {
  power1 <- sum(alt_dist < quantile(null_dist, alpha/2)) /length(null_dist)

  power2 <- sum(alt_dist > quantile(null_dist, 1-alpha/2))/length(null_dist)

  power=power1+power2
  return(power)
}


##
# ------------------------------------------------------------------------
#
# "field.sub(arr,func,blocklens,...)" --
#
# subsampling of discrete multidimensional random fields.
#
# ------------------------------------------------------------------------
##
#' @aliases field.sub
#' @title Field subsampling 
#' @description Subsampling of discrete multidimensional random fields.
#' @param arr the data array.
#' @param func the function to apply to each sample.
#' @param blocklens a scalar or a vector of block lengths.
#' @param ... optional additional arguments for the \code{func} function.
#' @details The \code{arr} argument is a multidimensional array (with at least
#'  two dimensions). The \code{blocklens} argument specifies the block lengths
#'  in all dimensions. If it is a scalar integer value, the same size is used
#'  for all dimensions, otherwise it must be an integer vector with as many
#'  elements as there are dimensions in the array.
#' @return The \code{fieldboot} function returns an object of class 
#' \code{boodd} (see \link{class.boodd}).
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{fieldboot}}
#' @keywords bootstrap
#' @export
#' @examples 
#' set.seed(1)
#' # 2-dims array
#' dlens <- c(100,50)
#' blens <- c(6,3)
#' arr <- array(round(rnorm(prod(dlens)),2),dim=dlens)
#' resu<-field.sub(arr,mean,blens)
#' hist(resu,nclass=25)
#' N=length(resu)
#' lB=length(blens)
#' conf=mean(arr)-(quantile(resu,c(0.025,0.975))-mean(arr))*sqrt(lB)/sqrt(N)
#' conf[2:1]
#' resb=fieldboot(arr,mean,B=1000,blens)
##
field.sub <- function(arr,func,blocklens,...) {
  # Test the value returned by func
  y <- func(arr,...)
  if (!is.vector(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  
  # Data lengths n_1, n_2, ..., n_d
  dlens <- dim(arr)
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
  
  # Block lengths b_1, b_2, ..., b_d
  blens <- blocklens
  last <- dlens-blens+1
  fulldims <- ((dlens-1)%/%blens +1)*blens
  
  # Array indices as string "1:n_1,1:n_2,...,1:n_d"
  indstr <- blockString(rep(1,ndims),dlens)
  
  # Build the tile indices (as strings) defining the covering
  # of the reconstructed array
  tiles <- blockTiles(blens,last)
  tnum <- length(tiles)
  
  # Initialize results 
  res <- matrix(nrow=tnum,ncol=len)
  
  # Initialize the new array (a slightly bigger array containing an
  # entire number of tiles that will be trimmed later)
  narr <- array(0,dim=fulldims)
  origs <- integer(ndims)
  
  
  for (j in 1:tnum) {
    tile <- tiles[j]
    
    # Apply the statistics to the rebuilt array (trimmed to the
    # original dimensions)
    resCmd <- paste0("res[",j,",] <- func(arr[",tile,"],...)")
    eval(parse(text=resCmd))
  }
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  return(res)
}


# ------------------------------------------------------------------------
#
# "block.sub<- function(x,func,length.block,...)" --
#
# Block subsampling for time series using moving blocks.
#
# ------------------------------------------------------------------------
##
#' @aliases block.sub
#' @title Block subsampling 
#' @description Block subsampling for time series using moving blocks.
#' @param x the data.
#' @param func the function to apply to each sample.
#' @param lenght.block a scalar or a vector of block lengths.
#' @param ... optional additional arguments for the \code{func} function.
#' @details sth
#' @return sth
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{fieldboot}}
#' @keywords bootstrap
#' @export

block.sub<- function(x,func,length.block,...) {
  n <- length(x)
  y <- func(x,...)
  b <- length.block
  len <- length(y)
  
  # Number of blocks
  q <- n-b+1
  res <- matrix(nrow=q,ncol=len)
  
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bootstrapped series
  nx <- numeric(s*b)
  
  for (idx in 1:q) {
    res[idx,] <- func(x[idx:(idx+b-1)],...)
  }
  return(res)
} 
