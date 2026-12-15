# ===========================================================================
# File: "periodic.R"
#                        Created: 2018-07-31 11:21:48
#              Last modification: 2018-10-25 16:08:32
# Author: Bernard Desgraupes
# e-mail: <bernard.desgraupes@parisnanterre.fr>
# This file is part of the boodd project.
# ===========================================================================


seasonal_mean <- function(x,period,...) UseMethod("seasonal_mean")
seasonal_var <- function(x,period,...) UseMethod("seasonal_var")
seasonal_acf <- function(x,tau,period,...) UseMethod("seasonal_acf")
mean_coeff <- function(x,period,freq,...) UseMethod("mean_coeff")
acf_coeff <- function(x,tau,period,freq,...) UseMethod("acf_coeff")


##
# ------------------------------------------------------------------------
#
# "seasonal_mean.default(x,period,...)" --
#
# Estimators of the seasonal means of a periodically correlated time series.
#     \widehat{\mu}_s = \frac{1}{w_s} \sum_{i=0}^{w_s-1} X_{s+iperiod}
# Note that the seasons are always numbered from 1, i-e we do not take
# into account the start of the series.
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_mean.default <- function(x,period,...) {
  x <- as.vector(x)
  n <- length(x)
  if (n < period) {
    period <- n
  }
  FF <- factor(rep(1:period,length.out=n))
  res <- tapply(x,FF,mean)
  return(as.vector(res))
}


##
# ------------------------------------------------------------------------
#
# "seasonal_mean.ts(x,period,...)" --
#
# Estimators of the seasonal means for a time series object. Argument 'period'
# is optional and defaults to the frequency of the series.
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_mean.ts <- function(x,period=frequency(x),...) {
  return(seasonal_mean.default(x,period,...))
}


##
# ------------------------------------------------------------------------
#
# "seasonal_mean.embb(x,period,...)" --
#
# Estimators of the seasonal means of a bootstrap sample obtained by EMBB.
#     \widehat{\mu}_s^{*}=\frac{1}{v^*_s}\sum_{i\in TI_s} X_{i}^{*}
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_mean.embb <- function(x,period,...) {
  if (missing(period)) {stop("period 'period' is required")}
  res <- numeric(period)
  S <- ((x[,2]-1)%%period) + 1
  for (s in 1:period) {
    I <- which(S==s)
    if (length(I)>0) {
      res[s] <- mean(x[I])
    } else {
      res[s] <- 0
    }
  }
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "seasonal_var.default(x,period,...)" --
#
# Estimators of the seasonal variances of a periodically correlated time series.
#     \widehat{\sigma}_s^2 = \frac{1}{w_s} \sum_{i=0}^{w_s-1}
#                                    ( X_{s+iperiod}-\widehat{\mu}_s )^2
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_var.default <- function(x,period,...) {
  muhat <- seasonal_mean(x,period)
  x <- as.vector(x)
  n <- length(x)
  if (n<period) {
    period <- n
  }
  res <- numeric(period)
  for (s in 1:period) {
    # Number of periodic indices s, s+d, s+2*d, ... up to n
    # This is E((n-s)/d)
    nd <- floor((n-s)/period)
    res[s] <- mean( (x[s+(0:nd)*period]-muhat[s])^2 )
  } 
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "seasonal_var.ts(x,period,...)" --
#
# Estimators of the seasonal variances for a time series object. Argument 'period'
# is optional and defaults to the frequency of the series.
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_var.ts <- function(x,period=frequency(x),...) {
  return(seasonal_var.default(x,period,...))
}


##
# ------------------------------------------------------------------------
#
# "seasonal_var.embb(x,period,...)" --
#
# Estimators of the seasonal variances of a bootstrap sample obtained by
# EMBB.
#     \widehat{\sigma}_s^{*2}=\frac{1}{v_s^*}\sum_{i\in TI_s} ( X^{*}_i-\widehat{\mu}_s)^2
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_var.embb <- function(x,period,...) {
  if (missing(period)) {stop("period 'period' is required")}
  X <- as.vector(x[,1])
  S <- ((x[,2]-1)%%period) + 1
  n <- length(X)
  res <- numeric(period)
  muhat <- seasonal_mean(x,period)
  for (s in 1:period) {
    I <- which(S==s)
    if (length(I)>0) {
      res[s] <- mean( (X[I]-muhat[s])^2 )
    } else {
      res[s] <- 0
    }
  }
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "seasonal_acf.default(x,tau,period,...)" --
#
# Estimators of the seasonal autocovariances of a periodically correlated
# time series.
#     \widehat{B}(s,\tau) = \frac{1}{w} \sum_{k=0}^{w-1}
#                        ( X_{s+kperiod}-\widehat{\mu}_s ) ( X_{s+\tau+kperiod}-\widehat{\mu}_{<s+\tau>} )
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_acf.default <- function(x,tau,period,...) {
  #if (!is.vector(tau) || !(round(tau)==tau) || any(tau<0)) {
  #  stop("argument 'tau' must be a vector of positive integers")
  #}

  muhat <- seasonal_mean(x,period)
  x <- as.vector(x)
  n <- length(x)
  w <- n%/%period
  lh <- length(tau)
  res <- matrix(nrow=lh,ncol=period)
  base <- (0:(w-1))*period
  
  maxidx <- w*period+max(tau)
  if (maxidx > n) {
    # Observations beyond n are set to their seasonal mean, so that the
    # corresponding centered products are 0 (padding with 0 before centering
    # made the estimator depend on the level of the series)
    tpad <- (n+1):maxidx
    x <- c(x,muhat[(tpad-1)%%period+1])
  }
  
  for (i in 1:lh) {
    h <- tau[i]
    for (s in 1:period) {
      mus <- muhat[s]
      mush <- muhat[(s+h-1)%%period+1]
      res[i,s] <- mean( (x[base+s]-mus) * (x[base+s+h]-mush) )
    }
  }
  if (lh == 1) {
    return(as.vector(res))
  } else {
    rownames(res) <- tau
    colnames(res) <- 1:period
    return(res)
  }
}

.boodd_seasonalACF_default_native <- function(x,tau,period) {
  x0 <- x
  muhat <- seasonal_mean(x,period)
  x <- as.vector(x)
  n <- length(x)
  w <- n%/%period
  lh <- length(tau)
  maxidx <- w*period+max(tau)
  if (maxidx > n) {
    # Observations beyond n are set to their seasonal mean, so that the
    # corresponding centered products are 0 (padding with 0 before centering
    # made the estimator depend on the level of the series)
    tpad <- (n+1):maxidx
    x <- c(x,muhat[(tpad-1)%%period+1])
  }
  if (is.loaded("boodd_seasonal_acf_default") &&
      all(tau >= 0) && is.numeric(x)) {
    res <- .Call("boodd_seasonal_acf_default", as.numeric(x), tau,
                 as.integer(period), as.numeric(muhat), as.integer(w),
                 PACKAGE = "boodd")
    if (lh == 1) {
      return(as.vector(res))
    } else {
      rownames(res) <- tau
      colnames(res) <- 1:period
      return(res)
    }
  }
  # fallback on the original (not padded) series
  seasonal_acf.default(x0,tau,period)
}


##
# ------------------------------------------------------------------------
#
# "seasonal_acf.ts(x,tau,period,...)" --
#
# Estimators of the seasonal autocovariances for a time series object.
# Argument 'period' is optional and defaults to the frequency of the series.
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_acf.ts <- function(x,tau,period=frequency(x),...) {
  return(seasonal_acf.default(x,tau,period,...))
}


##
# ------------------------------------------------------------------------
#
# "seasonal_acf.embb(x,tau,period,...)" --
#
# Estimators of the seasonal autocovariances of a bootstrap sample
# obtained by EMBB.
#     \widehat{B}^{*}(s,\tau)=\frac{1}{v_s^*}\sum_{t\in TI_s}
# 			          (X^{*}_{t}-\widehat{\mu}_speriod)
# 			          (X^{*}_{t+\tau}-\widehat{\mu}_{<s+\tau>}period)
#
# ------------------------------------------------------------------------
##
#' @export
seasonal_acf.embb <- function(x,tau,period,...) {
  if (missing(period)) {stop("period 'period' is required")}
  if (!is.vector(tau) || !all(round(tau)==tau) || any(tau<0)) {
    stop("argument 'tau' must be a vector of positive integers")
  }
  X <- as.vector(x[,1])
  S <- ((x[,2]-1)%%period) + 1
  n <- length(X)
  w <- n%/%period
  lh <- length(tau)
  res <- matrix(nrow=lh,ncol=period)
  muhat <- seasonal_mean(x,period)
  
  for (i in 1:lh) {
    h <- tau[i]
    for (s in 1:period) {
      I <- which(S==s)
      if (length(I)>0) {
        mus <- muhat[s]
        mush <- muhat[(s+h-1)%%period+1]
        # Centered products for which t+tau > n are 0 (the divisor is still
        # the number of indices of season s); before, X was padded with 0
        # before centering, which made the result depend on the level
        J <- I[I+h <= n]
        res[i,s] <- sum( (X[J]-mus) * (X[J+h]-mush) ) / length(I)
      } else {
        res[i,s] <- 0
      }
    }
  }
  if (lh == 1) {
    return(as.vector(res))
  } else {
    rownames(res) <- tau
    colnames(res) <- 1:period
    return(res)
  }
}


##
# ------------------------------------------------------------------------
#
# "mean_coeff.default(x,period,freq,...)" --
#
# Estimators of the Fourier coefficients of the mean of a periodically
# correlated time series.
#     \widehat{b}(\gamma) = \frac{1}{n}\sum_{t=1}^n X_t e^{-i\gamma t}
#
# ------------------------------------------------------------------------
##
#' @export
mean_coeff.default <- function(x,period,freq=NULL,...) {
  if (missing(period)) {stop("period 'period' is required")}
  if (is.null(freq)) {
    freq <- (2*pi*(0:(period-1)))/period
  }
  x <- as.vector(x)
  lf <- length(freq)
  n <- length(x)
  t <- 1:n
  res <- numeric(lf)
  
  for (i in 1:lf) {
    f <- freq[i]
    eit <- complex(modulus=1,argument=-f*t)
    res[i] <- mean(x*eit)
  }
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "mean_coeff.ts(x,period,freq,...)" --
#
# Estimators of the Fourier coefficients of the mean for a time series object.
# Argument 'period' is optional and defaults to the frequency of the series.
#
# ------------------------------------------------------------------------
##
#' @export
mean_coeff.ts <- function(x,period=frequency(x),freq=NULL,...) {
  return(mean_coeff.default(x,period,freq,...))
}


##
# ------------------------------------------------------------------------
#
# "mean_coeff.embb(x,freq,...)" --
#
# Estimators of the Fourier coefficients of the mean of a bootstrap sample
# obtained by EMBB.
#     \widehat{b}^*_n(\gamma)=\frac{1}{n}\sum_{t=1}^{n}X^*_t \exp(-i\gamma t^*)
#
# ------------------------------------------------------------------------
##
#' @export
mean_coeff.embb <- function(x,period=NULL, freq,...) {
  X <- as.vector(x[,1])
  t_star <- as.vector(x[,2])
  t <- as.vector(x[,2])
  lf <- length(freq)
  res <- numeric(lf)
  for (i in 1:lf) {
    f <- freq[i]
    eit <- complex(modulus=1,argument=-f*t_star)
    res[i] <- mean(X*eit)
  }
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "acf_coeff.default(x,tau,period,freq,...)" --
#
# Estimators of the Fourier coefficients of the autocovariance of a
# periodically correlated time series.
#     \widehat{a}(\lambda,\tau) = \frac{1}{n}\sum_{t=1-\min\{\tau,0\}}^{n-\max\{\tau,0\}}
# 			 (X_{t+\tau}-\widehat{\mu}_n(t+\tau))
# 			 (X_{t}-\widehat{\mu}_n(t))e^{-i\lambda t}
#
# ------------------------------------------------------------------------
##
#' @export
acf_coeff.default <- function(x,tau,period,freq=NULL,...) {
  if (!is.vector(tau) || !all(round(tau)==tau)) {
    stop("argument 'tau' must be a vector of integers")
  }
  if (is.null(freq)) {
    freq <- 2*pi*(0:(period-1))/period
  }
  lf <- length(freq)
  n <- length(x)
  lh <- length(tau)
  res <- matrix(nrow=lh,ncol=lf)
  
  # Calculate the mean estimator
  muhat <- numeric(n)
  bhat <- mean_coeff(x,period)
  for (j in 1:n) {
    muhat[j] <- sum(bhat*complex(modulus=1,argument=freq*j))
  }
  
  for (i in 1:lh) {
    h <- tau[i]
    if (h >= 0) {
      t <- 1:(n-h)
    } else {
      t <- (1-h):n
    }
    # Calculate the Fourier coefficients estimator of the acf for lag h
    for (j in 1:lf) {
      f <- freq[j]
      eit <- complex(modulus=1,argument=-f*t)
      res[i,j] <- mean((x[t+h]-muhat[t+h])*(x[t]-muhat[t])*eit)
    }
  }
  
  if (lh == 1) {
    return(as.vector(res))
  } else {
    rownames(res) <- tau
    colnames(res) <- paste("f",0:(lf-1),sep="")
    return(res)
  }
}


##
# ------------------------------------------------------------------------
#
# "acf_coeff.ts(x,tau,period,freq,...)" --
#
# Estimators of the Fourier coefficients of the autocovariance for a time
# series object. Argument 'period' is optional and defaults to the frequency of
# the series.
#
# ------------------------------------------------------------------------
##
#' @export
acf_coeff.ts <- function(x,tau,period=frequency(x),freq=NULL,...) {
  return(acf_coeff.default(x,tau,period,freq,...))
}


##
# ------------------------------------------------------------------------
#
# "acf_coeff.embb(x,tau,freq,...)" --
#
# Estimators of the Fourier coefficients of the autocovariance of a
# bootstrap sample obtained by EMBB.
# For the sake of simplicity we assume that E[X_t]\equiv 0.
#     \widehat{a}^*_n (\lambda,\tau)=\frac{1}{n}\sum_{t=1}^{n-\tau}X^*_t X^*_{t+\tau}\exp (-i\lambda t^*)
#
# ------------------------------------------------------------------------
##
#' @export
acf_coeff.embb <- function(x,tau,period=NULL,freq,...) {
  if (!is.vector(tau) || !all(round(tau)==tau)) {
    stop("argument 'tau' must be a vector of integers")
  }
  X <- as.vector(x[,1])
  t_star <- as.vector(x[,2])
  #t_star <- as.vector(t_star[1:(n-tau)])
  t <- as.vector(x[,2])
  n <- length(X)
  lf <- length(freq)
  lh <- length(tau)
  res <- matrix(nrow=lh,ncol=lf)
  
  for (i in 1:lh) {
    h <- tau[i]
    if (h >= 0) {
      t <- 1:(n-h)
    } else {
      t <- (1-h):n
    }
    # Time indices for this lag (computed for each lag separately)
    ts_h <- t_star[t]
    # Calculate the Fourier coefficients estimator of the acf for lag h
    for (j in 1:lf) {
      f <- freq[j]
      eit <- complex(modulus=1,argument=-f*ts_h)
      res[i,j] <- sum(X[t]*X[t+h]*eit)/n
    }
  }
  
  if (lh == 1) {
    return(as.vector(res))
  } else {
    rownames(res) <- tau
    colnames(res) <- paste("f",0:(lf-1),sep="")
    return(res)
  }
}



##
# ------------------------------------------------------------------------
#
# "embb_sample(x,length.block,method)" --
#
# Extended moving block bootstrap (EMBB) for periodically correlated time
# series (PC) and for almost periodically correlated time series (APC).
# EMBB exists in 2 versions: standard (like MBB) and circular (like
# circular MBB). Method names maybe abbreviated.
# Note that, even for circular approach, we do not need to take care of
# having an integer number of periods. We just take the rest of blocks
# from the beginning of the sample, not thinking of periodicity.
#
# ------------------------------------------------------------------------
##
#' @export
embb_sample <- function(x,length.block,method=c("movingblock","circular")) {
  # Check the arguments
  .boodd_check_data(x)
  .boodd_check_block(length.block,length(x))
  if (!is.ts(x)) {
    x <- ts(x)
  }
  if (length.block >= length(x)) {
    stop("the block length must be less than the size of the time series")
  }
  method <- match.arg(method)
  
  if (method[1] == "movingblock") {
    res <- moving.embb(x,length.block)
  } else if (method[1] == "circular") {
    res <- circular.embb(x,length.block)
  }
  #class(res) <- c("embb","matrix")
  class(res) <- c("embb")
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "mean.embb(x,...)" --
#
# Mean of the bootstrapped values of an EMBB sample. Only the first column
# (bootstrapped x) is used: the second column contains time indices.
#
# ------------------------------------------------------------------------
##
#' @title Mean of an EMBB bootstrap sample
#' @description Computes the mean of the bootstrapped values (first column) of an EMBB object.
#' @param x An object of class \code{embb}, typically obtained with
#' \code{\link{embb_sample}}.
#' @param ... Further arguments passed to \code{\link[base]{mean}}.
#' @return The mean of the bootstrapped values (first column of \code{x}). The second
#' column, which contains the original time indices, is ignored.
#' @seealso \code{\link{embb_sample}}.
#' @examples
#' set.seed(1)
#' n <- 120; d <- 12
#' x <- ts(cos(2*pi*(1:n)/d) + rnorm(n), frequency = d)
#' xb <- embb_sample(x, length.block = 12, method = "movingblock")
#' mean(xb)   # mean of the bootstrapped values
#' mean(x)    # mean of the original series
#' @export
mean.embb <- function(x,...) {
  base::mean(unclass(x)[,1],...)
}


##
# ------------------------------------------------------------------------
#
# "moving.embb(x,length.block)" --
#
# Standard extended moving block method. The function returns a bivariate
# series as a matrix whose first column is the bootstrapped x and second
# column contains the original time indices of the chosen observations.
#
# ------------------------------------------------------------------------
##
#' @export
moving.embb <- function(x,length.block) {
  n <- length(x)
  b <- length.block
  I <- 1:n
  # Number of blocks
  q <- n-b+1
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bivariate bootstrapped series
  res <- matrix(nrow=s*b,ncol=2)
  
  # Bootstrap the blocks (represented by their starting index)
  bb <- sample(1:q,size=s,replace=TRUE)
  idx <- rep(bb,each=b) + rep(0:(b-1),times=s)
  res[,1] <- x[idx]
  res[,2] <- I[idx]
  return(res[I,])
}


##
# ------------------------------------------------------------------------
#
# "circular.embb(x,length.block)" --
#
# Standard extended moving block method. The function returns a bivariate
# series as a matrix whose first column is the bootstrapped x and second
# column contains the original time indices of the chosen observations.
#
# ------------------------------------------------------------------------
##
#' @export
circular.embb <- function(x,length.block) {
  n <- length(x)
  b <- length.block
  I <- 1:n
  # Ensure circularity
  x <- c(x,x[1:(b-1)])
  I <- c(I,1:(b-1))
  
  # Number of sections
  s <- ((n-1) %/% b)+1
  # Bivariate bootstrapped series
  res <- matrix(nrow=s*b,ncol=2)
  
  # Bootstrap the blocks (represented by their starting index)
  bb <- sample(1:n,size=s,replace=TRUE)
  idx <- rep(bb,each=b) + rep(0:(b-1),times=s)
  res[,1] <- x[idx]
  res[,2] <- I[idx]
  return(res[1:n,])
}
