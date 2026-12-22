## $Id: ppw.R,v 1.47 2008/12/12 14:52:17 jracine Exp jracine $

## Original code in Matlab by A. Patton, R translation and
## modifications by C. Parmeter and J. Racine.
##
## We are grateful to Andrew Patton and Dimitris Politis for their
## assistance and feedback. Kindly report features, deficiencies, and
## improvements to racinej@mcmaster.ca.
##
## The citation is A. Patton, D.N. Politis, and H. White (2008,
## forthcoming), "CORRECTION TO `Automatic Block-Length Selection for
## the Dependent Bootstrap' by D.N. Politis and H. White". This is
## based on the article by Politis, D.N., and H. White (2004),
## "Automatic block-length selection for the dependent bootstrap."
## Econometric Reviews, vol. 23.
##
## INPUTS:  data, an n x k matrix.
##
## OUTPUTS: b_star, a k x 2 matrix of optimal bootstrap block lengths
## for the stationary bootstrap and circular bootstrap (BstarSB,
## BstarCB).

#' @aliases lam
#' @title Lag window
#' @description  The function \code{lam} is used to construct a "flat-top" lag window
#' for spectral estimation based on Politis, D.N. and J.P. Romano (1995),
#' "Bias-Corrected Nonparametric Spectral Estimation", Journal of Time Series
#' Analysis, vol. 16, No. 1.
#' @param s a time series.
#' @details This function constructs a lag window used in spectral estimation.
#' More details about the lag window and its usage can be found in the referenced papers.
#' @return  A lag window for spectral estimation.
#' @author Original code in Matlab by A. Patton, R translation and modifications
#'  by C. Parmeter and J. Racine. We are grateful to Andrew Patton and Dimitris
#'   Politis for their assistance and feedback. Kindly report features,
#'   deficiencies, and improvements to \email{racinej@mcmaster.ca}.
#' @references Patton, A., Politis, D.N. and  White, H. (2009).
#'  Correction to ``Automatic Block-Length Selection for the Dependent Bootstrap''
#'   by D. Politis and H. White, \emph{Econometric Reviews}, \bold{ 28}, 372-375.
#' @seealso \code{\link{blockboot}}, \code{\link{b_star}}
#' @keywords "Stationary time series" "Optimal block length"
#' @export
#' @examples
#' # Generate a sequence for testing
#' s <- seq(-1, 1, by = 0.1)
#' # Calculate the lag window using the lam function
#' lag_window <- lam(s)
#' # Plot the generated lag window
#' plot(lag_window, type="l")

lam <- function(s){
  return((abs(s)>=0)*(abs(s)<0.5)+2*(1-abs(s))*(abs(s)>=0.5)*(abs(s)<=1))
}

##  Note that an example for usage appears at the bottom of
## this file. If you use this function as input into a routine such as
## tsboot() in the boot library (Angelo Canty and Brian Ripley
## (2008). boot: Bootstrap R (S-Plus) Functions. R package version
## 1.2-34.) you ought to use the option round=TRUE.
#' Bootstrap Block Length Choice in the Stationary Case
#' 
#' This function calculates the optimal bootstrap block lengths for both the
#' Stationary Bootstrap, Nonoverlapping Block Bootstrap, Circular Block
#' Bootstrap and Moving Block Bootstrap methods, based on the data provided.
#' 
#' \code{b_star} computes optimal block lengths for bootstrapping time series
#' data, utilizing autocorrelation and autocovariance measures. The function
#' incorporates several parameters, including \code{mmax}, and \code{Bmax}, to
#' refine the block length calculations. The method involves a detailed
#' analysis of the data's autocorrelation structure to identify the most
#' suitable block lengths for bootstrapping procedures.
#' 
#' @param x A time series or a matrix of time series data.
#' @param mmax An integer constant representing the maximum lag. By default
#' determined by the data.
#' @param Bmax An integer constant representing the maximum block length. By
#' default determined by the data.
#' @param round A boolean indicating whether the resulting block lengths should
#' be rounded.
#' @param data Former name of the argument \code{x} (deprecated, still accepted
#' with a warning).
#' @return A k x 2 matrix, where each row corresponds to a time series (a
#' column of \code{x}): the first column gives the optimal (expected) block
#' length for the Stationary Bootstrap and the second column the optimal block
#' length for the Circular Block Bootstrap, which is also used for the Moving
#' Block Bootstrap.
#' @author Original code in Matlab by A. Patton. R translation and
#' modifications by C. Parmeter and J. Racine, \email{racinej@@mcmaster.ca}. We
#' are grateful to Andrew Patton and Dimitris Politis for their assistance and
#' feedback, and for allowing us to include this function in this package.
#' @seealso \code{\link{blockboot}}, \code{\link{lam}}.
#' @references Politis, D.N., and White, H. (2004). Automatic block-length
#' selection for the dependent bootstrap. \emph{Econometric Reviews},
#' \bold{23}, 53-70.
#' 
#' Patton, A., Politis, D.N., and White, H. (2009). Correction to `Automatic
#' Block-Length Selection for the Dependent Bootstrap' by D.N. Politis and H.
#' White. \emph{Econometric Reviews}, \bold{28}, 372-375.
#' @keywords blocks
#' @examples
#' 
#' # Simulate an ARIMA process
#' X <- arima.sim(n = 200, model = list(ar = c(0.5, 0.4), ma = 0.5))
#' # Calculate the optimal bootstrap block lengths
#' optimal_choice <- b_star(X)
#' print(optimal_choice)
#' 
#' @export




b_star <- function(x,
                   mmax= NULL,
                   Bmax = NULL,
                   round = FALSE, data){
  # Former argument names (deprecated) are still accepted
  if (!missing(data)) { .boodd_deprecated_arg("data", "x"); x <- data }
  if (!missing(x)) data <- x
  # Check the arguments
  .boodd_check_data(data,"x")

  ## Convert the data object to a data frame to handle both vectors
  ## and matrices.

  data <- data.frame(data)
  n <- nrow(data)
  k <- ncol(data)

  ## Set Defaults. Note that in footnote c, page 59, for Kn Politis
  ## and White (2004) use max(5,log10(n)). Since this must be an
  ## integer we use ceiling(log10(n)).
  Kn <- max(5,ceiling(log10(n)))
  if (is.null(mmax)) mmax <- ceiling(sqrt(n))+Kn
  if (is.null(Bmax)) Bmax <- ceiling(min(3*sqrt(n),n/3))
  c <- qnorm(0.975)

  ## Create two vectors of length k in which we store results.

  BstarSB <- numeric(length=k)
  BstarCB <- numeric(length=k)

  ## Now we loop through each variable in data (i.e., column,
  ## data[,i]).

  for(i in 1:k) {

    ## We first obtain the autocorrelations rho(1),...,rho(mmax) (we
    ## need to drop the first autocorrelation as it is rho(0), hence
    ## acf[-1]). This is the default in acf [type="correlation"]. Note
    ## that Patton uses sample correlations after dropping the first
    ## mmax observations, while we instead use the acf to obtain
    ## rho(k).

    rho.k <- acf(data[,i],
                 lag.max = mmax,
                 type = "correlation",
                 plot = FALSE)$acf[-1]

    ## Next we compute mhat. The use of c*sqrt(log10(n)/n) for
    ## critical values is given in footnote c of Politis and White
    ## (2004, page 59), and the approach for determining mhat is
    ## described in footnote c.

    rho.k.crit <- c*sqrt(log10(n)/n)

    ## Compute the number of insignificant runs following each rho(k),
    ## k=1,...,mmax.

    insignificant <- abs(rho.k) < rho.k.crit
    cinsignificant <- c(0L,cumsum(insignificant))
    num.insignificant <- cinsignificant[(Kn+1):(mmax+1)] -
      cinsignificant[1:(mmax-Kn+1)]

    ## If there are any values of rho(k) for which the Kn proceeding
    ## values of rho(k+j), j=1,...,Kn are all insignificant, take the
    ## smallest rho(k) such that this holds (see footnote c for
    ## further details).

    if(any(num.insignificant==Kn)) {
      mhat <- which(num.insignificant==Kn)[1]
    } else {

      ## If no runs of length Kn are insignificant, take the smallest
      ## value of rho(k) that is significant.

      if(any(abs(rho.k) > rho.k.crit)) {

        lag.sig <- which(abs(rho.k) > rho.k.crit)
        k.sig <- length(lag.sig)

        if(k.sig == 1) {

          ## When only one lag is significant, mhat is the sole
          ## significant rho(k).

          mhat <- lag.sig

        } else {

          ## If there are more than one significant lags but no runs
          ## of length Kn, take the largest value of rho(k) that is
          ## significant.

          mhat <- max(lag.sig)

        }

      } else {

        ## When there are no significant lags, mhat must be the
        ## smallest positive integer (footnote c), hence mhat is set
        ## to one.

        mhat <- 1

      }

    }

    ## Compute M (mhat is at least one).

    M <- ifelse(2*mhat > mmax, mmax, 2*mhat)

    ## We compute BstarSB and BstarCB using the formulas in the above
    ## references. Now we require the autocovariance R(k) (hence
    ## type="covariance" in the acf call). Note that Patton uses
    ## sample covariances after dropping the first mmax observations,
    ## while we instead use the acf with type="covariance" to obtain
    ## R(k). Note also that we require R(0) hence we do not drop it as
    ## we did for rho(k) via acf(...)$acf[-1].

    kk <- seq(-M,M)

    R.k <- ccf(data[,i], data[,i],
               lag.max = M,
               type = "covariance",
               plot = FALSE)$acf

    Ghat <- sum(lam(kk/M)*abs(kk)*R.k)
    DCBhat <- 4/3*sum(lam(kk/M)*R.k)^2
    DSBhat <- 2*sum(lam(kk/M)*R.k)^2
    BstarSB[i] <- ((2*Ghat^2)/DSBhat)^(1/3)*n^(1/3)
    BstarCB[i] <- ((2*(Ghat^2)/DCBhat)^(1/3))*(n^(1/3))

  }

  ## The user can choose whether they want rounded values returned or
  ## not. BstarCB is rounded up, BstarSB simply rounded but both must
  ## be positive integers.

  if(round == FALSE) {

    BstarSB <- ifelse(BstarSB > Bmax, Bmax, BstarSB)
    BstarCB <- ifelse(BstarCB > Bmax, Bmax, BstarCB)

  } else {

    BstarSB <- ifelse(BstarSB > Bmax, Bmax, ifelse(BstarSB < 1, 1, round(BstarSB)))
    ## old:    BstarCB <- ifelse(BstarCB > Bmax, Bmax, ifelse(BstarCB < 1, 1, ceiling(BstarCB)))
    BstarCB <- ifelse(BstarCB > Bmax, Bmax, ifelse(BstarCB < 1, 1, max(1,round(BstarCB))))

  }

  return(cbind(round(BstarSB), round(BstarCB)))

}

##

# ------------------------------------------------------------------------
#
# "bopt_circy(x, period, PLT=FALSE, ...)" --
#
# Optimal choice of the bootstrap block length for periodically correlated
# time series (overall mean and seasonal means; GSBB, CGSBB, EMBB, CEMBB).
#
# Constants of the corrected theory (Bertail and Dudek, corrected version of
# the Bernoulli paper, 2026; Chapter 8 of the book), B(s,k) = Cov(X_s, X_{s+k}):
#
#     b_opt = (2 G^2 / D)^{1/3} n^{1/3}
#
#   overall mean  : Bbar(k) = (1/d) sum_s B(s,k),
#                   G = sum_k |k| Bbar(k),  D = (4/3) sigma_as^4,
#                   sigma_as^2 = sum_k Bbar(k) = 2 pi f_0(0)
#                   (no factor d^2; only the harmonic 0 of the ACF is needed)
#   seasonal mean : G_s = d sum_k |k| B(s,kd),  D_s = (4/3) sigma_{s,as}^4,
#                   sigma_{s,as}^2 = sum_k B(s,kd);  for all the seasonal
#                   means b_all = (2 sum_s G_s^2 / sum_s D_s)^{1/3} n^{1/3}.
#
# Two ways of truncating the infinite sums are implemented:
#   truncation = "flat-top": flat-top lag window lam() with the data-driven
#                bandwidth of Politis and White (2004), as in b_star();
#   truncation = "average" : plain truncation at the levels K = levels[1],...,
#                levels[2], the truncated sums being averaged over K
#                (procedure of Bertail and Dudek (2024)).
#
# ------------------------------------------------------------------------
#' @aliases bopt_circy
#' @title Optimal Bootstrap Block Length for Periodically Correlated Time Series
#' @description Calculates the optimal block length for Generalized Seasonal
#' Block Bootstrap (GSBB), Extension of Moving Block Bootstrap (EMBB),
#' and their circular versions CGSBB and CEMBB for periodically
#' correlated time series, in the problems of the overall mean
#' and seasonal means estimation.
#' @param x A numeric vector representing a periodically correlated time series.
#' @param period An integer; period length of \code{x}.
#' @param plot Logical. If \code{TRUE} the function plots the estimated Mean Square Error (MSE)
#'       of the bootstrap variance estimator for the admissible block lengths. The
#'       block lengths smaller than the lower bound of the selection (the bandwidth of
#'       the flat-top lag window, or the period for the EMBB and CEMBB), which cannot
#'       be selected, are shown in grey and the lower bound is marked by a dashed
#'       vertical line. By default it is equal to \code{FALSE}.
#' @param parameter The possible bopt_circy parameters are:
#' \itemize{
#' \item \code{"mean"} - the overall mean,
#' \item \code{"seasonal mean"} - all the seasonal means.
#' }
#' @param method A choice of the block bootstrap method:
#' \itemize{
#' \item \code{"GSBB"} - Generalized Seasonal Block Bootstrap,
#' \item \code{"CGSBB"} - Circular version of GSBB,
#' \item \code{"EMBB"} - Extension of Moving Block Bootstrap,
#' \item \code{"CEMBB"} - Circular version of EMBB.
#' }
#' @param plot_range If \code{plot=TRUE}, the largest block length shown on the x-axis of the
#' plot of MSE. By default \code{plot_range = 2*period}; the range is always extended
#' so that the optimal block length is visible.
#' @param truncation The way the infinite sums of autocovariances defining the constants
#' are truncated:
#' \itemize{
#' \item \code{"flat-top"} (default) - flat-top lag window \code{\link{lam}} with the
#'     data-driven bandwidth of Politis and White (2004), as in \code{\link{b_star}},
#' \item \code{"average"} - plain truncation at several levels, the truncated sums being
#'     averaged over the levels (see \code{levels}).
#' }
#' @param levels Used only if \code{truncation = "average"}. A vector of two integers,
#' the smallest and the largest truncation level (lag). By default
#' \code{c(floor(n^(1/4)), floor(n^(1/3)))} increased by \code{2*period}.
#' @param equal_means Logical. Used only for \code{parameter = "mean"} and the methods
#' \code{"EMBB"} and \code{"CEMBB"}. \code{TRUE} if the seasonal means are all equal, in which
#' case any block length is admissible. By default (\code{NULL}) the equality of the
#' seasonal means is tested by a one-way analysis of variance at the level 5\%.
#' @param details Logical. If \code{TRUE} a list with the optimal block length and the
#' estimated constants is returned. By default it is equal to \code{FALSE}.
#' @param PLT Former name of the argument \code{plot} (deprecated, still accepted with a warning).
#' @details
#' For each bootstrap method implemented here,
#' the function \code{bopt_circy} computes the optimal block length
#' for periodically correlated (PC) time series.
#' The optimal block length is obtained by minimization of the
#' MSE of the bootstrap variance estimator, which gives
#' \eqn{\hat b=(2\hat G^2/\hat D)^{1/3}n^{1/3}} (see Bertail and Dudek (2024) and
#' Chapter 8 of Bertail and Dudek (2025) for the corrected constants).
#' Denote by \eqn{B(s,k)=Cov(X_s,X_{s+k})} the seasonal autocovariances (estimated by
#' \code{\link{seasonal_acf}}) and by \eqn{d} the period length. For the overall mean,
#' \eqn{G=\sum_k |k|\bar B(k)} and \eqn{D=(4/3)\sigma_{as}^4}, where
#' \eqn{\bar B(k)=d^{-1}\sum_s B(s,k)} and \eqn{\sigma_{as}^2=\sum_k \bar B(k)}.
#' For the seasonal means, \eqn{G_s=d\sum_k |k|B(s,kd)},
#' \eqn{D_s=(4/3)\sigma_{s,as}^4} with \eqn{\sigma_{s,as}^2=\sum_k B(s,kd)}, and
#' \eqn{\hat b=(2\sum_s \hat G_s^2/\sum_s \hat D_s)^{1/3}n^{1/3}}.
#'
#' With \code{truncation = "flat-top"} the sums are computed with the weights
#' \code{lam(k/M)}, where \eqn{M=2\hat m} and \eqn{\hat m} is the smallest lag after
#' which the (season-averaged, respectively seasonal) autocorrelations are negligible.
#' In this case the block length is not allowed to be smaller than the bandwidth
#' \eqn{M} (than \eqn{d} times the average of the bandwidths of the seasons, for the
#' seasonal means).
#' With \code{truncation = "average"} the sums are truncated at each level between
#' \code{levels[1]} and \code{levels[2]} and averaged. The variance of a sum of
#' \eqn{k\hat B(k)} truncated at the level \eqn{K} is of order \eqn{K^3/n}, so that
#' large levels give very unstable results.
#'
#' The plug-in value \eqn{\hat b} is kept between the lower bound \code{bmin} and the upper
#' bound \eqn{\lceil\min(3\sqrt{n},n/3)\rceil} (the same cap as in \code{\link{b_star}}).
#' The block length returned is the admissible integer closest to \eqn{\hat b} among the
#' admissible integers not smaller than \code{bmin}.
#' For the overall mean, the \code{GSBB} and \code{CGSBB} require \eqn{\gcd(b,d)=1}, while the
#' \code{EMBB} and \code{CEMBB} require \eqn{b} to be a multiple of \eqn{d} unless the seasonal
#' means are all equal (see \code{equal_means}). For the seasonal means there is no
#' restriction on \eqn{b} (except \eqn{b\ge d} for the \code{EMBB} and \code{CEMBB}).
#' With \code{truncation = "average"} the returned \code{D} is the average of
#' \eqn{(4/3)\sigma^4(K)} over the truncation levels, which is not
#' \eqn{(4/3)\sigma^4} computed with the averaged \code{sigma2}.
#' @return
#' Returns the optimal block length (integer) for the chosen block bootstrap method.
#' If \code{details = TRUE}, returns a list with the components \code{b} (optimal block
#' length), \code{bhat} (its value before rounding to an admissible integer), \code{G},
#' \code{D}, \code{sigma2} (estimated constants; vectors of length \code{period} for the
#' seasonal means), \code{M} (bandwidths or truncation levels), \code{bmin} (lower
#' bound applied to \code{bhat}) and \code{rule} (restriction on the block length).
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#'
#' Bertail, P. and Dudek, A.E. (2024). Optimal choice of bootstrap block length
#' for periodically correlated time series, \emph{ Bernoulli}, \bold{30}, 2521-2545.
#'
#' Politis, D.N. and White, H. (2004). Automatic block-length selection for the
#' dependent bootstrap, \emph{Econometric Reviews}, \bold{23}, 53-70.
#'
#' @seealso \code{\link{blockboot_seasonal}}, \code{\link{embb_sample}}, \code{\link{b_star}}.
#' @keywords bootstrap
#' @concept periodically correlated
#' @concept optimal block length
#' @export
#' @examples
#' # Generate a periodically correlated time series
#' n=200
#' b <- arima.sim(n = n, model = list(ar = c(0.5, 0.4), ma = 0.5))
#' period <- 12
#' x <- 5*cos(2 * pi /period * (1:n))+5*b * cos(2 * pi /period * (1:n))
#' # Calculate the optimal block length for GSBB
#' optimal_choice <- bopt_circy(x, period, parameter= "mean", method= "GSBB")
#' print(optimal_choice)
#' # Optimal block length for the seasonal means, with the estimated constants
#' bopt_circy(x, period, parameter= "seasonal mean", method= "CEMBB", details=TRUE)
##

bopt_circy <- function(x,period,plot=FALSE, parameter = c("mean",
                                                         "seasonal mean"),method = c("EMBB", "CEMBB","GSBB", "CGSBB"),
                       plot_range=NULL, truncation = c("flat-top", "average"),
                       levels=NULL, equal_means=NULL, details=FALSE, PLT) {
  # Former argument names (deprecated) are still accepted
  if (!missing(PLT)) { .boodd_deprecated_arg("PLT", "plot"); plot <- PLT }
  PLT <- plot
  parameter <- match.arg(parameter)
  method <- match.arg(method)
  truncation <- match.arg(truncation)
  # Check the arguments
  .boodd_check_data(x)
  .boodd_check_count(period,"period")
  if (is.matrix(x) && ncol(x) != 1L) {
    stop("'x' must be a vector (or a matrix with one column)")
  }
  x <- as.vector(x)
  if (anyNA(x)) {
    stop("'x' must not contain missing values")
  }
  period <- as.integer(period)
  n <- length(x)
  if (period < 1 || n < 4*period) {
    stop("the series must contain at least 4 periods")
  }
  if (is.null(plot_range)){
    plot_range=2*period
  }

  if (parameter == "mean") {
    res <- bopt_circy_mean(x,period,PLT,method, plot_range, truncation,
                           levels, equal_means)
  } else {
    res <- bopt_circy_seasonal_mean(x,period,PLT, method, plot_range,
                                    truncation, levels)
  }
  if (details) {
    return(res)
  }
  return(res$b)
}


# Series centered by its seasonal means
.bopt_center <- function(x, period) {
  x - seasonal_mean(x, period)[(seq_along(x) - 1) %% period + 1]
}

# greatest common divisor of two positive integers (Euclid)
.bopt_gcd <- function(a, b) {
  while (b != 0) {
    t <- b
    b <- a %% b
    a <- t
  }
  a
}

# Default truncation levels (lags) for truncation = "average"
.bopt_levels <- function(n, period, levels=NULL) {
  if (is.null(levels)) {
    # + 1e-8: floor(1000^(1/3)) is 9 in floating point, not 10
    levels <- c(floor(n^(1/4) + 1e-8), floor(n^(1/3) + 1e-8)) + 2*period
  }
  levels <- as.integer(round(levels))
  if (length(levels) != 2 || any(levels < 1) || levels[1] > levels[2]) {
    stop("argument 'levels' must be a vector of two increasing positive integers")
  }
  # the seasonal autocovariances are needed up to the lag levels[2]
  pmin(levels, n - 2*period)
}

# Data-driven bandwidth of Politis and White (2004) (same rule as in b_star):
# rho = autocorrelations at the lags 1,...,mmax, n = number of observations
# they are built on. Returns M = 2*mhat (at most mmax).
.bopt_bandwidth <- function(rho, n) {
  mmax <- length(rho)
  Kn <- min(max(5, ceiling(log10(n))), mmax)
  crit <- qnorm(0.975)*sqrt(log10(n)/n)
  insignificant <- abs(rho) < crit
  cinsignificant <- c(0L, cumsum(insignificant))
  num.insignificant <- cinsignificant[(Kn+1):(mmax+1)] -
    cinsignificant[1:(mmax-Kn+1)]
  if (any(num.insignificant == Kn)) {
    mhat <- which(num.insignificant == Kn)[1]
  } else if (any(!insignificant)) {
    mhat <- max(which(!insignificant))
  } else {
    mhat <- 1
  }
  min(2*mhat, mmax)
}

# Long-run variance gamma(0) + 2 sum_{k=1}^M w_k gamma(k) from the autocovariances
# g = (gamma(0),...,gamma(M)) and the flat-top weights w. The flat-top window is
# not positive, so that the result may be negative in small samples: in that
# case the Bartlett weights 1 - k/(M+1), which give a positive value, are used.
.bopt_s2 <- function(g, w) {
  M <- length(g) - 1
  s2 <- 2*sum(w*g) - g[1]
  if (s2 <= 0) {
    s2 <- 2*sum((1 - (0:M)/(M+1))*g) - g[1]
  }
  s2
}

# Largest lag (in number of observations of the series used) for the
# data-driven bandwidth: same default as in b_star
.bopt_mmax <- function(n) {
  Kn <- max(5, ceiling(log10(n)))
  max(2, min(ceiling(sqrt(n)) + Kn, n %/% 2 - 1))
}

# Overall mean: estimates of G = sum_k |k| Bbar(k) and D = (4/3) sigma_as^4,
# sigma_as^2 = sum_k Bbar(k), from the matrix B of the seasonal
# autocovariances B(s,k), k = 0,...,nrow(B)-1 (row k+1, column s).
.bopt_const_mean <- function(B, n, truncation="flat-top", levels=NULL) {
  period <- ncol(B)
  kmax <- nrow(B) - 1
  k <- 0:kmax
  # season-averaged autocovariance Bbar(k) = (1/d) sum_s B(s,k)
  Bbar <- unname(rowMeans(B))

  if (truncation == "flat-top") {
    # Under independence the variance of Bbar(k) is close to
    # (1/n) (1/d) sum_s B(s,0) B(s+k,0), hence the normalization.
    v0 <- B[1, ]
    scal <- vapply(1:kmax, function(h) {
      mean(v0 * v0[((1:period) + h - 1) %% period + 1])
    }, numeric(1))
    rho <- Bbar[-1]/sqrt(scal)
    M <- .bopt_bandwidth(rho, n)
    w <- lam((0:M)/M)
    G <- 2*sum(w*(0:M)*Bbar[1:(M+1)])
    s2 <- .bopt_s2(Bbar[1:(M+1)], w)
    D <- 4/3*s2^2
    bmin <- M
  } else {
    lags <- levels[1]:levels[2]
    # G(K) = 2 sum_{k=1}^K k Bbar(k),  sigma_as^2(K) = Bbar(0) + 2 sum_{k=1}^K Bbar(k)
    Gk <- 2*cumsum(k*Bbar)
    s2k <- 2*cumsum(Bbar) - Bbar[1]
    G <- mean(Gk[lags+1])
    s2 <- mean(s2k[lags+1])
    D <- mean(4/3*s2k[lags+1]^2)
    M <- levels
    bmin <- 1
  }
  list(G = G, D = D, sigma2 = s2, M = M, bmin = bmin)
}

# Seasonal means: estimates of G_s = d sum_k |k| B(s,kd) and
# D_s = (4/3) sigma_{s,as}^4, sigma_{s,as}^2 = sum_k B(s,kd), s = 1,...,d,
# from the matrix B of the seasonal autocovariances B(s,k), k = 0,...,nrow(B)-1.
.bopt_const_seasonal <- function(B, n, truncation="flat-top", levels=NULL) {
  period <- ncol(B)
  kmax <- nrow(B) - 1
  J <- kmax %/% period
  # C(j,s) = B(s,jd), j = 0,...,J: autocovariances of the subseries of the season s
  C <- unname(B[period*(0:J)+1, , drop = FALSE])
  v <- n %/% period # number of observations from each season

  Gs <- numeric(period)
  S2 <- numeric(period)
  Ds <- numeric(period)
  if (truncation == "flat-top") {
    M <- numeric(period)
    for (s in 1:period) {
      rho <- C[-1, s]/C[1, s]
      M[s] <- .bopt_bandwidth(rho, v)
      w <- lam((0:M[s])/M[s])
      Gs[s] <- 2*period*sum(w*(0:M[s])*C[1:(M[s]+1), s])
      S2[s] <- .bopt_s2(C[1:(M[s]+1), s], w)
      Ds[s] <- 4/3*S2[s]^2
    }
    bmin <- period*mean(M)
  } else {
    # level K <-> j = number of multiples of d not larger than K
    idx <- (levels[1]:levels[2]) %/% period
    for (s in 1:period) {
      Gj <- 2*period*cumsum((0:J)*C[, s])
      s2j <- 2*cumsum(C[, s]) - C[1, s]
      Gs[s] <- mean(Gj[idx+1])
      S2[s] <- mean(s2j[idx+1])
      Ds[s] <- mean(4/3*s2j[idx+1]^2)
    }
    M <- levels
    bmin <- 1
  }
  list(G = Gs, D = Ds, sigma2 = S2, M = M, bmin = bmin)
}

# Test of the equality of the seasonal means (one-way analysis of variance).
# Returns TRUE if the hypothesis of equal seasonal means is not rejected.
.bopt_equal_means <- function(x, period, alpha = 0.05) {
  season <- factor((seq_along(x) - 1) %% period + 1)
  if (nlevels(season) < 2) return(TRUE)
  p <- tryCatch(stats::oneway.test(x ~ season, var.equal = TRUE)$p.value,
                error = function(e) NA_real_)
  isTRUE(p > alpha)
}

# Admissible integer closest to bhat (ties are broken upwards):
#   rule = "any"     : any block length b >= bmin
#   rule = "coprime" : gcd(b,d) = 1 (GSBB/CGSBB, overall mean)
#   rule = "multiple": b a multiple of d (EMBB/CEMBB, overall mean, unequal seasonal means)
.bopt_pick <- function(bhat, period, rule = "any", bmin = 1) {
  bhat <- max(bhat, bmin)
  # the admissible integer is never smaller than the lower bound bmin
  # (the nearest admissible integer could be smaller, e.g. d = 8, bhat = 10: 8)
  lo <- max(1, ceiling(bmin - 1e-8))
  if (rule == "any") {
    return(max(lo, floor(bhat + 0.5)))
  }
  if (rule == "multiple") {
    b <- period*max(1, floor(bhat/period + 0.5))
    if (b < lo) b <- period*ceiling(lo/period)
    return(b)
  }
  cand <- seq_len(ceiling(bhat) + period)
  cand <- cand[cand >= lo]
  cand <- cand[vapply(cand, .bopt_gcd, numeric(1), b = period) == 1]
  dist <- abs(cand - bhat)
  cand[max(which(dist == min(dist)))]
}

# bhat = (2 G2 / D)^(1/3) n^(1/3), kept between bmin and Bmax (Bmax as in b_star).
# For truncation = "flat-top", bmin is the bandwidth of the lag window: the
# blocks are not allowed to be shorter than the range of lags used to estimate
# the constants (this protects against the cases in which the estimate of G is
# close to zero by chance).
.bopt_bhat <- function(G2, D, n, bmin = 1) {
  Bmax <- ceiling(min(3*sqrt(n), n/3))
  bhat <- (2*G2/D)^(1/3)*n^(1/3)
  if (!is.finite(bhat)) bhat <- Bmax
  min(max(bhat, bmin, 1), Bmax)
}

# Plot of the estimated MSE(b) = b/n D + G2/b^2 for the admissible block lengths;
# the optimal block length is the red point. The block lengths smaller than the
# lower bound 'lower' (the bandwidth M of the flat-top lag window, or the period
# for the EMBB/CEMBB and the seasonal means), which cannot be selected, are
# shown in grey, and the lower bound is marked by a dashed vertical line.
.bopt_plot <- function(MSE, nopt, period, plot_range, rule, lower = 1) {
  top <- max(plot_range, nopt + period)
  if (rule == "multiple") {
    domain <- seq(period, top, by = period)
  } else {
    domain <- 2:top
    if (rule == "coprime") {
      domain <- domain[vapply(domain, .bopt_gcd, numeric(1), b = period) == 1]
    }
  }
  y_min <- MSE(nopt)
  ok <- domain >= lower - 1e-8
  plot(domain, MSE(domain), xlab = "b", ylab = "MSE",
       col = ifelse(ok, "black", "grey60"))
  if (any(!ok)) abline(v = lower, lty = 2, col = "grey40")
  points(nopt, y_min, pch = 16, col = "red")
  mtext(paste0("b = ", nopt, ", estimated MSE = ", signif(y_min, 4)),
        side = 3, line = if (any(!ok)) 1.2 else 0.5, col = "blue", cex = 0.9)
  if (any(!ok)) mtext(paste0("(admissible b >= ", signif(lower, 3), ")"),
                      side = 3, line = 0.2, col = "grey40", cex = 0.8)
}

bopt_circy_mean <- function(x,period,PLT=FALSE, method,plot_range,
                            truncation="flat-top", levels=NULL, equal_means=NULL) {

  n <- length(x) #length of the time series

  # largest lag of the seasonal ACF needed
  if (truncation == "average") {
    levels <- .bopt_levels(n, period, levels)
    kmax <- levels[2]
  } else {
    kmax <- .bopt_mmax(n)
  }
  # seasonal ACF B(s,k), k = 0,...,kmax (row k+1, column s), computed on
  # the series centered by its seasonal means (seasonal_acf() is now
  # shift-invariant, so centering first gives the same result; kept for clarity)
  B <- .boodd_seasonalACF_default_native(.bopt_center(x, period), 0:kmax, period)

  # G = sum_k |k| Bbar(k) and D = (4/3) sigma_as^4 (no factor d^2)
  cst <- .bopt_const_mean(B, n, truncation, levels)
  G <- cst$G
  D <- cst$D
  bhat <- .bopt_bhat(G^2, D, n, cst$bmin)

  # closest admissible block length
  if ((method == "GSBB") | (method == "CGSBB")){ # gcd(b,d) = 1
    rule <- "coprime"
  }
  else { # EMBB and CEMBB: d | b unless the seasonal means are all equal
    if (is.null(equal_means)) {
      equal_means <- .bopt_equal_means(x, period)
    }
    rule <- ifelse(isTRUE(equal_means), "any", "multiple")
  }
  nopt <- as.integer(.bopt_pick(bhat, period, rule, cst$bmin))

  # estimated MSE of the bootstrap variance estimator
  MSE <- function(b,t=n,D1=D,G1=G){
    MSeval=b/t*D1+G1^2/b^2
    MSeval
  }

  if (PLT) {
    .bopt_plot(MSE, nopt, period, plot_range, rule, lower = cst$bmin)
  }
  list(b = nopt, bhat = bhat, G = G, D = D, sigma2 = cst$sigma2, M = cst$M,
       bmin = cst$bmin, rule = rule)
}

bopt_circy_seasonal_mean <- function(x,period,PLT=FALSE, method,
                                     plot_range, truncation="flat-top",
                                     levels=NULL) {

  n <- length(x) #length of the time series

  # largest lag of the seasonal ACF needed
  if (truncation == "average") {
    levels <- .bopt_levels(n, period, levels)
    kmax <- levels[2]
  } else {
    kmax <- period*.bopt_mmax(n %/% period)
  }
  # seasonal ACF B(s,k), k = 0,...,kmax (row k+1, column s), computed on
  # the series centered by its seasonal means
  B <- .boodd_seasonalACF_default_native(.bopt_center(x, period), 0:kmax, period)

  # G_s = d sum_k |k| B(s,kd) and D_s = (4/3) sigma_{s,as}^4, s = 1,...,d
  cst <- .bopt_const_seasonal(B, n, truncation, levels)
  GsSQ <- sum(cst$G^2)
  DsSQ <- sum(cst$D)
  bhat <- .bopt_bhat(GsSQ, DsSQ, n, cst$bmin)

  # no restriction on b for the seasonal means (b >= d for the EMBB/CEMBB)
  bmin <- ifelse((method == "EMBB") | (method == "CEMBB"), period, 1)
  nopt <- as.integer(.bopt_pick(bhat, period, "any", bmin))

  # estimated MSE: sum over the seasons of b/n D_s + G_s^2/b^2
  MSE <- function(b,t=n,D1=DsSQ,G1=GsSQ){
    MSeval=b/t*D1+G1/b^2
    MSeval
  }

  if (PLT) {
    .bopt_plot(MSE, nopt, period, plot_range, "any",
               lower = max(cst$bmin, bmin))
  }
  list(b = nopt, bhat = bhat, G = cst$G, D = cst$D, sigma2 = cst$sigma2,
       M = cst$M, bmin = max(cst$bmin, bmin),
       rule = ifelse(bmin > 1, "b >= period", "any"))
}
