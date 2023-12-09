# ------------------------------------------------------------------------
#
# "confint.boodd <- function(object,alpha,method,recenter,...)" --
#
# Calculate a confidence interval for an object of class 'boodd' returned by
# the boots/bootsemi/blockboot/regenboot/etc functions.
#
# ------------------------------------------------------------------------
##
#' @aliases confint.boodd
#' @title Summary for objects of class boodd
#' @description The bootstrap functions return an object of class \code{boodd}
#' containing the generated data. The generic function \code{summary} may be
#' applied to these objects.
#' @param object an object of class \code{boodd}.
#' @param alpha error level for confidence interval.
#' @param method method used to build the confidence interval. The default is 
#' \emph{perc}.
#' @param recenter (logical) if TRUE, indicates whether to center the intervals 
#' on the mean value of the bootstrap samples (only for \emph{tboot} or 
#' \emph{tsymboot} methods).
#' @param ... optional additional arguments.
#' @details The function \code{confint.boodd} provides a confidence interval. Several
#' methods are available (see \cite{EfronTibshirani1993}):
#'  \itemize{
#'    \item \emph{perc}: percentile
#'    \item \emph{bperc}: basic percentile
#'    \item \emph{aboot}: asymptotic bootstrap
#'    \item \emph{tboot}: bootstrap-t
#'    \item \emph{tsymboot}: symmetric bootstrap-t
#'    \item \emph{all}: all the previous methods
#'  }
#'  The \emph{tboot} and \emph{tsymboot} methods require the function 
#' \code{func} to which the bootstrap method is applied to return an 
#' even number of values corresponding to estimates of the parameters 
#' and estimates of their variances.
#' 
#' The \emph{recenter} argument is used only by the \emph{tboot} and
#' \emph{tsymboot} methods and is \emph{TRUE} by default (unless the
#' object was obtained by \emph{Circular Block Bootstrap}, in which case
#' it is \emph{FALSE} by default).
#' @return If the \code{method} argument is not "all", the function
#' \code{confint.boodd} returns a two-column matrix representing the lower and
#' upper bounds of the interval. Each row of the matrix corresponds to the
#' variable to which the interval applies. The default value of the
#' \code{method} argument is "perc". If the \code{method} argument is "all",
#' the function \code{confint.boodd} returns a list with the confidence
#' intervals for all supported methods.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B., Tibshirani, R. (1993). \emph{An Introduction to the
#'  Bootstrap}, Chapman and Hall.
#' @seealso \code{\link{plot.boodd}},\code{\link{summary.boodd}}.
#' @keywords bootstrap
#' @export
#' @examples 
#' B <- 299
#' x <- round(rnorm(15),3)
#' boo1 <- boots(x,mean,B)
#' confint(boo1)
#' confint(boo1,method="bperc")
#' 
#' # bootstrap of several statistics 
#' mv <- function(data) {c(mean(data),var(data))} # compute both mean and variance
#' boo2 <- boots(x,mv,B)
#' # Compute both percentile and t-percentile confidence intervals when variance is bootstrapped
#' confint(boo2,method="all")

confint.boodd <- function(object,alpha=0.05,method=c("perc","bperc","aboot","tboot","tsymboot","all"),recenter,...) {
  if (missing(method)) {
    method <- c("perc")
  }
  method <- match.arg(method)
  kind <- attr(object,"kind")
  if (missing(recenter)) {
    if (kind[1] == "block") {
      recenter <- TRUE
    } else {
      recenter <- FALSE
    }
  } 
  
  s <- object$s
  if (!is.matrix(s)) {
    s <- matrix(s,ncol=1)
  }
  nc <- ncol(s)
  B <- nrow(s)
  if (recenter) {TT<-colMeans(s)}
  else {TT <- object$Tn}
  wantAll <- (method == "all")
  if (wantAll) {
    methods <- c("perc","bperc","aboot","tboot","tsymboot")
    L <- list()
  } else {
    methods <- method
  }
  
  for (meth in methods) {
    if ((meth == "tboot") || (meth == "tsymboot")) {
      if ((nc %% 2) != 0) {
        msg <- paste("The",meth,"method expects an even number of columns.")
        if (wantAll) {
          warning(msg)
          res <- matrix(nrow=1,ncol=2)
        } else {
          stop(msg)
        }
      } else {
        k <- nc/2
        res <- matrix(nrow=k,ncol=2)
        for (i in 1:k) {
          b <- s[,i]
          V <- s[,i+k]
          if (meth == "tboot") {
            t <- sort((b-TT[i])/sqrt(V))
            q1 <- valueForPos(t,(B+1)*alpha/2)
            q2 <- valueForPos(t,(B+1)*(1-alpha/2))
            res[i,] <- TT[i]-c(q2,q1)*sqrt(TT[i+k])
          } else {
            # Symmetric interval using the absolute values
            t <- sort(abs(b-TT[i])/sqrt(V))
            q <- valueForPos(t,(B+1)*(1-alpha/2))
            r <- q*sqrt(TT[i+k])
            res[i,] <- TT[i]+c(-r,r)
          }
        }
        rownames(res) <- colnames(s[,1:k])
      }
    } else {
      res <- matrix(nrow=nc,ncol=2)
      for (i in 1:nc) {
        if (meth == "bperc") {
          S <- sort(s[,i])
          lo <- valueForPos(S,(B+1)*alpha/2)
          up <- valueForPos(S,(B+1)*(1-alpha/2))
          res[i,] <- c(lo,up)
        } else if (meth == "perc") {
          S <- sort(s[,i])
          lo <- valueForPos(S,(B+1)*alpha/2)
          up <- valueForPos(S,(B+1)*(1-alpha/2))
          res[i,] <- c(2*TT[i]-up,2*TT[i]-lo)
        } else if (meth == "aboot") {
          sdboot <- sd(s[,i])
          u <- qnorm(1-alpha/2)
          res[i,] <- TT[i]+u*sdboot*c(-1,1)
        }
      }
    }
    colnames(res) <- c("lwr","upr")
    if (wantAll) {
      L[[meth]] <- res
    }
  }
  
  if (wantAll) {
    return(L)
  } else {
    return(res)
  }
}
