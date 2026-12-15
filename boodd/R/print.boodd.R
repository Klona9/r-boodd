##
# ------------------------------------------------------------------------
#
# "print.boodd <- function(x,digits,...)" --
#
# Print a short description of an object of class 'boodd' returned by
# the boots/bootsemi/blockboot/regenboot/etc functions.
#
# ------------------------------------------------------------------------
##
#' @aliases print.boodd
#' @title Print Objects of Class boodd
#' @description The bootstrap functions return an object of class \code{boodd}
#' containing the generated data. The \code{print} method displays a short
#' description of such an object instead of the complete list of replicates.
#' @param x An object of class \code{boodd}.
#' @param digits The number of significant digits to print.
#' @param ... Additional arguments passed to \code{\link{print.default}}.
#' @details The function \code{print.boodd} displays the kind of bootstrap
#' (the \code{kind} attribute), the number of replications and, for each
#' component of the statistic, its value on the original data, the bootstrap
#' estimate of the bias (mean of the replicates minus the original value) and
#' the bootstrap standard error (standard deviation of the replicates). 
#' 
#' For subsampling results, the replicates are computed on samples smaller than 
#' the original one, so the mean and the standard deviation of the replicates 
#' are displayed instead of the bias and the standard error. 
#' 
#' The replicates themselves are available in the component \code{s} of the object.
#' @return The object \code{x}, invisibly.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' @seealso \code{\link{summary.boodd}}, \code{\link{confint.boodd}}, 
#' \code{\link{plot.boodd}}, \code{\link{class.boodd}}.
#' @keywords Bootstrap
#' @export
#' @examples 
#' set.seed(1)
#' x <- arima.sim(list(ar=0.5),200)
#' boo1 <- blockboot(x,mean,B=299,length.block=10,method="circular")
#' boo1
#' 
#' # bootstrap of several statistics 
#' mv <- function(data) {c(mean=mean(data),var=var(data))}
#' boo2 <- boots(x,mv,B=299)
#' print(boo2,digits=3)
##
print.boodd <- function(x,digits=max(3L,getOption("digits")-3L),...) {
  kind <- attr(x,"kind")
  sub <- isTRUE(attr(x,"subsampling")) || any(grepl("subsampling",kind,fixed=TRUE))
  s <- x$s
  Tn <- x$Tn
  cat("\nObject of class 'boodd'\n\n")
  if (!is.null(kind)) cat("Kind:         ",paste(kind,collapse=", "),"\n",sep="")
  if (sub) cat("Subsampling:  yes\n")
  if (!is.numeric(s) || length(dim(s)) > 2) {
    # Unusual content: only describe it
    cat("Components:   ",paste(names(x),collapse=", "),"\n\n",sep="")
    return(invisible(x))
  }
  if (!is.matrix(s)) s <- matrix(s,ncol=1)
  B <- nrow(s)
  len <- ncol(s)
  cat("Replications: ",B,"\n\n",sep="")
  m <- colMeans(s,na.rm=TRUE)
  sdv <- if (B > 1) apply(s,2,stats::sd,na.rm=TRUE) else rep(NA_real_,len)
  hasTn <- is.numeric(Tn) && length(Tn) == len
  if (hasTn && !sub) {
    tab <- cbind(original=as.vector(Tn),bias=m-as.vector(Tn),"std. error"=sdv)
  } else if (hasTn) {
    tab <- cbind(original=as.vector(Tn),mean=m,"std. dev."=sdv)
  } else {
    tab <- cbind(mean=m,"std. dev."=sdv)
  }
  nms <- colnames(s)
  if (is.null(nms) && hasTn) nms <- names(Tn)
  if (is.null(nms) || length(nms) != len) nms <- paste0("t",seq_len(len))
  rownames(tab) <- nms
  cat(if (sub) "Subsampling statistics:\n" else "Bootstrap statistics:\n")
  maxr <- 20L
  print(tab[seq_len(min(len,maxr)),,drop=FALSE],digits=digits,...)
  if (len > maxr) cat("... (",len-maxr," more components not shown)\n",sep="")
  nna <- sum(!stats::complete.cases(s))
  if (nna > 0) cat("\n",nna," replication(s) with missing values\n",sep="")
  cat("\nReplicates are in component $s; see also summary(), plot() and confint().\n\n")
  invisible(x)
}
