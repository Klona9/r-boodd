##
# ------------------------------------------------------------------------
#
# "summary.boodd <- function(object,...)" --
#
# Print a summary of an object of class 'boodd' returned by
# the boots/bootsemi/blockboot/regenboot/etc functions.
#
# ------------------------------------------------------------------------
##
#' Summary for Objects of Class boodd
#' 
#' The bootstrap functions return an object of class \code{boodd} containing
#' the generated data. The generic function \code{summary} may be applied to
#' these objects.
#' 
#' The function \code{summary.boodd} computes, for each component of the
#' statistic, the bootstrap estimates of the bias, variance and standard error,
#' together with quantiles of the bootstrap distribution. The bias is the mean
#' of the replicates minus the value of the statistic on the original data. For
#' subsampling, where the replicates are computed on smaller samples, the bias
#' is not reported. The method \code{print.summary.boodd} prints this table.
#' 
#' @aliases summary.boodd print.summary.boodd
#' @param object An object of class \code{boodd}.
#' @param probs Probabilities of the quantiles of the bootstrap distribution to
#' report (default 2.5\%, 50\% and 97.5\%). They are computed with
#' \code{quantile(type = 6)}, i.e. at the position \eqn{(B+1)p} of the sorted
#' replicates, as in \code{\link{confint.boodd}}: the 2.5\% and 97.5\% quantiles
#' are the bounds of the 95\% percentile interval.
#' @param x An object of class \code{summary.boodd}.
#' @param digits The number of significant digits to print.
#' @param ... Additional arguments affecting the summary produced (passed to
#' \code{print} in \code{print.summary.boodd}).
#' @return The function \code{summary.boodd} returns an object of class
#' \code{summary.boodd}, a list with components: \item{kind}{the kind of
#' bootstrap (attribute \code{kind} of \code{object});} \item{B}{the number of
#' replications;} \item{subsampling}{logical, \code{TRUE} for subsampling
#' objects;} \item{table}{a matrix with one row per component of the statistic
#' and columns: \code{original} (the statistic computed on the original data),
#' \code{mean} (the mean of the bootstrap replicates), \code{bias} (mean minus
#' original; not given for subsampling), \code{variance}, \code{std. error}
#' (\code{std. dev.} for subsampling) and the quantiles given by \code{probs};}
#' \item{n.missing}{the number of replications with missing values.} If the
#' replicates are not numeric, the result of \code{summary.default} is returned
#' instead.
#' @seealso \code{\link{confint.boodd}}, \code{\link{boots}},
#' \code{\link{class.boodd}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Efron, B., Tibshirani, R. (1993). \emph{An Introduction to the Bootstrap},
#' Chapman and Hall.
#' @keywords Bootstrap
#' @examples
#' 
#' B <- 299
#' x <- round(rnorm(15),3)
#' boo1 <- blockboot(x,mean,B, method="circular")
#' summary(boo1)
#' 
#' 
#' # bootstrap of several statistics 
#' mv <- function(data) {c(mean(data),var(data))} # compute both mean and variance
#' boo2 <- boots(x,mv,B)
#' summary(boo2)
#' 
#' 
#' @export
##
summary.boodd <- function(object,probs=c(0.025,0.5,0.975),...) {
  kind <- attr(object,"kind")
  sub <- isTRUE(attr(object,"subsampling")) || any(grepl("subsampling",kind,fixed=TRUE))
  s <- object$s
  if (!is.numeric(s) || length(dim(s)) > 2) {
    # Unusual content (e.g. non-numeric replicates): describe the values only
    message("kind = ",paste(kind,collapse=" "))
    return(summary.default(s,...))
  }
  if (!is.matrix(s)) s <- matrix(s,ncol=1)
  len <- ncol(s)
  Tn <- object$Tn
  hasTn <- is.numeric(Tn) && length(Tn) == len
  m <- colMeans(s,na.rm=TRUE)
  v <- if (nrow(s) > 1) apply(s,2,stats::var,na.rm=TRUE) else rep(NA_real_,len)
  # type = 6: the quantile of order p is taken at position (B+1)p of the
  # sorted replicates, as in confint.boodd, so that the 2.5% and 97.5%
  # quantiles are the bounds of the 95% percentile interval
  q <- t(apply(s,2,stats::quantile,probs=probs,na.rm=TRUE,names=FALSE,type=6))
  if (length(probs) == 1) q <- t(q)
  colnames(q) <- paste0(formatC(100*probs,format="fg",width=1),"%")
  tab <- cbind(original=if (hasTn) as.vector(Tn) else NA_real_,mean=m)
  if (!sub) tab <- cbind(tab,bias=if (hasTn) m-as.vector(Tn) else NA_real_)
  tab <- cbind(tab,variance=v,"std. error"=sqrt(v),q)
  if (sub) colnames(tab)[colnames(tab) == "std. error"] <- "std. dev."
  if (!hasTn) tab <- tab[,colnames(tab) != "original",drop=FALSE]
  nms <- colnames(s)
  if (is.null(nms) && hasTn) nms <- names(Tn)
  if (is.null(nms) || length(nms) != len) nms <- paste0("t",seq_len(len))
  rownames(tab) <- nms
  res <- list(kind=kind,B=nrow(s),subsampling=sub,table=tab,
              n.missing=sum(!stats::complete.cases(s)))
  class(res) <- "summary.boodd"
  res
}

#' @rdname summary.boodd
#' @export
print.summary.boodd <- function(x,digits=max(3L,getOption("digits")-3L),...) {
  cat("\nSummary of a 'boodd' object\n\n")
  if (!is.null(x$kind)) cat("Kind:         ",paste(x$kind,collapse=", "),"\n",sep="")
  cat("Replications: ",x$B,"\n",sep="")
  if (x$subsampling) cat("Subsampling:  yes (no bias is computed)\n")
  if (x$n.missing > 0) cat("Missing:      ",x$n.missing," replication(s) with missing values\n",sep="")
  cat("\n")
  print(x$table,digits=digits,...)
  cat("\n")
  invisible(x)
}
