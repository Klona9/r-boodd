##
# ------------------------------------------------------------------------
#
# "plot.boodd <- function(x,...)" --
#
# Plot an object of class 'boodd' returned by the
# boots/bootsemi/blockboot/regenboot/etc functions.
# See R-3.2.2/src/library/stats/R/plot.lm.R
#
# ------------------------------------------------------------------------
##
#' @aliases plot.boodd
#' @title Plot objects of class boodd
#' @description The bootstrap functions return an object of class \code{boodd}
#' containing the generated data. The generic function \code{plot} may be applied
#' to these objects.
#' @param x an object of class \code{boodd}.
#' @param with.density (logical) TRUE if estimated density of the bootstrap 
#' distribution is plotted.
#' @param which which columns of the data to plot.
#' @param byrow (logical) TRUE if display the matrix of histograms by row.
#' @param ... optional additional arguments for the \code{func} function.
#' @details The function \code{plot.boodd} plots a histogram (or a matrix of
#' histograms) of the output data with an estimation of the bootstrap density if
#' the \code{with.density} argument is set to \code{TRUE}. If the generated
#' data have more than 1 column, the function displays a matrix of histograms.
#' The \code{which} argument lets you specify which columns of the
#' \code{boodd} object should be plotted. The \code{plot.boodd} function
#' cannot display more than 6 columns. The \code{byrow} argument indicates if
#' the matrix is organized by rows or by columns. The \code{main} and
#' \code{xlab} additional parameters may be vectors in order to specify different
#'  strings for each histogram.
#' @return The function \code{plot.boodd} returns an invisible list containing
#' the output of the \code{\link{hist}} function. In the case of multiple
#' histograms, it is a list of lists.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B., Tibshirani, R. (1993). \emph{An Introduction to the
#'  Bootstrap}, Chapman and Hall.
#' @seealso \code{\link{confint.boodd}},\code{\link{summary.boodd}}.
#' @keywords bootstrap
#' @export
#' @examples 
#' B <- 299
#' x <- round(rnorm(15),3)
#' boo1 <- boots(x,mean,B)
#' plot(boo1)
#' confint(boo1)
#' confint(boo1,method="bperc")
#' 
#' # bootstrap of several statistics 
#' mv <- function(data) {c(mean(data),var(data))} # compute both mean and variance
#' boo2 <- boots(x,mv,B)
#' # Compute both percentile and t-percentile confidence intervals when variance is bootstrapped
#' confint(boo2,method="all")
##

plot.boodd <- function(x,with.density=TRUE,which,byrow=FALSE,...) {
  iargs <- list(...)
  s <- x$s
  if (!is.matrix(x$s)) {
    s <- matrix(x$s,ncol=1)
    colnames(s) <- deparse(substitute(x))
  }
  nc <- ncol(s)
  if (missing(which)) {
    which <- 1:nc
  }
  if (length(which) > 6) {
    which <- which[1:6]
    warning("can't display more than 6 columns.")
  }
  len <- length(which)
  if (len > 1) {
    vals <- 1:len
    if ((len %% 2) == 1) {vals <- append(vals,len+1)}
    layout(matrix(vals,nrow=2,byrow=byrow))
  }
  res <- list()
  names <- colnames(s)
  for (i in 1:len) {
    oargs <- iargs
    ci <- which[i]
    if (ci > nc) {
      stop("column index out of bounds")
    }
    X <- s[,ci]
    oargs$x <- X
    oargs$prob <- TRUE
    cname <- names[ci]
    if (is.null(cname) || cname == "") {
      cname <- paste("column",ci)
    }
    if (length(iargs) == 0 || is.null(iargs$main) || is.na(iargs$main[i])) {
      oargs$main <- paste("Histogram of",cname)
    } else {
      oargs$main <- iargs$main[i]
    }
    if (length(iargs) != 0 && !is.null(iargs$xlab) && !is.na(iargs$xlab[i])) {
      oargs$xlab <- iargs$xlab[i]
    } else if (!is.null(cname)) {
      oargs$xlab <- cname
    } else {
      oargs$xlab <- paste("x",i,sep="")
    }
    
    if (with.density) {
      H <- hist(X,plot=FALSE)
      D <- density(X)
      yl <- c(0,max(max(H$density),max(D$y)))
      oargs$ylim <- yl
      H <- do.call(hist,oargs)
      lines(density(X))
    } else {
      H <- do.call(hist,oargs)
    }
    res[[i]] <- H
  }
  if (len == 1) {res <- res[[1]]}
  layout(1)
  invisible(res)
}

