# ------------------------------------------------------------------------
# 
# "smallEnsemble(x,s=median(x),eps,delta)" --
# 
# Build manually an object of class 'smallEnsemble'. See also the function
# findBestEpsilon which also computes the same kind of objects.
# 
# ------------------------------------------------------------------------
##
#' @aliases smallEnsemble
#' @title Class 'smallEnsemble'
#' @description Manually buid an object of the class 'smallEnasamble'.
#' @param s midle of small set.
#' @param eps value of the spsilon, width of small set.
#' @param delta the parameter of small set.
#' @param trans thes transition kernel.
#' @details more details...
#' @return the object of class \code{smallEnsemble}.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{regenboot}}
#' @keywords regenerative,bootstrap,Markov chains
#' @export
##
smallEnsemble <- function(s,eps,delta,trans) {
  res <- list(s=s,epsilon=eps,delta=delta,trans=trans)
  class(res) <- "smallEnsemble"
  return(res)
}