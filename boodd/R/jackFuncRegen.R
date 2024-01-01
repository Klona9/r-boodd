

# ------------------------------------------------------------------------
# 
# "jackFuncRegen(func,atom,small,...)
# 
# A function which return a function computing func and the regeneration 
# based jackknife estimator of the variance of func 
# ------------------------------------------------------------------------
##
#' @aliases jackFuncRegen
#' @title Jackknife Estimation Function for Regenerative Data
#' @description Creates a function that calculates both a specified statistic 
#' and its jackknife variance estimator based on regeneration for regenerative 
#' data.
#' @param func A function for which the statistic and the jackknife variance 
#'        are to be calculated.
#' @param atom Atom used to segment finite state Markov chains in the 
#' regeneration method.
#' @param small An optional object of class \code{smallEnsemble}, typically used with 
#'        \code{regenboot} for efficient regeneration-based resampling.
#' @param ... Optional additional arguments for the \code{func} function.
#' @details The function \code{jackFuncRegen} is designed for use with regenerative data, 
#' such as finite state Markov chains. It employs regeneration-based methods 
#' to estimate the jackknife variance of a given statistic. This function is 
#' particularly useful in conjunction with functions like \code{regenboot} and 
#' provides an alternative to block-based methods like \code{jackFuncBlock}.
#' @return A function object that, when applied to a single vector argument, 
#'         computes the specified statistic and its jackknife variance based 
#'         on regeneration.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' Efron, B. (1979). Bootstrap methods: an other look at the jackknife,
#' \emph{Ann. Statist.}, 7, 1-26.
#'
#' Gray, H., Schucany, W. and Watkins, T. (1972). 
#' \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series,.
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords Jackknife
#' @export
#' @examples
#' #x=genMM1(100,0.2,.2)
#' #func <- function(x) {sum(abs(x))}
#' #    jfb <- jackFuncRegen(func, atom=0)
#' #     boo <- boots(x,jfb,99)
##

jackFuncRegen <- function(func,atom=atom,small=NULL,...) {
  jfb <- function(X) {
    if (is.null(small)) {
      jv <- jackVarRegen.atom(X,func,atom,...)}
    else  
      jv <- jackVarRegen.smallEnsemble(X,func,small,...)
    # diag() expects a matrix
    if (!is.matrix(jv)) {jv <- as.matrix(jv)}
    return(c(func(X,...),diag(jv)))
  }
  return(jfb)
}
