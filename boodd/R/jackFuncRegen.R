

# ------------------------------------------------------------------------
# 
# "jackFuncRegen(func,atom,small,...)
# 
# A function which return a function computing func and the regeneration 
# based jackknife estimator of the variance of func 
# ------------------------------------------------------------------------
##
#' @aliases jackFuncRegen
#' @title Jackknife Function in regenerative case.
#' @description A function which return a function computing func and the 
#' regeneration based jackknife estimator of the variance of func.
#' @param func The function for which we calculate statistic and the jackknife 
#' variance
#' @param atom Atom used to cut finite states Markov chains.
#' @param small An object of class ‘smallEnsemble’ (see ‘regenboot’).
#' @param ... Optional additional arguments for the \code{func} function
#' @details The \code{jackFuncBlock} function is similar but uses the estimated 
#' jackknife variance based on non-overlapping blocks (calculated with the
#' \code{jackVarBlock} function). If the \code{blen} argument is not
#' specified, the created function uses, as a default,
#' \code{floor(n^(1/3))} where \code{n} is the length of the vector it is
#' applied to.
#' @return Return a function object that takes a single vector argument.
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
