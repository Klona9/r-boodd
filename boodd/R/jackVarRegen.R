## 
# ------------------------------------------------------------------------
# 
# "jackVarRegen(x,func,...,atom,small,s)" --
# 
# Jackknife estimator by regenerative blocks for the variance of function 'func'.
# 
# ------------------------------------------------------------------------
#' @aliases jackVarRegen
#' @title Jackknife Variance for regenerative processes.
#' @description Estimate the variance of a statistic applied to a vector or 
#' a matrix using a jackknife procedure.
#' @param x a vector or a matrix.
#' @param func the function to apply to each sample.
#' @param ... optional additional arguments for the ‘func’ function.
#' @param atom atom used to cut finite states Markov chains.
#' @param small an object of class ‘smallEnsemble’ (see ‘regenboot’).
#' @param s a real number which is the center for the small set.
#' @details 	The \code{jackVarRegen} function is similar to \code{jackVarBlock}
#'  in the case of regenerative statistics. It handles variable length blocks
#' and supports both the finite states and homogeneous Markov chains. See
#' details in the documentation of the \code{\link{regenboot}}.
#' @return return a scalar or a variance-covariance matrix depending on whether 
#' the function ‘func’ is univariate or multivariate. If the function ‘func’
#' returns a vector of length ‘p’, the variance-covariance matrix has
#' size ‘p x p’.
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
#' #acgt <- c("A","C","G","T")
#' #probs <- c(.3,.1,.3,.3)
#' #n <- 100
#' #atom <- "A"
#' #set.seed(1)
#' #y <- sample(acgt,n,prob=probs,repl=TRUE)
#' #propAtom <- function(x) {
#' #   tbl <- as.vector(table(x))
#' #   prop <- tbl[1]/length(x)
#' #   return(prop)
#' #}
#" #jackVarRegen(y,propAtom,atom=atom)

##
jackVarRegen <- function(x,func,...,atom,small=NULL,s=median(x)) {
  if (!missing(atom)) {
    # This is the atomic case
    res <- jackVarRegen.atom(x,func,atom=atom,...)
  } else {
    if (is.null(small)) {
      small <- findBestEpsilon(x,s)
    }
    res <- jackVarRegen.smallEnsemble(x,func,small,...)
  }
  return(res)
}
