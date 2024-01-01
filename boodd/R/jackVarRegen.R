## 
# ------------------------------------------------------------------------
# 
# "jackVarRegen(x,func,...,atom,small,s)" --
# 
# Jackknife estimator by regenerative blocks for the variance of function 'func'.
# 
# ------------------------------------------------------------------------
#' @aliases jackVarRegen
#' @title Jackknife Variance Estimator for Regenerative Processes
#' @description Estimates the variance of a statistic applied to a vector or 
#'              a matrix using a jackknife procedure tailored for regenerative processes.
#' @param x A vector or a matrix representing the data.
#' @param func The function to apply to each sample.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param atom Atom used to segment finite state Markov chains in the regeneration method.
#' @param small An optional object of class \code{smallEnsemble} (typically used with \code{regenboot}).
#' @param s A real number representing the center for the small set.
#' @details The \code{jackVarRegen} function is a versatile tool for estimating the jackknife variance 
#'          in cases of regenerative statistics. It accommodates variable length blocks and is 
#'          effective for both finite state and homogeneous Markov chains.
#' @return Returns a scalar or a variance-covariance matrix, depending on whether the function 
#'         \code{func} is univariate or multivariate. For a function returning a vector of length p, 
#'         the variance-covariance matrix will be p x p.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for Dependent Data, 
#'             with an R package} (by Bernard Desgraupes and Karolina Marek).
#'             Efron, B. (1979). Bootstrap methods: another look at the jackknife,
#'             \emph{Ann. Statist.}, 7, 1-26.
#'             Gray, H., Schucany, W. and Watkins, T. (1972). 
#'             \emph{The Generalized Jackknife Statistics}. Marcel Dekker, New-York.
#'             Quenouille, M.H. (1949). Approximate tests of correlation in time-series.
#' @seealso \code{\link{regenboot}}, \code{\link{blockboot}}
#' @keywords jackknife, variance estimation, regenerative processes
#' @export
#' @examples
#' # acgt <- c("A", "C", "G", "T")
#' # probs <- c(.3, .1, .3, .3)
#' # n <- 100
#' # atom <- "A"
#' # set.seed(1)
#' # y <- sample(acgt, n, prob=probs, repl=TRUE)
#' # propAtom <- function(x) {
#' #   tbl <- as.vector(table(x))
#' #   prop <- tbl[1] / length(x)
#' #   return(prop)
#' # }
#' # jackVarRegen(y, propAtom, atom=atom)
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
