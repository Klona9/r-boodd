## 
# ------------------------------------------------------------------------
# 
# "jack_var_regen(x,func,...,atom,small,s)" --
# 
# Jackknife estimator by regenerative blocks for the variance of function 'func'.
# 
# ------------------------------------------------------------------------
#' Jackknife Variance Estimator for Regenerative Processes
#' 
#' Estimates the variance of a statistic applied to a vector or a matrix using
#' a jackknife procedure tailored for regenerative processes, in particular
#' recurrent Markov chains.
#' 
#' The \code{jack_var_regen} function is a versatile tool for estimating the
#' jackknife variance in cases of statistics based on regenerative blocks. It
#' accommodates variable length blocks and is effective for both finite state
#' and general Markov chains. It calls \code{jack_var_regen_atom} and
#' \code{jack_var_regen_small_ensemble}, respectively in the atomic and the
#' general case.
#' 
#' @param x A vector or a matrix representing the data.
#' @param func The function applied to each sample.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param atom A numeric value or a string; an atom of the Markov chain in the
#' atomic case.
#' @param small An optional object of class \code{\link{small_ensemble}}. It
#' can be created optimally using \code{\link{find_best_epsilon}}.
#' @param s A real number specifying the center of the small set. Default is
#' the median of \code{x}.
#' @return Returns a scalar or a covariance matrix, depending on whether the
#' function \code{func} is univariate or multivariate. For a function returning
#' a vector of length \emph{p}, the output will be a covariance matrix of size
#' \emph{p x p}.
#' @seealso \code{\link{jack_var}}, \code{\link{jack_func}},
#' \code{\link{regenboot}}, \code{\link{jack_func_regen}},
#' \code{\link{jack_func_block}}, \code{\link{jack_var_regen_atom}},
#' \code{\link{jack_var_regen_small_ensemble}}.
#' @references Bertail, P. and Clémençon, S. (2006). \emph{Regeneration-based
#' statistics for Harris recurrent Markov chains}, 1-54. Lecture notes in
#' Statistics 187. Springer.
#' 
#' Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent Data, with
#' an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series.
#' \emph{J. Roy. Statist. Soc., Ser. B}, \bold{11}, 68-84.
#' 
#' Quenouille, M. H. (1956). Notes on bias in estimation, \emph{Biometrika},
#' \bold{43}, 353–360.
#' @keywords "Regenerative "Variance Jackknife estimation" processes"
#' @examples
#' 
#'  acgt <- c("A", "C", "G", "T")
#'  probs <- c(.3, .1, .3, .3)
#'  n <- 100
#'  atom <- "A"
#'  set.seed(1)
#'  y <- sample(acgt, n, prob=probs, repl=TRUE)
#'  propAtom <- function(x) {
#'    tbl <- as.vector(table(x))
#'    prop <- tbl[1] / length(x)
#'    return(prop)
#'  }
#'  jack_var_regen(y, propAtom, atom=atom)
#' 
#' @export
##
jack_var_regen <- function(x,func,...,atom,small=NULL,s=median(x)) {
  # Check the arguments
  .boodd_check_data(x,numeric=missing(atom))
  .boodd_check_func(func)
  if (!missing(atom)) {
    # This is the atomic case
    res <- jack_var_regen_atom(x,func,atom=atom,...)
  } else {
    if (is.null(small)) {
      small <- find_best_epsilon(x,s)
    }
    res <- jack_var_regen_small_ensemble(x,func,small,...)
  }
  return(res)
}
