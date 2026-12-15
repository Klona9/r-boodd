

# ------------------------------------------------------------------------
# 
# "jack_func_regen(func,atom,small,...)
# 
# A function which return a function computing func and the regeneration 
# based jackknife estimator of the variance of func 
# ------------------------------------------------------------------------
##
#' Jackknife Variance Function for Markov Chains Using Regenerative Blocks
#' 
#' Creates a function that calculates both a specified statistic and its
#' jackknife variance estimator based on regenerative blocks for Markov chains.
#' 
#' This function is designed for use with regenerative data, such as Markov
#' chains. It employs regeneration-based methods to estimate the jackknife
#' variance of a given statistic by omitting alternatively each block to
#' compute the function of interest. This function is particularly useful in
#' conjunction with functions like \code{regenboot} and provides an alternative
#' to block-based methods like \code{jack_func_block}.
#' 
#' @param func A function for which the statistic and the jackknife variance
#' are to be calculated.
#' @param atom A numeric value or a string; an atom of the Markov chain.
#' @param small An optional object of class \code{\link{small_ensemble}}. It
#' can be created optimally using \code{\link{find_best_epsilon}}.
#' @param ... Optional additional arguments for the \code{func} function.
#' @return Returns an object which is a function.
#' @seealso \code{\link{jack_var}}, \code{\link{jack_func}},
#' \code{\link{regenboot}}, \code{\link{jack_var_block}},
#' \code{\link{jack_func_block}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Quenouille, M.H. (1949). Approximate tests of correlation in time-series.
#' \emph{J. Roy. Statist. Soc., Ser. B}, \bold{11}, 68-84.
#' @keywords Jackknife
#' @examples
#' 
#' x=gen_mm1(100,1,2)
#' # A function to compute the mean of strictly positive values and its variance based on
#' # regenerative blocks
#' func <- function(x) {mean(x*(x>0))}
#' jfb <- jack_func_regen(func, atom=0)
#' # Regenerative bootstrap of the mean of strictly positive values and its variance allows
#' # to construct bootstrap-t confidence intervals
#' boo <- regenboot(x,jfb,99, atom=0)
#' confint(boo, method="all")
#' 
#' @export
##

jack_func_regen <- function(func,atom=atom,small=NULL,...) {
  jfb <- function(X) {
    if (is.null(small)) {
      jv <- jack_var_regen_atom(X,func,atom,...)}
    else  
      jv <- jack_var_regen_small_ensemble(X,func,small,...)
    # diag() expects a matrix
    if (!is.matrix(jv)) {jv <- as.matrix(jv)}
    return(c(func(X,...),diag(jv)))
  }
  return(jfb)
}
