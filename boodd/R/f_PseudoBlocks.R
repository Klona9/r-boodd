##
# ------------------------------------------------------------------------
#
# "f_pseudo_blocks (x, s, eps_opt, delta_opt, p_XiXip1, func=sum)" --
#
# Compute the value of the function on pseudo-regenerative blocks.
#
# ------------------------------------------------------------------------
##
#' Compute the Value of the Function on (Pseudo-)Regenerative Blocks.
#' 
#' Function is an adaptation of \code{\link{get_pseudo_blocks}} to compute the
#' value of any function on pseudo-regenerative blocks.
#' 
#' This function computes the value of a specified function on
#' pseudo-regenerative blocks of a time series. It uses parameters such as the
#' central value (\code{s}), the size of the small set (\code{eps_opt}), and
#' the lower bound in the minorization condition (\code{delta_opt}).
#' Robustification is not proposed here due to the complexity of the
#' pseudo-regenerative procedure.
#' 
#' @param x A vector or time series.
#' @param s A real number specifying the center of the small set.
#' @param eps_opt A numeric value for the size of the small set.
#' @param delta_opt A numeric value for the lower bound in the minorization
#' condition.
#' @param p_XiXip1 A numeric value representing the estimator of the transition
#' density.
#' @param func A function to apply to each block. Default is \code{sum}.
#' @return A matrix with two columns: \itemize{ \item \code{Subf} - the value
#' of the function \code{func} on each sub-block, \item \code{lB} - the length
#' of the sub-blocks on which the function is computed. }
#' @seealso \code{\link{get_pseudo_blocks}}, \code{\link{regenboot}},
#' \code{\link{find_best_epsilon}}, \code{\link{get_blocks}},
#' \code{\link{small_ensemble}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P. and Clémençon, S. (2006). Regenerative block bootstrap for
#' Markov chains. \emph{Bernoulli}, \bold{12}, 689-712.
#' @keywords "Optimal "Pseudo-regenerative "Regenerative Block Bootstrap" blocks" set" small
#' @examples
#' 
#' \donttest{
#' n=1000 
#' coeff=0.75
#' X = arima.sim(n=n, list(ar = c(coeff)))
#' sm <- find_best_epsilon(X,s=0,plot=FALSE)
#' eps = sm$epsilon
#' delta = sm$delta
#' m = sm$s
#' f = sm$trans
#' result <- f_pseudo_blocks(X, 0, eps, delta, f, func = max)
#' print(result)
#' }
#' 
#' @export



f_pseudo_blocks <- function(x, s, eps_opt, delta_opt, p_XiXip1,func=sum) {
  # Check if 'x' is a numeric vector
  
  # Check if 's', 'eps_opt', 'delta_opt', and 'p_XiXip1' are numeric and of length 1
  if (!is.numeric(s) || length(s) != 1) {
    stop("Error: 's' must be a single numeric value.")
  }
  
  if (!is.numeric(eps_opt) || length(eps_opt) != 1) {
    stop("Error: 'eps_opt' must be a single numeric value.")
  }
  
  if (!is.numeric(delta_opt) || length(delta_opt) != 1) {
    stop("Error: 'delta_opt' must be a single numeric value.")
  }
  
  if (!is.numeric(p_XiXip1)) {
    stop("Error: 'p_XiXip1' must be a single numeric value.")
  }
  
  # Proceed with the rest of the function after passing all checks
  n = NROW(x) - 1
  pregen_opt = delta_opt * (x[1:n] >= s - eps_opt) * (x[1:n] <= s + eps_opt) *
    (x[2:(n + 1)] >= s - eps_opt) * (x[2:(n + 1)] <= s + eps_opt) / p_XiXip1
  regen = c((pregen_opt > runif(n)), 0)
  Bnumber = cumsum(c(0, regen[1:n]))
  
  if (regen[n] == 1) {
    NN = max(Bnumber)
  } else {
    NN = max(Bnumber) - 1
  }
  
  Subf = matrix(0, NN, 1)
  lB = matrix(0, NN, 1)
  block_indices <- split(seq_along(Bnumber),Bnumber)
  for (i in 1:NN) {
    idx <- block_indices[[as.character(i)]]
    Subf[i] = func(x[idx])
    lB[i] = length(idx)
  }
  Block = cbind(Subf,lB)
  return(Block)
}
