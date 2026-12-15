# ------------------------------------------------------------------------
# 
# "small_ensemble(x,s=median(x),eps,delta)" --
# 
# Build manually an object of class 'smallEnsemble'. See also the function
# find_best_epsilon which also computes the same kind of objects.
# 
# ------------------------------------------------------------------------
##
#' @aliases small_ensemble
#' @title Class \code{small_ensemble}
#' @description 
#' Creates an object of class \code{smallEnsemble}, typically used in regenerative 
#' bootstrap methods for Markov chains. This function allows manual specification 
#' of parameters for the small ensemble.
#' @param s A numeric value specifying the center of the small set.
#' @param eps A positive numeric value; the radius of the small set.
#' @param delta A positive numeric value; a lower bound for the transition density 
#' over the small set, 
#' controlling the Nummelin splitting trick.
#' @param trans A vector representing the estimated transition density between \eqn{X_i}
#' and \eqn{X_{i+1}}. This can be calculated using \code{\link{fast_nadaraya}}.
#'
#' @details
#' The \code{small_ensemble} object is used in regenerative bootstrap methods, particularly 
#' in the context of Markov chains. It defines a small set, characterized by a central 
#' point \code{s}, a radius \code{eps}, and a lower bound \code{delta}.
#'
#' This function is useful for users who wish to manually specify the parameters 
#' of the small set, as opposed to using automated methods like \code{find_best_epsilon}, 
#' which returns a \code{small_ensemble} object.
#'
#' @return Returns an object of class \code{smallEnsemble}, containing the specified 
#'         parameters for the small set and the transition density.
#'

#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' 
#' Bertail, P., Clémençon, S. (2006a). Regenerative Block
#'   Bootstrap for Markov Chains. \emph{Bernoulli},  \bold{12}, 689-712.
#' 
#' @seealso \code{\link{regenboot}}, \code{\link{find_best_epsilon}}, \code{\link{fast_nadaraya}}.
#' @examples
#' # Example of creating a small_ensemble object
#' # Assuming a Markov chain data
#' data <- rnorm(100)
#' s <- median(data)   # Middle point of the small set
#' eps <- 0.5          # Width of the small set
#' delta <- 0.1        # Parameter of the small set
#' # Define a simple transition kernel function
#' trans <- fast_nadaraya(data, 1/10)
#' # Create the small_ensemble object
#' small_ensemble <- small_ensemble(s, eps, delta, trans)
#' 
#' @keywords "Regenerative" "Bootstrap" "Markov chains"
#' @export
##
small_ensemble <- function(s,eps,delta,trans) {
  res <- list(s=s,epsilon=eps,delta=delta,trans=trans)
  class(res) <- "smallEnsemble"
  return(res)
}