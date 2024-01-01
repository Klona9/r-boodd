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
#' @title Class \code{smallEnsemble}
#' @description 
#' Creates an object of class \code{smallEnsemble}, typically used in regenerative 
#' bootstrap methods for Markov chains. This function allows manual specification 
#' of parameters for the small ensemble.
#' @param s The middle point of the small set, typically the median of the observed 
#'        data.
#' @param eps The value of epsilon, specifying the width of the small set.
#' @param delta The parameter of the small set, controlling the regenerative property.
#' @param trans The transition kernel of the Markov chain.
#'
#' @details
#' The \code{smallEnsemble} object is used in regenerative bootstrap methods, particularly 
#' in the context of Markov chains. It defines a small set, characterized by a central 
#' point \code{s}, a width \code{eps}, and a regenerative property parameter \code{delta}.
#' The \code{trans} parameter specifies the transition kernel for the Markov chain.
#'
#' This function is useful for users who wish to manually specify the parameters 
#' of the small set, as opposed to using automated methods like \code{findBestEpsilon}.
#'
#' @return Returns an object of class \code{smallEnsemble}, containing the specified 
#'         parameters for the small set and the transition kernel.
#'

#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{regenboot}}
#' @examples
#' # Example of creating a smallEnsemble object
#' # Assuming a Markov chain data
#' data <- rnorm(100)
#' s <- median(data)   # Middle point of the small set
#' eps <- 0.5          # Width of the small set
#' delta <- 0.1        # Parameter of the small set
#' # Define a simple transition kernel function
#' trans <- function(x, y) dnorm(x - y)
#' # Create the smallEnsemble object
#' small_ensemble <- smallEnsemble(s, eps, delta, trans)
#'
#' @keywords regenerative, bootstrap, Markov chains
#' @export
##
smallEnsemble <- function(s,eps,delta,trans) {
  res <- list(s=s,epsilon=eps,delta=delta,trans=trans)
  class(res) <- "smallEnsemble"
  return(res)
}