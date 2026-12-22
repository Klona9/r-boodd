## 
# ------------------------------------------------------------------------
# 
# "fast_nadaraya(x,bandwidth)" --
# 
# Compute the Nadaraya-Watson estimator p_n(X_i,X_{i+1}) of the transition
# density p(x,y).
# 
# ------------------------------------------------------------------------
##
#' Nadaraya-Watson Estimator for Transition Densities for Markov chains.
#' 
#' Calculates the Nadaraya-Watson estimator for estimating the transition
#' densities of a Markov chain. This function is particularly useful for
#' approximating transition kernels in Markov chain analysis.
#' 
#' The \code{fast_nadaraya} function computes the estimated transition
#' densities \eqn{p_n(X_i, X_{i+1})} of a Markov chain. It is based on the
#' Nadaraya kernel-type estimator for the transition density, with a bandwidth
#' \code{bandwidth} provided by the user. This function is used in conjunction
#' with \code{\link{find_best_epsilon}} to determine optimal small set for the
#' Regenerative Block Bootstrap \code{\link{regenboot}}.
#' 
#' @param x A numeric vector representing a Markov process.
#' @param bandwidth A real number; the kernel bandwidth smoothing parameter
#' @return Returns a numeric vector of size \code{length(x) - 1}, containing
#' the estimated transition densities for each state transition in the Markov
#' chain.
#' @seealso \code{\link{find_best_epsilon}}, \code{\link{regenboot}},
#' \code{\link{bandw1}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P., Clémençon, S. (2006a). Regenerative Block Bootstrap for Markov
#' Chains. \emph{Bernoulli}, \bold{12}, 689-712.
#' 
#' Bertail, P. and Clémençon, S. (2006). \emph{Regeneration-based statistics
#' for Harris recurrent Markov chains}, pages 1-54. Number 187 in Lecture notes
#' in Statistics. Springer.
#' 
#' Radulović, D. (2004). Renewal type bootstrap for Markov chains. \emph{Test},
#' \bold{13}, 147-192.
#' @keywords "Kernel "Markov "Regenerative "Transition Block Bootstrap" chains" density estimation" methods"
#' @examples
#' 
#' x = arima.sim(1000, model=list(ar=c(0.4)))
#' h = bandw1(x)
#' fast_nadaraya(x,h)
#' 
#' 
#' @export
fast_nadaraya <- function(x,bandwidth) {
  n <- length(x)-1
  Xi <- x[1:n]
  Xip1 <- x[2:(n+1)]
  f <- numeric(n)
  for (i in 1:n) {
    kernel_x <- dnorm((x[i]-x)/bandwidth)
    f[i] <- mean(kernel_x[1:n]*dnorm((x[i+1]-Xip1)/bandwidth))/mean(kernel_x)/bandwidth
  }
  return(f)
}
