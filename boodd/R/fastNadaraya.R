## 
# ------------------------------------------------------------------------
# 
# "fastNadaraya(x,bandwidth)" --
# 
# Compute the Nadaraya-Watson estimator p_n(X_i,X_{i+1}) of the transition
# density p(x,y).
# 
# ------------------------------------------------------------------------
##
#' @aliases fastNadaraya
#' @title Nadaraya-Watson Estimator for Transition Densities for Markov chains.
#' @description 
#' Calculates the Nadaraya-Watson estimator for estimating the transition densities 
#' of a Markov chain. This function is particularly useful for approximating 
#' transition kernels in Markov chain analysis.
#' @param x A numeric vector representing a Markov process.
#' @param bandwidth The kernel bandwidth smoothing parameter
#' @details 
#' The \code{fastNadaraya} function computes the estimated transition densities 
#' \eqn{p_n(X_i, X_{i+1})} of a Markov chain. It utilizes a Nadaraya kernel-type 
#' estimator for the transition density, with a bandwidth \code{bandwidth} provided by the user. 
#' This function is especially used in conjunction with \code{findBestEpsilon} 
#' to determine optimal bandwidths. The function employs kernel smoothing techniques 
#' to estimate the probability density function of the transitions in the Markov process.
#' @return Returns a numeric vector of size \code{length(x) - 1}, containing 
#' the estimated transition densities for each state transition in the Markov chain.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' Bertail, P., Clémençon, S. (2006a).\emph{Regenerative Block
#' Bootstrap for Markov Chains}. Bernoulli,  12(4):689--712.
#' 
#' P. Bertail and S. Clémençon.
#' \emph{Regeneration-based statistics for Harris recurrent
#'   Markov chains}, pages 1--54.
#' Number 187 in Lecture notes in Statistics. Springer.
#' 
#' Radulović, D. Renewal type bootstrap for Markov chains. Test 13, 147-192.
#' @seealso \code{\link{boots}},
#' \code{\link{blockboot}},
#' \code{\link{plot.boodd}},
#' \code{\link{confint.boodd}}.
#' @keywords regenerative, bootstrap, Markov chains
#' @export
fastNadaraya <- function(x,bandwidth) {
  n <- length(x)-1
  Xi <- x[1:n]
  Xip1 <- x[2:(n+1)]
  f <- numeric(n)
  for (i in 1:n) {
    f[i] <- mean(dnorm((x[i]-Xi)/bandwidth)*dnorm((x[i+1]-Xip1)/bandwidth))/mean(dnorm((x[i]-x)/bandwidth))/bandwidth
  }
  return(f)
}