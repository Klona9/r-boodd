## 
# ------------------------------------------------------------------------
# 
# "fastNadaraya(x,h)" --
# 
# Compute the Nadaraya-Watson estimator p_n(X_i,X_{i+1}) of the transition
# density p(x,y).
# 
# ------------------------------------------------------------------------
##
#' @aliases fastNadaraya
#' @title Nadaraya Watson estimator.
#' @description Function to calculate the Nadaraya Watson estimator in order to 
#' calculate the estimator of the transition kernels.
#' @param x is a process.
#' @param h value of the bandwith.
#' @details The function \code{fastNadaraya} computes the estimated transition
#' densities \eqn{p_n(X_i,X_{i+1})} of the Markov chain. It is used in
#' particular by \code{findBestEpsilon}. It is a Nadaraya kernel type
#' estimator of the transition density, with a bandwith \emph{h} provided by the
#' user. The optimal \emph{h} is automatically computed inside the function
#' \code{findBestEpsilon}.
#' @return returns a vector of size \code{length(x)-1}.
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
#' Radulovi\'{c}, D. Renewal type bootstrap for Markov chains. Test 13, 147-192.
#' @seealso \code{\link{boots}},
#' \code{\link{blockboot}},
#' \code{\link{plot.boodd}},
#' \code{\link{confint.boodd}}.
#' @keywords regenerative,bootstrap,Markov chains
#' @export
fastNadaraya <- function(x,h) {
  n <- length(x)-1
  Xi <- x[1:n]
  Xip1 <- x[2:(n+1)]
  f <- numeric(n)
  for (i in 1:n) {
    f[i] <- mean(dnorm((x[i]-Xi)/h)*dnorm((x[i+1]-Xip1)/h))/mean(dnorm((x[i]-x)/h))/h
  }
  return(f)
}
