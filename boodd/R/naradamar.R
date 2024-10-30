## 
# ------------------------------------------------------------------------
# 
# "naradamar(Sx,Sy,x,bandwidth)" --
# 
# Compute the Naradamar kernel on a grid given by subdivisions Sx and Sy.
# 
# ------------------------------------------------------------------------
##
#' @aliases naradamar
#' @title Nadaraya-Watson Estimator for Transition Densities.
#' @description 
#' Calculates the Nadaraya-Watson estimator for estimating the transition densities 
#' of the process. 
#' @param x A numeric vector representing of a process.
#' @param bandwidth The kernel bandwidth smoothing parameter
#' @param Sx A vector parameter of the first coordinate of the grid for which the
#' Naradamar kernel will be computed.
#' @param Sy A vector parameter of the first coordinate of the grid for which the
#' Naradamar kernel will be computed.
#' @details 
#' The \code{naradamar} function computes the estimated transition densities 
#' \eqn{f(x, y} of a proces \code{x}. It utilizes a Nadaraya kernel-type 
#' estimator for the transition density, with a bandwidth \code{bandwidth} provided by the user. 
#' to determine optimal bandwidths. The function employs kernel smoothing techniques 
#' to estimate the probability density function of the transitions .
#' @return Returns a matrix of size \code{Sx}\eqn{\cdot}\code{Sy} , containing 
#' the estimated transition densities for each state transition in the process \code{x}.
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


naradamar <- function(Sx,Sy,x,bandwidth) {
  n <- length(x)-1
  Xi <- x[1:n]
  Xip1 <- x[2:(n+1)]
  lx <- length(Sx)
  ly <- length(Sy)
  f <- matrix(0,lx,ly)
  for (k in 1:lx) {
    for (l in 1:ly) {
      f[k,l] <- mean(dnorm((Sx[k]-Xi)/bandwidth)*dnorm((Sy[l]-Xip1)/bandwidth))/mean(dnorm((Sx[k]-Xi)/bandwidth))/bandwidth
    }
  }
  return(f)
}
