

##
# ------------------------------------------------------------------------
#
#  "compute_power(null_dist, alt_dist, alpha)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases compute_power
#' @title Compute the Power of a Statistical Test
#' @description This function computes the power of a statistical test given 
#' the distributions under the null and alternative hypotheses and a specified 
#' significance level.
#' @param null_dist A numeric vector representing the distribution under the 
#' null hypothesis.
#' @param alt_dist  A numeric vector representing the distribution under an 
#' alternative hypothesis.
#' @param alpha The significance level of the test (type I error rate).
#' @details The function calculates the proportion of the alternative 
#' distribution that falls beyond the critical values of the null distribution,
#'  defined by the significance level \code{alpha}. This proportion represents the 
#'  power of the test, or the probability of correctly rejecting the null 
#'  hypothesis when the alternative hypothesis is true.
#' @return A numeric value representing the power of the test.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{pkc}}
#' @keywords bootstrap
#' @examples 
#' # Example: Computing the power of a test
#' # Generate two normally distributed samples as null and alternative distributions
#' set.seed(123)
#' null_dist <- rnorm(1000, mean = 0, sd = 1) # Null distribution
#' alt_dist <- rnorm(1000, mean = 0.5, sd = 1) # Alternative distribution
#' alpha <- 0.05 # Significance level
#'
#' # Compute the power of the test
#' test_power <- compute_power(null_dist, alt_dist, alpha)
#' print(test_power)
#' @export
##
compute_power <- function(null_dist, alt_dist, alpha) {
  power1 <- sum(alt_dist < quantile(null_dist, alpha/2)) /length(null_dist)
  
  power2 <- sum(alt_dist > quantile(null_dist, 1-alpha/2))/length(null_dist)
  
  power=power1+power2
  return(power)
}

