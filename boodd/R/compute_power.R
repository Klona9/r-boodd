

##
# ------------------------------------------------------------------------
#
#  "compute_power(null_dist, alt_dist, alpha)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases compute_power
#' @title Computing the power of the test
#' @description Function to compute the power function against an alternative 
#' distribution
#' @param null_dist s the (bootstrap or simulated) distribution under the null
#' @param alt_dist is the (bootstrap or simulated) distribution under an alternative
#' @param alpha is the level error of the test
#' @details some details
#' @return the power of the test
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{pkc}}
#' @keywords bootstrap
#' @export
##
compute_power <- function(null_dist, alt_dist, alpha) {
  power1 <- sum(alt_dist < quantile(null_dist, alpha/2)) /length(null_dist)
  
  power2 <- sum(alt_dist > quantile(null_dist, 1-alpha/2))/length(null_dist)
  
  power=power1+power2
  return(power)
}

