##
# ------------------------------------------------------------------------
#
#  "pkc(nul_dist,alt_dist, alpha,ad=FALSE)" --
#
#
# ------------------------------------------------------------------------
##
#' @aliases pkc
#' @title Plot Kernel density
#' @description Function to plot kernel density estimates of null and 
#' alternative distributions, with acceptance region of the test an type II 
#' error againts an alternative
#' @param nul_dist is the (bootstrap or simulated) distribution under the null
#' @param alt_dist is the (bootstrap or simulated) distribution under an 
#' alternative
#' @param alpha is the level error of the test
#' @param ad something
#' @details some details
#' @return the plot of the kernel density estimates of null and alternative 
#' distributions
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{compute_power}}
#' @keywords bootstrap
#' @export
##

pkc<- function(nul_dist,alt_dist, alpha,ad=FALSE) {
  
  # compute Kernel estimators of distribution under the null and the alternative
  density_est <- density(nul_dist)
  density_alt <- density(alt_dist)
  
  # Compute quantiles of the null distribution of order alpha/2 and 1-alpha/2
  q_low <- quantile(nul_dist, alpha/2)
  q_high <- quantile(nul_dist, 1-alpha/2)
  
  # Plot kernel density estimate of null distribution
  plot(density_est, main = "Kernel Density Estimates and error of type I and II", xlab = "Confidence intervals under H0 (blue) and error of type II (orange)", ylab = "Density",col="blue")
  # Add distribution under the alternative
  lines(density_alt,col="red")
  
  # Highlight area between quantiles under the H0 density curve in red
  polygon(c(density_est$x, rev(density_est$x)),
          c(ifelse(density_est$x < q_low, density_est$y, 0),
            rev(ifelse(density_est$x < q_high, density_est$y, 0))),
          col = rgb(red=0,green = 0, blue = 1,alpha=0.50), border = NA)
  
  # Highlight area between quantiles under H1 = type II error in red
  
  polygon(c(density_alt$x, rev(density_alt$x)),
          c(ifelse(density_alt$x < q_low, density_alt$y, 0),
            rev(ifelse(density_alt$x < q_high, density_alt$y, 0))),
          col = rgb(red=1,green = 0, blue = 0,alpha=0.50), border = NA)
  
  
  # Add legend
  legend("topleft", legend = c("Smoothed Bootstrap distribution under the null","Smoothed Bootstrap distribution under the alternative"),
         fill =c("blue","red"), border = NA)
}

