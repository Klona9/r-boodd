\name{class.boodd}
\alias{class.boodd}

\title{Objects of Class boodd}

\description{
The bootstrap functions return an object of class \code{boodd}
containing the values of bootstrapped statistics and the values of the statistics 
computed on the original data. Some generic functions may be applied to these objects. 
See their documentation for more details.
}

\details{
The functions \code{plot}, \code{confint}, and \code{summary} can be applied directly to all the objects of class \code{boodd}.

The object \code{boodd} has three attributes: 
\itemize{
  \item \code{"class"} - "boodd"
  \item \code{"kind"} - Type of bootstrap applied, such as "iid", "block", "movingblock", "circular", "aided", "semi", "sub-block", "regenerative", "frequency", "sieve", "bootglm", "randomfield", "TFT", "parametric", "i.i.d. subsampling with estimated rate", "subsampling with rates estimation"
  \item \code{"func"} - The function that has been bootstrapped.
}
}

\value{
An object of class \code{boodd} is a list containing at least two components:
\itemize{
  \item \code{$s} A vector or matrix of the values of the statistic for all bootstrap samples.
  \item \code{$Tn} The value of the statistic for the original data.
}
}

\references{
Bertail, P., & Dudek, A. (2020). \emph{Bootstrap for Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek). \cr
Efron, B., & Tibshirani, R. (1993). \emph{An Introduction to the Bootstrap}. Chapman and Hall.
}

\seealso{
\code{\link{boots}}, \code{\link{boot_dist}}, \code{\link{tboot_dist}}, \code{\link{plot.boodd}}, 
\code{\link{confint.boodd}}, \code{\link{summary.boodd}}, \code{\link{bootsemi}}, 
\code{\link{blockboot}}, \code{\link{regenboot}}, \code{\link{freqboot}}, \code{\link{aidedboot}}, 
\code{\link{sieveboot}}, \code{\link{bootglm}}, \code{\link{fieldboot}}, \code{\link{tft_boot}}, 
\code{\link{para.boot}}, \code{\link{mark_boot}}, \code{\link{rate.sub}}, \code{\link{rate.block.sub}}
}

\keyword{Bootstrap}
\keyword{Dependent data} 
\keyword{Time series} 
\keyword{Semiparametric}

\examples{
# Example usage of a boodd object:
set.seed(123)
data <- rnorm(100)  
boot_result <- boots(data, mean, 1000)
summary(boot_result)
plot(boot_result)
}
