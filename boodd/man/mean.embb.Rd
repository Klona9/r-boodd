\name{mean.embb}
\alias{mean.embb}
\title{Mean of an EMBB bootstrap sample}
\usage{
\method{mean}{embb}(x, ...)
}
\arguments{
\item{x}{An object of class \code{embb}, typically obtained with
\code{\link{embb_sample}}.}

\item{...}{Further arguments passed to \code{\link[base]{mean}}.}
}
\value{
The mean of the bootstrapped values (first column of \code{x}). The second
column, which contains the original time indices, is ignored.
}
\description{
Computes the mean of the bootstrapped values (first column) of an EMBB object.
}
\seealso{
\code{\link{embb_sample}}.
}
\examples{
set.seed(1)
n <- 120; d <- 12
x <- ts(cos(2*pi*(1:n)/d) + rnorm(n), frequency = d)
xb <- embb_sample(x, length.block = 12, method = "movingblock")
mean(xb)   # mean of the bootstrapped values
mean(x)    # mean of the original series
}
