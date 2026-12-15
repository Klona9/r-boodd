\name{embb}
\alias{embb}
\alias{seasonal_mean.embb}
\alias{seasonal_var.embb}
\alias{seasonal_acf.embb}
\alias{mean_coeff.embb}
\alias{acf_coeff.embb}

\title{Characteristics for Extension of Moving Block Bootstrap Class}

\description{
The class of functions designed for bootstrap samples obtained using the Extension of Moving Block Bootstrap (EMBB) method or its circular version (CEMBB). These functions calculate seasonal means, seasonal variances, and seasonal autocovariances when a periodic time series with period length \emph{d} is considered. For periodic and almost periodically correlated time series, the functions calculate the Fourier coefficients of the mean and autocovariance functions.
}

\usage{
\method{seasonal_mean}{embb}(x, period, \dots)
\method{seasonal_var}{embb}(x, period, \dots)
\method{seasonal_acf}{embb}(x, tau, period, \dots)
\method{mean_coeff}{embb}(x, period, freq, \dots)
\method{acf_coeff}{embb}(x, tau, period, freq, \dots)
}

\arguments{
  \item{x}{An object of class \code{embb}.}
  \item{period}{An integer; period length of the original data.}
  \item{tau}{An integer or vector of integers; single lag or vector of lags.}
  \item{freq}{A vector of real numbers; vector of frequencies.}
  \item{\dots}{Additional arguments.}
}

\details{
These methods apply to objects of class \code{embb} typically obtained using the \code{\link{embb_sample}} function.
}

\value{
\itemize{
  \item \code{seasonal_mean} and \code{seasonal_var} return a vector of length \code{period}.
  \item \code{seasonal_acf} returns either:
    \itemize{
      \item A vector of length \code{period} if a single lag \code{tau} is specified.
      \item A matrix with \code{length(tau)} rows and \code{period} columns if \code{tau} is a vector.
    }
  \item \code{mean_coeff} returns a vector of the same length as \code{freq}.
  \item \code{acf_coeff} returns either:
    \itemize{
      \item A vector of length \code{length(freq)} if a single lag \code{tau} is specified.
      \item A matrix with \code{length(tau)} rows and \code{length(freq)} columns if \code{tau} is a vector.
    }
}
}

\references{
Bertail, P., & Dudek, A. (2025). \emph{Bootstrap for Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted. \cr
Dudek, A. E. (2015). Circular block bootstrap for coefficients of autocovariance function of almost periodically correlated time series. \emph{Metrika}, \bold{78}, 313-335. \cr
Dudek, A. E. (2018). Block bootstrap for periodic characteristics of periodically correlated time series. \emph{Journal of Nonparametric Statistics}, \bold{30}, 87-124.
}

\seealso{
\code{\link{embb_sample}}, \code{\link{seasonal_mean.default}}, \code{\link{seasonal_var.default}}, \code{\link{seasonal_acf.default}}
}

\keyword{Block bootstrap}
\keyword{Periodic time series}
\keyword{Almost periodically correlated time series}

\examples{
# Generate a periodically correlated time series
set.seed(123)
n=200
b <- arima.sim(n = n, model = list(ar = c(0.5, 0.4), ma = 0.5))
period <- 12
x <- 5 * cos(2 * pi / period * (1:n)) + 5 * b * cos(2 * pi / period * (1:n))
X_ts <- ts(x)
bootstrapped_X <- embb_sample(X_ts, length.block = 15, method = "movingblock")
acf_results <- acf_coeff(bootstrapped_X, tau = 0, freq = 0)
mean_seasonal <- seasonal_mean(bootstrapped_X, period = period)
}
