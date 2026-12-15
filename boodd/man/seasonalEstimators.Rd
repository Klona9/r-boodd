\name{seasonal_mean, seasonal_var, seasonal_acf }
\alias{seasonal_mean}
\alias{seasonal_var}
\alias{seasonal_acf}
\alias{seasonal_mean.default}
\alias{seasonal_var.default}
\alias{seasonal_acf.default}
\alias{seasonal_mean.ts}
\alias{seasonal_var.ts}
\alias{seasonal_acf.ts}

\title{Computes time domain characteristics of periodically correlated time series}

\description{
	Calculate estimates of the seasonal means, variances and
	autocovariances of a periodically correlated time series.
}

\usage{
	seasonal_mean(x,period,\dots)
	seasonal_var(x,period,\dots)
	seasonal_acf(x,tau,period,\dots)

\method{seasonal_mean}{default}(x,period,\dots)
\method{seasonal_var}{default}(x,period,\dots)
\method{seasonal_acf}{default}(x,tau,period,\dots)

\method{seasonal_mean}{ts}(x,period=frequency(x),\dots)
\method{seasonal_var}{ts}(x,period=frequency(x),\dots)
\method{seasonal_acf}{ts}(x,tau,period=frequency(x),\dots)
}

\arguments{
	\item{x}{A vector or time series representing a periodically correlated time series.}
	\item{period}{A positive integer; the period length. By default it is \code{frequency(x)}.}
	\item{tau}{A vector of integers; a single lag or vector of lags.}
	\item{\dots}{Optional additional arguments for the function.}
}

\details{
The functions \code{seasonal_mean} and \code{seasonal_var} calculate
estimates of the seasonal means and variances respectively. The function
\code{seasonal_acf} calculates an estimator of the autocovariance for the given
lags.

}

\value{
The \code{seasonal_mean} and  \code{seasonal_var} functions return a vector of length \code{period}.

\code{seasonal_acf} returns either a vector of length \code{period} if a single
lag \code{tau} is specified, or a matrix with \code{length(tau)} rows and \code{period}
columns if \code{tau} is a vector.
}


\references{
Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.

Hurd, H.L., Miamee, A.G. (2007). \emph{Periodically Correlated Random Sequences: Spectral Theory and Practice}. Wiley.
}

\seealso{\code{\link{blockboot_seasonal}},
\code{\link{mean_coeff}}, \code{\link{acf_coeff}},
\code{\link{embb}},
\code{\link{embb_sample}},
\code{\link{bopt_circy}}.
}

\examples{
# Means
seasonal_mean(nottem)  # The period is already in the time-series object nottem
# Variances
seasonal_var(nottem)
# Autocovariances
seasonal_acf(nottem,c(0,1))
}

\keyword{Seasonal means}
\keyword{Seasonal variances}
\keyword{Seasonal autocovariances}
