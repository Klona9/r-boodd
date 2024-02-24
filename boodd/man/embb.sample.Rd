\name{embb.sample}
\alias{embb.sample}

\title{EMBB method}

\description{
The function constructs a bootstrap sample using the Extension of
Moving Block Bootstrap (EMBB) method or its circular version (CEMBB). The EMBB and  CEMBB are suitable for periodically
correlated and almost periodically correlated time series.
}

\usage{
	embb.sample(x,length.block,method=c("movingblock","circular"))
}

\arguments{
	\item{x}{An (almost) periodically correlated time series.}
	\item{length.block}{A positive integer; the number of bootstrap samples.}
	\item{method}{The bootstrap method to be used; can be \code{movingblock} for Extension of Moving 
            Block Bootstrap (EMBB) or \code{circular} for Circular Extension of 
            Moving Block Bootstrap (CEMBB).}
}

\details{
The argument \code{method} can be set to \emph{"movingblock"} (in the case
of the \emph{EMBB}) or to \emph{"circular"} (in the case of the circular
version of the \emph{CEMBB}).
Method names may be abbreviated.
}

\value{
The \code{embb.sample} returns a matrix whose first column is the bootstrapped
sample and second column contains the original time indices of the
chosen observations.
}


\references{
A.E. Dudek (2015). Circular block bootstrap for coefficients of autocovariance function of almost periodically correlated time series, \emph{Metrika}, 78(3),  313-335.

A.E. Dudek (2018).   Block bootstrap for periodic characteristics of periodically correlated
time series. \emph{Journal of Nonparametric Statistics}, 30(1),  87-124.

Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
}

\seealso{\code{\link{embb}},
\code{\link{blockboot}}.}

