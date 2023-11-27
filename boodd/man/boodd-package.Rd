\alias{boodd}
\alias{boodd-package}
\name{boodd}
\title{Package overview: bootstrap for dependent data}
\description{
  The package \code{boodd} contains functions, datasets and examples to
  accompany the text book \emph{Bootstrap for Dependent Data} by Patrice Bertail and Anna Dudek.
}

\details{
  \tabular{ll}{
    Version: \tab \Sexpr[stage=render]{library(utils); packageVersion("boodd")}\cr
    Date: \tab \Sexpr[stage=build]{format(Sys.time(),"\%Y-\%m-\%d")}\cr
    License: \tab \Sexpr[stage=build]{library(utils); packageDescription("boodd")$License} \cr
  }

  A list of functions:

  \code{\link{boots}} -  Bootstrap in the i.i.d. case.

  \code{\link{bootsemi}} - Semi-parametric bootstrap for time series.

  \code{\link{blockboot}} - Block bootstrap for stationary time series.

  \code{\link{regenboot}} - Regenerative Bootstrap.
  
  \code{\link{findBestEpsilon}} - Calculating the optimal value of the epsilon.

  \code{\link{aidedboot}} - Aided Frequency Bootstrap.

  \code{\link{b.star}} - Optimal length of bootstrap blocks.

  \code{\link{boodd}} - Package overview: bootstrap for dependent data.

  \code{\link{bootglm}} - Bootstrap for Generalized Linear Model.

  \code{\link{boot_dist}} - Bootstrap distribution.

  \code{\link{confint.boodd}} - Confidence intervals for objects of class boodd.

  \code{\link{class.boodd}} - Objects of class boodd.

  \code{\link{embb}} - Characteristics for Extended Moving Block Bootstrap class.

  \code{\link{embb.sample}} - EMBB method.

  \code{\link{fieldboot}} - Random Field Bootstrap.
  
  \code{\link{field.sub}} - Field subsampling

  \code{\link{freqboot}} - Frequency Domain Bootstrap.

  \code{\link{jackFunc}} - Create a function that calculates the statistic and the jackknife variance.

  \code{\link{jackVar}} - Jackknife Variance for statistics based on i.i.d data.
  
  \code{\link{jackVarBlock}} - Jackknife Variance for blocks.
  
  \code{\link{jackVarRegen}} - Jackknife Variance for regenerative processes.
  
  \code{\link{jackVarRegen.atom}} - Jackknife Variance for finite states Markov chains.
  
  \code{\link{jackVarRegen.smallEnsemble}} - Jackknife Variance for homogeneous Markov chains.
  
  \code{\link{jackFunc}} - Jackknife Function.
  
  \code{\link{jackFuncBlock}} - Jackknife Function for blocks.
  
  \code{\link{jackFuncRegen}} - Jackknife Function in regenerative case.
  
  \code{\link{jackVarField}} - Jackknife Variance for random fields.
  
  \code{\link{lam}} - Lag window.

  \code{\link{plot.boodd}} - Plot objects of class boodd.

  \code{\link{qVar}} - Variance estimator for quantile.

  \code{\link{regenboot}} - Regenerative Bootstrap.

  \code{\link{seasonalMean}} - Characteristics of periodically correlated time series.

  \code{\link{sieveboot}} - Autoregressive Sieve Bootstrap.

  \code{\link{summary.boodd}} - Summary for objects of class boodd.

  \code{\link{tboot_dist}} - t-bootstrap distribution.

  \code{\link{pkc}} - Plot Kernel density.

  \code{\link{compute_power}}- Compute the power of the test.
  
  \code{\link{bopt_circy}}- Optimal choice of bootstrap block length for PC-process.
  
  \code{\link{genMM1}}- Generate the queuing system process.
  
  \code{\link{genETARCH}}- Generate the ETAR-ARCH process.
  
  }

\section{Author}{
  Patrice Bertail \cr
  \email{patrice.bertail@parisnanterre.fr}\cr
  University of Paris Ouest - Nanterre - Lab Modal'X \cr
  Chaire Big Data, TéléComParis-Tech \cr \cr

  Bernard Desgraupes \cr
  University of Paris Ouest - Nanterre - Lab Modal'X \cr \cr

  Anna Dudek\cr
  Department of Applied Mathematics \cr
  AGH University of Science and Technology - Krakow, Poland \cr \cr
  
  Karolina Marek\cr
  \email{karolina.marek10@gmail.com}\cr
  Department of Applied Mathematics \cr
  AGH University of Science and Technology - Krakow, Poland \cr \cr
}

\references{P. Bertail and A. Dudek (2023), \emph{Bootstrap for Dependent Data, with an R package (by Bernard Desgraupes and Karolina Marek)}, Springer, N-Y.}

\keyword{package}


