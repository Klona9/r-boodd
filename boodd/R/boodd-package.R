#' Package boodd: bootstrap for dependent data
#'
#' The package \code{boodd} contains functions, datasets and examples to
#' accompany the textbook by Patrice Bertail and Anna Dudek (2025),
#' \emph{Bootstrap for Dependent Data, with an R package (by Bernard Desgraupes and Karolina Łukasiewicz)} – submitted.
#'
#' @details
#' \tabular{ll}{
#' Version: \tab \Sexpr[stage=render]{library(utils); packageVersion("boodd")}\cr
#' Date: \tab \Sexpr[stage=build]{format(Sys.time(), "\%Y-\%m-\%d")}\cr
#' License: \tab \Sexpr[stage=build]{library(utils); packageDescription("boodd")$License}\cr
#' }
#'
#' A list of functions:
#'
#' \itemize{
#'   \item \code{\link{boots}} – Bootstrap in the i.i.d. case.
#'   \item \code{\link{bootsemi}} – Semi-parametric bootstrap for time series.
#'   \item \code{\link{blockboot}} – Block bootstrap for stationary time series.
#'   \item \code{\link{regenboot}} – Regenerative Bootstrap.
#'   \item \code{\link{find_best_epsilon}} – Calculating the optimal value of the epsilon.
#'   \item \code{\link{aidedboot}} – Aided Frequency Bootstrap.
#'   \item \code{\link{b_star}} – Optimal length of bootstrap blocks.
#'   \item \code{\link{boodd}} – Package overview: bootstrap for dependent data.
#'   \item \code{\link{bootglm}} – Bootstrap for Generalized Linear Model.
#'   \item \code{\link{boot_dist}} – Bootstrap distribution.
#'   \item \code{\link{confint.boodd}} – Confidence intervals for objects of class boodd.
#'   \item \code{\link{class.boodd}} – Objects of class boodd.
#'   \item \code{\link{embb}} – Characteristics for Extended Moving Block Bootstrap class.
#'   \item \code{\link{embb_sample}} – EMBB method.
#'   \item \code{\link{fieldboot}} – Random Field Bootstrap.
#'   \item \code{\link{field_sub}} – Field subsampling.
#'   \item \code{\link{freqboot}} – Frequency Domain Bootstrap.
#'   \item \code{\link{jack_func}} – Create a function that calculates the statistic and the jackknife variance.
#'   \item \code{\link{jack_var}} – Jackknife Variance for statistics based on i.i.d data.
#'   \item \code{\link{jack_var_block}} – Jackknife Variance for blocks.
#'   \item \code{\link{jack_var_regen}} – Jackknife Variance for regenerative processes.
#'   \item \code{\link{jack_var_regen_atom}} – Jackknife Variance for finite states Markov chains.
#'   \item \code{\link{jack_var_regen_small_ensemble}} – Jackknife Variance for homogeneous Markov chains.
#'   \item \code{\link{jack_func_block}} – Jackknife Function for blocks.
#'   \item \code{\link{jack_func_regen}} – Jackknife Function in regenerative case.
#'   \item \code{\link{jack_var_field}} – Jackknife Variance for random fields.
#'   \item \code{\link{lam}} – Lag window.
#'   \item \code{\link{plot.boodd}} – Plot objects of class boodd.
#'   \item \code{\link{q_var}} – Variance estimator for quantile.
#'   \item \code{\link{seasonal_mean}} – Characteristics of periodically correlated time series.
#'   \item \code{\link{sieveboot}} – Autoregressive Sieve Bootstrap.
#'   \item \code{\link{summary.boodd}} – Summary for objects of class boodd.
#'   \item \code{\link{tboot_dist}} – t-bootstrap distribution.
#'   \item \code{\link{pkc}} – Plot Kernel density.
#'   \item \code{\link{compute_power}} – Compute the power of the test.
#'   \item \code{\link{bopt_circy}} – Optimal choice of bootstrap block length for PC-process.
#'   \item \code{\link{gen_mm1}} – Generate the queuing system process.
#'   \item \code{\link{gen_etarch}} – Generate the ETAR-ARCH process.
#' }
#'
#' @author
#' Patrice Bertail \email{patrice.bertail@parisnanterre.fr} \cr
#' University Paris Nanterre – Modal'X \cr \cr
#'
#' Bernard Desgraupes \cr
#' University Paris Nanterre – Modal'X \cr \cr
#'
#' Anna Dudek \cr
#' Department of Applied Mathematics \cr
#' AGH University of Krakow, Poland \cr \cr
#'
#' Karolina Łukasiewicz \email{karolina.marek10@gmail.com} \cr
#' Department of Applied Mathematics \cr
#' AGH University of Krakow, Poland
#'
#' @references
#' P. Bertail and A. Dudek (2025),
#' \emph{Bootstrap for Dependent Data, with an R package (by Bernard Desgraupes and Karolina Łukasiewicz)} – submitted.
#'
#' @keywords package
#' @name boodd
#' @aliases boodd-package
"_PACKAGE"
