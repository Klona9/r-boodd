#' Objects of Class \code{boodd}
#' 
#' The bootstrap functions in this package return an object of class
#' \code{boodd}, which contains the values of bootstrapped statistics and the
#' statistic computed on the original data. Generic functions such as
#' \code{print}, \code{plot}, \code{confint}, and \code{summary} can be applied
#' to these objects.
#' 
#' A \code{boodd} object has the following attributes: \itemize{ \item
#' \code{"class"} – always "boodd". \item \code{"kind"} – the type of bootstrap
#' applied, such as "iid", "block", "movingblock", "circular", "aided", "semi",
#' "sub-block", "regenerative", "frequency", "sieve", "bootglm", "randomfield",
#' "TFT", "parametric", "i.i.d. subsampling with estimated rate", "subsampling
#' with rates estimation". \item \code{"func"} – the function that was
#' bootstrapped. \item \code{"subsampling"} – \code{TRUE} for subsampling
#' results (draws without replacement, see \code{\link{boots}} and
#' \code{\link{blockboot}}); absent otherwise. \code{confint} is not available
#' for such objects. }
#' 
#' @name class.boodd
#' @docType class
#' @return An object of class \code{boodd}, which is a list with at least:
#' \itemize{ \item \code{$s} – a vector or matrix of bootstrap statistics.
#' \item \code{$Tn} – the value of the statistic on the original data. }
#' @seealso \code{\link{boots}}, \code{\link{boot_dist}},
#' \code{\link{tboot_dist}}, \code{\link{print.boodd}},
#' \code{\link{plot.boodd}}, \code{\link{confint.boodd}},
#' \code{\link{summary.boodd}}, \code{\link{bootsemi}},
#' \code{\link{blockboot}}, \code{\link{regenboot}}, \code{\link{freqboot}},
#' \code{\link{aidedboot}}, \code{\link{sieveboot}}, \code{\link{bootglm}},
#' \code{\link{fieldboot}}, \code{\link{tft_boot}}, \code{\link{para_boot}},
#' \code{\link{mark_boot}}, \code{\link{rate_sub}},
#' \code{\link{rate_block_sub}}
#' @references Bertail, P., & Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) –
#' submitted. \cr Efron, B., & Tibshirani, R. (1993). \emph{An Introduction to
#' the Bootstrap}. Chapman and Hall.
#' @keywords "Bootstrap" "Dependent "Time Semiparametric data" series"
#' @examples
#' 
#' set.seed(123)
#' data <- rnorm(100)
#' boot_result <- boots(data, mean, 1000)
#' summary(boot_result)
#' plot(boot_result)
#' 
#' 
NULL
