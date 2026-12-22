
##
# ------------------------------------------------------------------------
#
# "bootglm(model,data,func,B,...)" --
#
# Bootstrap of generalized linear model parameters.
#
# ------------------------------------------------------------------------
##
#' @aliases bootglm
#' @title Bootstrap for Generalized Linear Model
#' @description Parametric bootstrap for generalized linear model.
#' @param model An object of class \code{lm} or \code{glm}.
#' @param data The dataframe used to fit the model.
#' @param B A positive integer; the number of bootstrap replications
#' @param func The function to apply to each sample.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param parallel A character string; the type of parallel computation used to
#' evaluate \code{func} on the bootstrap samples: \code{"no"} (default, sequential),
#' \code{"multicore"} (forked processes) or \code{"snow"} (a socket cluster).
#' \code{"snow"} works on all platforms; on Windows \code{"multicore"} is replaced
#' by \code{"snow"}. See Details.
#' @param ncpus A positive integer; the number of processes used in parallel
#' computation. Default is \code{getOption("boodd.ncpus", 1L)}.
#' @param cl An optional cluster created by \code{\link[parallel]{makeCluster}}, used
#' when \code{parallel = "snow"}. If \code{NULL}, a cluster of \code{ncpus} local
#' processes is created for the duration of the call.
#' @details The parametric bootstrap simply consists in resampling data in the 
#' model with estimated parameters. \code{bootglm} uses this principle 
#' for Generalized Linear Models (GLM) conditionally to the explanatory 
#' variables (see Beran (1997)) for the conditions of validity of this method.
#'
#' With \code{parallel = "multicore"} or \code{"snow"}, the evaluations of
#' \code{func} are distributed over \code{ncpus} processes. The bootstrap samples
#' are still generated in the main R session, so for a given seed the result is the
#' same as with \code{parallel = "no"}, whatever the number of processes (provided
#' \code{func} does not itself use random numbers). Parallel computation is
#' worthwhile only when \code{func} is expensive to evaluate. With \code{"snow"},
#' the packages and global objects needed by \code{func} must be available in the
#' worker processes; see the Details of \code{\link{boots}}.
#'
#' @return \code{bootglm} returns an object of class \code{boodd} 
#' (see \link{class.boodd}).
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' 
#' Beran, R. (1997). Diagnosing Bootstrap Success, \emph{Annals of 
#' the Institute of Statistical Mathematics}, \bold{49}, 1-24.
#' @seealso \code{\link{bootsemi}}.
#' @keywords "Parametric Bootstrap" GLM.
#' @export
#' @examples
#' \donttest{
#' B <- 999
#' x <- runif(100)
#' e <- rnorm(100)
#' y <- x + e>0
#' data <- data.frame(x,y)
#' glm_probit <- glm(y ~ x, family=binomial(link="probit"),data=data) 
#' # Define the function to bootstrap: the mle in the probit model
#' coeff <- function(data){gg=glm(y ~ x, family=binomial(link="probit"),data=data)$coeff}
#' boo1 <- bootglm(glm_probit,data,coeff,B) 
#' # parametric bootstrap of the coefficients of a probit model
#' plot(boo1,main=c("Bootstrap of GLM : probit model","Coefficient"))
#' 
#' # coeffv : a function to return coeff and variance of coefficients 
#' coeffv <- function(data){
#'   gg <- glm(y~ x, family=binomial(link="probit"),data=data) 
#'   var <- diag(summary(gg)$cov.u)
#'   c(gg$coeff,var)
#' } 
#' # Parametric bootstrap of all coeff and variances
#' boo2 <- bootglm(glm_probit,data,coeffv,B)
#' # Construct all type of confidence intervals including bootstrap-t 
#' # and symmetric bootstrap-t 
#' confint(boo2,method="all")
#' 
#' # Family Poisson (Poisson regression)
#' counts <- c(18,17,15,20,10,20,25,13,12)
#' outcome <- gl(3,1,9)
#' treatment <- gl(3,3)
#' data <- data.frame(treatment,outcome,counts)
#' gl <- glm(counts ~ outcome + treatment,family=poisson())
#' meancounts <- function(data) {mean(data$counts)}
#' boo3 <- bootglm(gl,data,meancounts,B)
#' confint(boo3,method="all")
#' plot(boo3)
#' }
  ##
bootglm <- function(model,data,func,B,...,
    parallel=c("no","multicore","snow"),
    ncpus=getOption("boodd.ncpus",1L),cl=NULL) {
  # Check the arguments
  .boodd_check_func(func)
  .boodd_check_count(B)
  parallel <- match.arg(parallel)
  model_class <- class(model)[1]
  if (model_class != "glm" & model_class != "lm") {
    stop("'model' must be an object of class 'glm' or 'lm'")
  }
  
  # Test the value returned by func
  y <- func(data,...)
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func,list(...),B,len,parallel,ncpus,cl)
  if (!is.null(pe)) on.exit(pe$close(),add=TRUE)
  # Get the name of the response variable
  if (model_class == "glm") {
    repname <- all.vars(model$formula)[[1]]
  } else {
    repname <- all.vars(model$terms)[[1]]
  }
  
  # Generate B simulations
  sims <- simulate(model,nsim=B)
  for (i in 1:B) {
    data[[repname]] <- sims[[i]]
    if (is.null(pe)) res[i,] <- func(data,...) else pe$push(data)
  }
  if (!is.null(pe)) res <- pe$finish()
  
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "bootglm"
  attr(obj,"func") <- func
  return(obj)
}
