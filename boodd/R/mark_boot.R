##
# ------------------------------------------------------------------------
#
# "mark_boot(X,func,B,...)" --
#
# Bootstrap trajectory of the Markov chain using the Nadaraya-Watson estimator
#
# ------------------------------------------------------------------------
##
#' @aliases mark_boot
#' @title Bootstraping Markov chain
#' @description The function fo bootstrap the Markov chain using estimator of the 
#' transistion kernel
#' @param X A vector representing a Markov chain.
#' @param func The function to apply to each sample.
#' @param B A positive integer; the number of bootstrap samples.
#' @param ... Optional additional arguments for the \code{func} function.
#' @details When dealing with Markov chains taking values in a finite set,
#'  the behavior of a homogeneous Markov chains is essentially described by the
#'   transition matrix. Thus, the method based on  estimation of the transition
#'   kernel of the chain,
#'  which is used to generate the bootstrap time series.
#'  Firstly, we select an initial value for \eqn{X_{0}^{\ast}} according to the 
#'  distribution of \eqn{\widehat{p}_{i}}, and then generating the next observation
#'  according to the estimated transition probability.
#'  This method can be also extend for general state space 
#'  by proposing to estimate the transition density by some kernel estimator, say
#' \eqn{
#'  \widehat{f}_{n}(x,y)\ =\frac{1}{nh_{n}^{2}}\sum_{k=1}^{n}k\left(
#'    \frac{x-X_{k-1}}{h_{n}},\frac{y-X_{k}}{h_{n}}\right)  ,
#' } where \eqn{h_{n}} is some smoothing parameter, and \eqn{k} some kernel density.
#' Then constructing the marginal distribution we can also obtain in a
#' stationary framework
#' \eqn{
#'  \widehat{f}_{n}(x)=\frac{1}{nh_{n}}\sum_{k=1}^{n}k\left(  \frac{x-X_{k-1}%
#'  }{h_{n}}\right)
#' }
#' and the conditional distribution 
#' \eqn{
#'  \widehat{f}_{n}(y|x)=\frac{\widehat{f}_{n}(x,y)}{\widehat{f}_{n}(x)}.
#'  }
#'  The kernel, which we use in the function, is Gaussian this simply amounts
#'   to pick one of the observations
#' \eqn{(X_{0},\dots,X_{n-1})} with probability \eqn{1/n} and then to perturb it with
#' \eqn{h_{n}N_{1}}, where \eqn{N_{1}} is \eqn{N(0,1)} as for the smooth bootstrap. Once
#' \eqn{X_{0}^{\ast}=x_{0}^{\ast}} is observed, generate the next observation
#' according to \eqn{\widehat{f}_{n}(y|x_{0}^{\ast})} and the full bootstrap stretch
#' is obtained by recurrence.
#' @return Returns an object of class \code{boodd} (see \link{class.boodd})
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package (by Bernard Desgraupes and Karolina Marek)}.
#' 
#' Prakasa Rao, B. L. S. and Kulperger, R. J. (1989). \emph{Bootstrapping a
#' finite state Markov chain}, Sankhya - Series A, 51(2), 178-191.
#' 
#' M.B. Rajarshi (1990). Bootstrap in Markov-Sequences Based on Estimates of
#'Transition Density. Annals of the Institute of Statistical Math
#' ematics 42(2):253-268
#' @seealso \code{\link{boots}},
#' \code{\link{blockboot}},
#' \code{\link{regenboot}},
#' \code{\link{findBestEpsilon}}.
#' @keywords Bootstrap
#' @export
#' @examples 
#' # some examples
#' # some examples
##
mark_boot <- function(X,func,B,...) {
  
  # Test the value returned by func
  y <- func(X,...)
  if (!is.vector(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  res <- matrix(nrow=B,ncol=len)
  if (is.matrix(X)) {
    stop("X should be a univariate time series ")
  } else {
    n <- length(X)
    h=n^(-1/5) # optimal bandwidth
  }
  
  # Bootstrap loop : B resamplings 
  
  for (b in 1:B) {
    
    # Initialize Bootstrap Markov based time series 
    Xstar=rep(0,n)
    
    # Pick a starting point in kernel density estimator h_hat
    
    X0=X[sample(1:n,size=1)]+h*rnorm(1)
    
    for(i in 1:n){
      weight=dnorm((X0-X)/h)/(n*h*f_hat(X0,X))
      ind=sum((cumsum(weight)-runif(1)<0))+1
      if (ind < n) Xstar[i]=X[ind]+h*rnorm(1)
      else Xstar[i]=X[n]
      X0=Xstar[i]}
    
    res[b,] <- func(Xstar,...) 
  }
  # end of loop 
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "iid"
  attr(obj,"func") <- func
  return(obj)
}

