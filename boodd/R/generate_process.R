##
# ------------------------------------------------------------------------
#
#  "gen_mm1(n,lambda,mu)" -- Queuing system 
#
#
# ------------------------------------------------------------------------
##
#' @aliases gen_mm1
#' @title Generate an M/M/1 Queue Process
#' @description Simulates an M/M/1 queue process.
#'  The M/M/1 queue is a single-server queue with Poisson arrivals and 
#'  exponential service times. Allows to introduce an artificial outlier.
#' @param n An integer value; the length of the process to simulate.
#' @param lambda A positive numeric value; rate parameter for the Poisson 
#' arrival process.
#' @param mu A positive numeric value; rate parameter for the exponential service times.
#' @param out A positive numeric value; the value of an outlier appearing 
#' at time \eqn{floor(n/2)+1}.
#' Default is \code{NULL}, this means that the process is generated without 
#' outlier.
#' @details The M/M/1 waiting time is defined as follows
#' \deqn{X_{t+1} = \max(0, (X_t + U_t - V_t))},
#' where \eqn{U_t}, the service time of customer \eqn{t}, and \eqn{V_t}, the time
#' between the arrivals of customers \eqn{t} and \eqn{t+1}, are independent
#' exponentially distributed random variables with rates \code{mu} and
#' \code{lambda}, respectively. The process starts at \eqn{X_1=0}. When
#' \code{lambda < mu}, the chain is positive recurrent, \eqn{0} is an atom, and
#' the stationary mean waiting time equals \eqn{\lambda/(\mu(\mu-\lambda))}.
#' 
#' @return A numeric vector of length \code{n+1}, representing the waiting time of 
#' customer \eqn{i} arriving at time \eqn{T_i}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted. 
#' 
#' Asmussen, S. (1987). \emph{Applied Probability and Queues}. Springer N.Y. 
#' @seealso  \code{\link{gen_etarch}}, \code{\link{zi_inar_process}}.
#' @keywords "Queueing system"
#' @export
#' @examples 
#' queue = gen_mm1(100,1,2) 
#' plot(queue, type="l")
#' 
##
gen_mm1<-function(n,lambda,mu,out=NULL)
{
  n2=floor(n/2)+1
  U=-log(runif(n))/mu
  DT=-log(runif(n))/lambda
  if (is.loaded("boodd_genmm1_path")) {
    X <- .Call("boodd_genmm1_path", U, DT,
               if (is.null(out)) NULL else as.numeric(out),
               as.integer(n2), PACKAGE="boodd")
  } else {
    X=matrix(0,n+1,1)
    X[1]=0;
    if (is.null(out)) {
      for (i in 1:n)
      {
        X[i+1]=max(0,(X[i]+U[i]-DT[i]))
      }
    } else {
      for (i in 1:n)
      {
        X[i+1]=max(0,(X[i]+U[i]-DT[i]))
        if (i==n2) X[n2+1]=out
      }
    }
  }
  return(X)
}

##
# ------------------------------------------------------------------------
#
#  "gen_etarch(n,alpha1,alpha2,beta)" -- ETAR-ARCH -model
#
#
# ------------------------------------------------------------------------
##
#' @aliases gen_etarch
#' @title Generate an Exponential TAR-ARCH Process
#' @description Simulates an Exponential Threshold Autoregressive (ETAR)-ARCH process.
#' @param n An integer value; the length of the process to simulate.
#' @param alpha1 A numeric value; parameter of the process such that \eqn{|alpha1|<1}.
#' @param alpha2 A numeric value; parameter of the process driving the behaviour of the process
#' for small values of \code{x}. \eqn{|alpha1+alpha2|} may be bigger than 1.
#' @param beta A positive numeric value; parameter of the process driving the ARCH effect.
#' @details The ETAR-ARCH process is defined by the equation 
#' \deqn{X_{t+1} = \left(\alpha_1 + \alpha_2 \exp(-X_t^2)\right)X_t + \sqrt{1 + \beta X_t^2} Z_t}, 
#' where \eqn{Z_t} is an i.i.d. error sequence. 
#'
#' @return  A numeric vector of length \code{n+1}, containing the simulated values 
#' of the ETAR-ARCH process.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted. 
#' @seealso \code{\link{gen_mm1}}, \code{\link{zi_inar_process}}.
#' @keywords "Thresholds models" "Conditional heteroscedasticity"
#' @export
#' @examples 
#' etarch = gen_etarch(100,0.3,0.8,0.5) 
#' plot(etarch, type="l")
#' 
##
gen_etarch<-function(n,alpha1,alpha2,beta)
{
  #alpha1 should be small #alpha+alpha2 can be bigger  than 1
  #beta is positive
  Z=rnorm(n)
  if (is.loaded("boodd_genetarch_path")) {
    X <- .Call("boodd_genetarch_path", Z, as.numeric(alpha1),
               as.numeric(alpha2), as.numeric(beta), PACKAGE="boodd")
  } else {
    X=matrix(0,n+1,1)
    X[1]=0
    for (i in 1:n)
    {    X[i+1]=(alpha1+alpha2*exp(-X[i]^2))*X[i]+(1+beta*X[i]^2)^0.5*Z[i]}
  }
  return(X)
}

##
# ------------------------------------------------------------------------
#
#  "zi_inar_process(n, p, alpha, Y = 1, p2, lamb)" -- ZI-INAR(p) - process
#
#
# ------------------------------------------------------------------------
##
#' @aliases zi_inar_process
#' @title Generate a ZI-INAR Process
#' @description Simulates a zero-inflated Poisson distributed (ZI)-INAR(p) process. 
#' @param n A positive integer; the length of the simulated process.
#' @param p A positive integer; the order of the simulated process.
#' @param alpha A numeric vector whose components belong to the interval \eqn{(0,1)};
#'  parameters of the thinning operator (see details below). Only its first
#'  \code{p} components are used.
#' @param Y A non-negative integer; the initial value of the process, used for
#' \eqn{Y_0,\dots,Y_{1-p}}.
#' @param p2 A numeric value between \eqn{0} and \eqn{1}; parameter
#' of the Bernoulli distribution (see details below).
#' @param lamb A positive numeric value; parameter of the Poisson distribution (see details below).
#' @details The ZI-INAR process is defined by the equation 
#' \deqn{Y_t=\sum_{i=1}^p \alpha_i\circ Y_{t-i} +V_t, \qquad t\in \mathbb{Z},} 
#' where the so called thinning operator is defined as \deqn{\alpha\circ Y=\sum_{i=1}^Y Z_i,}
#'  where \eqn{\{Z_i\}_{i\in \mathcal{Z}}} is an i.i.d. sequence of random 
#'  variables with Bernoulli distribution with parameter \eqn{\alpha} with
#'  \eqn{\alpha_i\in[0,1]} for \eqn{i\in 1,\dots,p} and 
#'  independent of \eqn{Y}. Additionally, \eqn{\{V_t\}_{t\in \mathcal{Z}}}
#'   is an i.i.d. non-negative and integer valued sequence of random variables.
#'    
#'    Let \eqn{V} be a non-negative discrete random variable with parameters 
#'    \eqn{p2} and \eqn{\lambda}. We say that \eqn{V} follows a zero-inflated 
#'    distribution and we denote it by \eqn{V\sim ZI(p2,\lambda)}, if it can be expressed as 
#' \deqn{V=BU,\qquad \text{with }\qquad B \perp U,}
#' where \eqn{B} has Bernoulli distribution with mean \eqn{1-p2}, 
#' for \eqn{p2\in[0,1)} 
#' and \eqn{U} is a non-negative discrete valued random
#'  variable with finite variance and parameter vector \eqn{\lambda}. 
#'  We consider the zero-inflated Poisson distribution (ZI-INAR(\eqn{p})), 
#'  when \eqn{U} has Poisson distribution with mean \eqn{\lambda}.
#' @return  A numeric vector of length \code{n}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) - submitted.
#' 
#' Bertail, P., Medina-Garay, A., De Lima-Medina, F. and Jales, I. (2024). A
#' maximum likelihood and regenerative bootstrap approach for estimation and
#' forecasting of inar (p) processes with zero-inflated innovations. \emph{Statistics},
#'  \bold{58}, 336-363.
#'  
#' @seealso \code{\link{regenboot}}, \code{\link{gen_etarch}}, \code{\link{gen_mm1}}.
#' @keywords "ZI-INAR process generation" "Integer autoregressive process" "Zero-inflated"
#' @export
#' @examples 
#' X = zi_inar_process(70, 2, c(0.1,0.1), Y = 1, p2 = 0.2, lamb = 0.7)
#' plot(X, type="l")
##
# Y_t = alpha_1 o Y_{t-1} + ... + alpha_p o Y_{t-p} + V_t, where alpha o Y is a
# Binomial(Y, alpha) variable and V_t = B_t U_t (zero-inflated Poisson);
# Y is the common initial value Y_0 = ... = Y_{1-p}.
zi_inar_process <- function(n, p, alpha, Y = 1, p2, lamb){
  if ( (p%%1!=0) || (p<1)) {
    stop("Parameter 'p' must be a natural, possitive number.")}
  if ( length(alpha) < p) {
    stop("Parameter 'alpha' must have at least 'p' elements.")}
  if ( sum(alpha <0)+ sum(alpha>1)>0) {
    stop("Parameter 'alpha' must be a number between 0 and 1.")}
  if ( (Y%%1!=0) || (Y<0)) {
    stop("Parameter 'Y' must be a natural, positive number.")}
  if ( (p2 <0) || (p2>=1)) {
    stop("Parameter 'p2' must be a number between 0 and 1.")}
  if ( (lamb<0) ) {
    stop("Parameter 'lamb' must be possitive.")}
  # zero-inflated Poisson innovations V_t = B_t U_t
  U = rpois(n = n, lambda = lamb)
  B = rbinom(n, 1, 1-p2)
  V = U*B
  alpha <- alpha[seq_len(p)]
  res <- numeric(n)
  past <- rep(Y, p) # (Y_{t-1}, ..., Y_{t-p}), initial values equal to Y
  for (t in seq_len(n)) {
    # thinning: alpha_i o Y_{t-i} is Binomial(Y_{t-i}, alpha_i)
    res[t] <- sum(rbinom(p, past, alpha)) + V[t]
    past <- c(res[t], past)[seq_len(p)]
  }
  return(res)}
