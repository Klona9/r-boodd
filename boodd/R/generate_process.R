##
# ------------------------------------------------------------------------
#
#  "genMM1(n,lambda,mu)" -- Queuing system 
#
#
# ------------------------------------------------------------------------
##
#' @aliases genMM1
#' @title Generate an M/M/1 Queue Process
#' @description Simulates an M/M/1 queue process for a given number of time steps.
#'  The M/M/1 queue is a single-server queue with Poisson arrivals and 
#'  exponential service times.
#' @param n Length of the process to simulate.
#' @param lambda Rate parameter for the Poisson arrival process (arrival rate).
#' @param mu Rate parameter for the exponential service times (service rate).
#' @details The M/M/1 queue is represented by the equation 
#' \deqn{\(X_{t+1} = \max(0, (X_t + U_t - V_t))\)},
#' where \(U_t\) and \(V_t\) are exponentially distributed random variables with 
#' parameters \code{lambda} and \code{mu}, respectively. 
#' 
#' @return A numeric vector of length n+1, representing the number of customers 
#' in the queue at each time step.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{regenboot}}
#' @keywords Simulations
#' @export
#' @examples 
#' \dontrun{
#' #queue = genMM1(50,1,2) 
#' #regenboot(queue, mean, 100)
#' #}
##
genMM1<-function(n,lambda,mu)
{
  X=matrix(0,n+1,1)
  X[1]=0;
  U=-log(runif(n))/mu
  DT=-log(runif(n))/lambda
  for (i in 1:n)
  {
    X[i+1]=max(0,(X[i]+U[i]-DT[i]))
  }
  return(X)
}


##
# ------------------------------------------------------------------------
#
#  "genETARCH(n,alpha1,alpha2,beta)" -- ETAR-ARCH -model
#
#
# ------------------------------------------------------------------------
##
#' @aliases genETARCH
#' @title Generate an Exponential TAR-ARCH Process
#' @description Simulates an Exponential TAR (ETAR)-ARCH process for a given
#'  number of time steps.
#' @param n Length of the process to simulate.
#' @param alpha1 A parameter of the process, should be small.
#' @param alpha2 A parameter of the process, should be small.
#' @param beta A positive parameter of the process.
#' @details TThe ETAR-ARCH process is defined by the equation 
#' \deqn{\(X_{t+1} = \alpha_1 + \alpha_2 \exp(-X_t^2)X_t + \sqrt{1 + \beta X_t^2} Z_t\)}, 
#' where \(Z_t\) is an i.i.d. error sequence. The parameters 
#' \code{alpha1}, \code{alpha2}, and \code{beta} influence the dynamics of the process.
#'
#' @return  A numeric vector of length n+1, representing the simulated values 
#' of the ETAR-ARCH process.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{regenboot}}
#' @keywords Simulations
#' @export
#' @examples 
#' \dontrun{
#' #etarch = genETARCH(100,0.3,0.8,0.5) 
#' #regenboot(etarch, mean, 100)
#' #}
##
genETARCH<-function(n,alpha1,alpha2,beta)
{
  #alpha1 should be small #alpha+alpha2 can be bigger  than 1
  #beta is positive
  X=matrix(0,n+1,1)
  X[1]=0
  Z=rnorm(n)
  for (i in 1:n)
  {    X[i+1]=(alpha1+alpha2*exp(-X[i]^2))*X[i]+(1+beta*X[i]^2)^0.5*Z[i]}
  return(X)
}