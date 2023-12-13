##
# ------------------------------------------------------------------------
#
#  "genMM1(n,lambda,mu)" -- Queuing system 
#
#
# ------------------------------------------------------------------------
##
#' @aliases genMM1
#' @title Generate the queuing system process.
#' @description Function to generate the queuing system process
#' @param n The length of the process
#' @param lambda The first parameter of the exponential distribution 
#' (look for a details below)
#' @param mu The second parameter of the exponential distribution
#' (look for a details below)
#' @details The queuing system is an example of the regenerative process. 
#' MM1 indicate that there is one person to who handles the queue. The queing 
#' process in this function has a following equation
#' \deqn{X_{t+1}=(X_t+U_t-V_t)^{+}},
#' where \deqn{U_t} and \deqn{V_t} has an exponential distribution with 
#' parameters lambda and mu respectively and the \deqn{(\cdot)^{+}} denotes that
#' if the value is negative we take 0, if not we keep the resulating value.
#' @return 1xn dimensional matrix with the simulated values of queuing system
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
#' @title Generate the ETAR-ARCH process.
#' @description Function to generate the ETAR-ARCH process.
#' @param n The length of the process.
#' @param alpha1 The parameter of the process (look for a details below), 
#' should be small.
#' @param alpha2 The parameter of the process (look for a details below), 
#' should be small.
#' @param beta a positive number and parameter of the process 
#' (look for a details below). 
#' @details The queuing system is an example of the regenerative process. 
#' The process can be express as follows
#' \deqn{X_{t+1}=\alpha_1+\alpha_2 \exp{-X_t^2}X_t+(1-\beta X_t^2)^{1/2}*Z_t}, 
#' where Z_t is an i.i.d. error sequence.
#' @return 1xn dimensional matrix with the simulated values of ETAR-ARCH system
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