
## 
# ------------------------------------------------------------------------
# 
# "fieldbootP(arr,length.block,method)" --
# 
# return a bootstrap sample of the random field 
# ------------------------------------------------------------------------
##
#' @aliases fieldbootP
#' @title Bootstrap sample of the random field
#' @description Function returns a bootstrap sample of the random field using 
#' various block bootstrap methods such as Moving Block, Circular Block, or 
#' Nonoverlapping Block Bootstrap.
#' @param arr The data array, a multidimensional array representing the discrete 
#' random field.
#' @param length.block A scalar or a vector of block lengths for the bootstrap.
#' @param method The method for array reconstruction, either \code{movingblock}, 
#' \code{nonoverlapping}, or \code{circular}. Default is \code{movingblock}.
#' @details In the case of random fields, the blocks \eqn{B_{i}}'s are random matrices of size
#' \eqn{(p,b)}. From the set \eqn{\mathcal{B}=\{B_{1},B_{2},\dots,B_{q}\},} we select
#' randomly with replacement blocks \eqn{B_{1}^{\ast},\dots,B_{l}^{\ast}}. The
#' probability of choosing any block is \eqn{1/q]}.
#' @return Returns a bootstrap sample of given \code{arr}.
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' 
#' P. Bertail, D. N. Politis, N. Rhomari (2000). Subsampling continuous 
#' parameter random fields and a Bernstein inequality,  \emph{Statistics}, 
#' 33(4), 367-392.
#' 
#' D.J. Nordman, S.N. Lahiri (2004). On optimal spatial subsample size for 
#' variance estimation, \emph{The Annals of Statistics}, 32(5), 1981-2027.
#' 
#' D.N.Politis, J.P.Romano (1993). Nonparametric Resampling for Homogeneous 
#' Strong Mixing Random Fields, \emph{J. Multivar. Anal.}, 47(2),   301-328.
#' 
#' D.N.Politis, J.P.Romano (1994). Large Sample Confidence Regions Based on 
#' Subsamples under Minimal Assumptions,  \emph{Ann. Statist.}, 22(4), 2031-2050.
#' 

#' @seealso \code{\link{fieldboot}}, \code{\link{field.sub}}
#' @keywords bootstrap, random fields
#' @export
#' @examples 
#' \dontrun{
#' set.seed(123)
#' arr <- array(rnorm(1000), dim = c(10, 10, 10))
#' res <- fieldbootP(arr, length.block = c(2, 2, 2), method='circular')
#' print(res)
#' }

fieldbootP <- function(arr,length.block,method=c("movingblock","nonoverlapping","circular")) {
  
  # Data lengths n_1, n_2, ..., n_d
  dlens <- dim(arr)
  ndims <- length(dlens)
  if (ndims < 2) {
    stop("expected at least 2-dimensional array")
  }
  if (length(length.block) == 1) {
    length.block = rep(length.block,ndims)
  }
  if (length(length.block) != ndims) {
    stop("wrong number of block lengths")
  }
  if (any(length.block > dlens)) {
    stop("block lengths must be less than data lengths in all dimensions")
  }
  if (any(length.block <= 0)) {
    stop("block lengths must be positive")
  }
  method <- match.arg(method)
  # Block lengths b_1, b_2, ..., b_d
  blens <- length.block
  last <- dlens-blens+1
  fulldims <- ((dlens-1)%/%blens +1)*blens
  
  # Array indices as string "1:n_1,1:n_2,...,1:n_d"
  indstr <- blockString(rep(1,ndims),dlens)
  
  # Build the tile indices (as strings) defining the covering
  # of the reconstructed array
  tiles <- blockTiles(blens,dlens)
  tnum <- length(tiles)
  
  # Initialize the new array (a slightly bigger array containing an 
  # entire number of tiles that will be trimmed later)
  narr <- array(0,dim=fulldims)
  origs <- integer(ndims)
  if (method[1] == "circular") {
    # Ensure circularity
    arr <- completeArray(arr,blens)	
  }
  
  for (j in 1:tnum) {
    tile <- tiles[j]
    
    # Draw a random block in the original array
    for (k in 1:ndims) {
      if (method[1] == "movingblock") {
        last <- dlens[k]-blens[k]+1
        origs[k] <- sample(1:last,1)
      } else if (method[1] == "nonoverlapping") {
        origs[k] <- sample(1+blens[k]*(0:(dlens[k]%/%blens[k]-1)),1)
      } else if (method[1] == "circular") {
        last <- dlens[k]
        origs[k] <- sample(1:last,1)
      }  
    }
    rndblock <- blockString(origs,blens)
    
    # Build the command string
    cmd <- paste0("narr[",tile,"] <- ","arr[",rndblock,"]")
    # Eval the command
    eval(parse(text=cmd))
  }		
  return(narr)
}
