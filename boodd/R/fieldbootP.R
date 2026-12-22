
## 
# ------------------------------------------------------------------------
# 
# "fieldboot_p(arr,length.block,method)" --
# 
# return a bootstrap sample of the random field 
# ------------------------------------------------------------------------
##
#' Bootstrap Sample from the Random Field
#' 
#' Function returns a bootstrap sample of the random field on a lattice, using
#' various block bootstrap methods such as moving block, circular block, or
#' nonoverlapping block bootstrap.
#' 
#' In the case of random fields, the blocks \eqn{B_{i}}'s are random matrices
#' of size \code{length.block}. From the set of all blocks
#' \eqn{\mathcal{B}=\{B_{1},B_{2},\dots,B_{q}\},} we select randomly with
#' replacement blocks \eqn{B_{1}^{\ast},\dots,B_{l}^{\ast}} and bind them
#' together. The probability of choosing any block is \eqn{1/q}.
#' 
#' @param arr A multidimensional real-valued array; it represents a random
#' field on a grid of dimension equal to dimension of the \code{arr}.
#' @param length.block An integer or vector of integers; it specifies the block
#' lengths for blocks. If a scalar is provided, the same block length is used
#' for all dimensions.
#' @param method The method for array reconstruction: \itemize{ \item
#' \code{"movingblock"} - Moving Block Bootstrap, \item \code{"nonoverlapping"}
#' - Nonoverlapping Block Bootstrap, \item \code{"circular"} - Circular Block
#' Bootstrap (obtained by wrapping the field on the torus). Default is
#' \code{"movingblock"}. }
#' @param fast.random Logical. Default is \code{FALSE}. If \code{TRUE}, uses a
#' native random tile-fill path for numeric 2D and 3D arrays. This is an
#' explicit opt-in because it changes the fixed-seed random trajectory.
#' @return Returns a bootstrap sample of given \code{arr}.
#' @seealso \code{\link{blockboot}}, \code{\link{jack_var_field}},
#' \code{\link{field_sub}}, \code{\link{fieldboot}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P.  Politis, D. N. Rhomari, N. (2000). Subsampling continuous
#' parameter random fields and a Bernstein inequality, \emph{Statistics},
#' \bold{33}, 367-392.
#' 
#' Nordman, D.J.  Lahiri, S.N.(2004). On optimal spatial subsample size for
#' variance estimation, \emph{The Annals of Statistics}, \bold{32}, 1981-2027.
#' 
#' Politis, D.N. Romano, J.P. (1993). Nonparametric Resampling for Homogeneous
#' Strong Mixing Random Fields, \emph{J. Multivar. Anal.}, \bold{47}, 301-328.
#' @keywords "Bootstrap" "Random fields"
#' @examples
#' 
#' \donttest{
#' if (requireNamespace("geoR", quietly = TRUE)) {
#'   N=10
#'   n=N^2
#'   sim <- geoR::grf(n, grid="reg", cov.pars=c(1, .25), nsim=1)
#'   image(sim)
#'   arr=array(sim$data,dim=c(N,N))
#'   mb=fieldboot_p(arr,length.block=c(2,2),method="movingblock")
#'   simb=sim
#'   simb$data=as.vector(mb)
#'   image(simb)
#' }
#' }
#' 
#' @export

fieldboot_p <- function(arr,length.block,method=c("movingblock","nonoverlapping","circular"),fast.random=FALSE) {
  # Check the arguments
  .boodd_check_data(arr,"arr",array.ok=TRUE)
  .boodd_check_block(length.block,dim(arr),len=length(dim(arr)),strict=FALSE)
  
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

  useNativeRandom <- isTRUE(fast.random) && is.numeric(arr) &&
    ndims %in% c(2L, 3L) && is.loaded("boodd_fieldbootP_random_fill")
  if (useNativeRandom) {
    return(.Call("boodd_fieldbootP_random_fill", narr, arr,
                 as.integer(dlens), as.integer(blens),
                 as.integer(match(method[1], c("movingblock",
                                               "nonoverlapping",
                                               "circular"))),
                 PACKAGE = "boodd"))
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
