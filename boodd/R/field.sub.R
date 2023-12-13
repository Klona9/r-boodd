
##
# ------------------------------------------------------------------------
#
# "field.sub(arr,func,blocklens,...)" --
#
# subsampling of discrete multidimensional random fields.
#
# ------------------------------------------------------------------------
##
#' @aliases field.sub
#' @title Field subsampling 
#' @description Subsampling of discrete multidimensional random fields.
#' @param arr the data array.
#' @param func the function to apply to each sample.
#' @param blocklens a scalar or a vector of block lengths.
#' @param ... optional additional arguments for the \code{func} function.
#' @details The \code{arr} argument is a multidimensional array (with at least
#'  two dimensions). The \code{blocklens} argument specifies the block lengths
#'  in all dimensions. If it is a scalar integer value, the same size is used
#'  for all dimensions, otherwise it must be an integer vector with as many
#'  elements as there are dimensions in the array.
#' @return The \code{fieldboot} function returns an object of class 
#' \code{boodd} (see \link{class.boodd}).
#' @references Patrice Bertail and Anna Dudek (2020), \emph{Bootstrap for 
#' Dependent Data, with an R package} (by Bernard Desgraupes and Karolina Marek).
#' @seealso \code{\link{fieldboot}}
#' @keywords bootstrap
#' @export
#' @examples 
#' \dontrun{
#' #set.seed(1)
#' ## 2-dims array
#' #dlens <- c(100,50)
#' #blens <- c(6,3)
#' #arr <- array(round(rnorm(prod(dlens)),2),dim=dlens)
#' #resu<-field.sub(arr,mean,blens)
#' #hist(resu,nclass=25)
#' #N=length(resu)
#' #lB=length(blens)
#' #conf=mean(arr)-(quantile(resu,c(0.025,0.975))-mean(arr))*sqrt(lB)/sqrt(N)
#' #conf[2:1]
#' #resb=fieldboot(arr,mean,B=1000,blens)
#' #}
##
field.sub <- function(arr,func,blocklens,...) {
  # Test the value returned by func
  y <- func(arr,...)
  if (!is.vector(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  
  # Data lengths n_1, n_2, ..., n_d
  dlens <- dim(arr)
  ndims <- length(dlens)
  if (ndims < 2) {
    stop("expected at least 2-dimensional array")
  }
  if (length(blocklens) == 1) {
    blocklens = rep(blocklens,ndims)
  }
  if (length(blocklens) != ndims) {
    stop("wrong number of block lengths")
  }
  if (any(blocklens > dlens)) {
    stop("block lengths must be less than data lengths in all dimensions")
  }
  if (any(blocklens <= 0)) {
    stop("block lengths must be positive")
  }
  
  # Block lengths b_1, b_2, ..., b_d
  blens <- blocklens
  last <- dlens-blens+1
  fulldims <- ((dlens-1)%/%blens +1)*blens
  
  # Array indices as string "1:n_1,1:n_2,...,1:n_d"
  indstr <- blockString(rep(1,ndims),dlens)
  
  # Build the tile indices (as strings) defining the covering
  # of the reconstructed array
  tiles <- blockTiles(blens,last)
  tnum <- length(tiles)
  
  # Initialize results 
  res <- matrix(nrow=tnum,ncol=len)
  
  # Initialize the new array (a slightly bigger array containing an
  # entire number of tiles that will be trimmed later)
  narr <- array(0,dim=fulldims)
  origs <- integer(ndims)
  
  
  for (j in 1:tnum) {
    tile <- tiles[j]
    
    # Apply the statistics to the rebuilt array (trimmed to the
    # original dimensions)
    resCmd <- paste0("res[",j,",] <- func(arr[",tile,"],...)")
    eval(parse(text=resCmd))
  }
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  return(res)
}

