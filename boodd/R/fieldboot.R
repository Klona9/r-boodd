##
# ------------------------------------------------------------------------
#
# "fieldboot(arr,func,B,length.block,method,...)" --
#
# Bootstrap of discrete multidimensional random fields.
#
# ------------------------------------------------------------------------
##
#' Block Bootstrap of Random Field
#' 
#' Performs a bootstrap analysis of multidimensional array representing a
#' random field on a lattice, using various block bootstrap methods such as
#' moving block, circular block, or nonoverlapping block bootstrap.
#' 
#' The \code{fieldboot} function resamples hyper-rectangles constructed using
#' either moving blocks, nonoverlapping blocks or circular blocks to construct
#' a bootstrap field of the same dimension as the original one. Then it applies
#' the specified \code{func} to bootstrap samples of the provided data array.
#' The \code{length.block} parameter determines the size of the blocks used in
#' the bootstrap method. The \code{method} parameter specifies the type of
#' block bootstrap to use. This function is useful for assessing the
#' variability and distribution properties of a statistic in the context of
#' random fields.
#' 
#' With \code{parallel = "multicore"} or \code{"snow"}, the evaluations of
#' \code{func} are distributed over \code{ncpus} processes. The bootstrap
#' samples are still generated in the main R session, so for a given seed the
#' result is the same as with \code{parallel = "no"}, whatever the number of
#' processes (provided \code{func} does not itself use random numbers).
#' Parallel computation is worthwhile only when \code{func} is expensive to
#' evaluate. With \code{"snow"}, the packages and global objects needed by
#' \code{func} must be available in the worker processes; see the Details of
#' \code{\link{boots}}.
#' 
#' @param arr A multidimensional real-valued array; it represents a random
#' field on a grid of dimension equal to dimension of the \code{arr}.
#' @param func The function applied to each bootstrap sample.
#' @param B A positive integer; the number of bootstrap samples.
#' @param length.block A positive integer or vector of integers; it specifies
#' the block lengths for blocks. If a scalar is provided, the same block length
#' is used for all dimensions.
#' @param ... Optional additional arguments for the \code{func} function.
#' @param method The method for array reconstruction: \itemize{ \item
#' \code{"movingblock"} - Moving Block Bootstrap, \item \code{"nonoverlapping"}
#' - Nonoverlapping Block Bootstrap, \item \code{"circular"} - Circular Block
#' Bootstrap (obtained by wrapping the field on the torus). Default is
#' \code{"movingblock"}. }
#' @param fast.random Logical. Default is \code{FALSE}. If \code{TRUE}, uses a
#' native random tile-fill path for 3D numeric arrays.
#' @param parallel A character string; the type of parallel computation used to
#' evaluate \code{func} on the bootstrap samples: \code{"no"} (default,
#' sequential), \code{"multicore"} (forked processes) or \code{"snow"} (a
#' socket cluster). \code{"snow"} works on all platforms; on Windows
#' \code{"multicore"} is replaced by \code{"snow"}. See Details.
#' @param ncpus A positive integer; the number of processes used in parallel
#' computation. Default is \code{getOption("boodd.ncpus", 1L)}.
#' @param cl An optional cluster created by
#' \code{\link[parallel]{makeCluster}}, used when \code{parallel = "snow"}. If
#' \code{NULL}, a cluster of \code{ncpus} local processes is created for the
#' duration of the call.
#' @return Returns an object of class \code{boodd}.
#' @seealso \code{\link{blockboot}}, \code{\link{jack_var_field}},
#' \code{\link{field_sub}}, \code{\link{fieldboot_p}}.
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
#' set.seed(123)
#' arr <- array(rnorm(1000), dim = c(10, 10, 10))
#' res <- fieldboot(arr, mean, B = 100, length.block = c(2, 2, 2))
#' plot(res)
#' }
#' 
#' @export
fieldboot <- function(arr,func,B,length.block,...,method=c("movingblock","nonoverlapping","circular"),fast.random=FALSE,
    parallel=c("no","multicore","snow"),
    ncpus=getOption("boodd.ncpus",1L),cl=NULL) {
  # Check the arguments
  .boodd_check_data(arr,"arr",array.ok=TRUE)
  .boodd_check_func(func)
  .boodd_check_count(B)
  .boodd_check_block(length.block,dim(arr),len=length(dim(arr)),strict=FALSE)
  parallel <- match.arg(parallel)
  # Test the value returned by func
  y <- func(arr,...)
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func,list(...),B,len,parallel,ncpus,cl)
  if (!is.null(pe)) on.exit(pe$close(),add=TRUE)
  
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
  movingLast <- dlens-blens+1
  nonoverlapStarts <- lapply(seq_len(ndims), function(k) {
    1 + blens[k] * (0:(dlens[k] %/% blens[k] - 1))
  })
  fulldims <- ((dlens-1)%/%blens +1)*blens
  
  # Build the tile indices defining the covering of the reconstructed array.
  tnum <- prod((dlens-1)%/%blens+1)
  tileStartValues <- lapply(seq_len(ndims), function(k) {
    blens[k]*(seq_len((dlens[k]-1)%/%blens[k]+1)-1)+1
  })
  tileStarts <- expand.grid(tileStartValues, KEEP.OUT.ATTRS=FALSE)
  if (ndims == 3L) {
    tileRanges1 <- lapply(tileStarts[[1L]], function(start) {
      start:(start+blens[1L]-1)
    })
    tileRanges2 <- lapply(tileStarts[[2L]], function(start) {
      start:(start+blens[2L]-1)
    })
    tileRanges3 <- lapply(tileStarts[[3L]], function(start) {
      start:(start+blens[3L]-1)
    })
    tileStart1 <- as.integer(tileStarts[[1L]])
    tileStart2 <- as.integer(tileStarts[[2L]])
    tileStart3 <- as.integer(tileStarts[[3L]])
  } else {
    tileRanges <- lapply(seq_len(tnum), function(j) {
      Map(function(start,len) start:(start+len-1),
          as.integer(tileStarts[j,]),blens)
    })
  }
  dataRanges <- lapply(dlens, seq_len)
  trimNeeded <- !all(fulldims == dlens)
  
  # Initialize the new array (a slightly bigger array containing an
  # entire number of tiles that will be trimmed later)
  narr <- array(0,dim=fulldims)
  origs <- integer(ndims)
  if (method[1] == "circular") {
    # Ensure circularity
    arr <- completeArray(arr,blens)
  }
  if (method[1] == "movingblock") {
    originRanges <- lapply(seq_len(ndims), function(k) {
      lapply(seq_len(movingLast[k]), function(start) start:(start+blens[k]-1))
    })
    originCounts <- movingLast
  } else if (method[1] == "nonoverlapping") {
    originRanges <- lapply(seq_len(ndims), function(k) {
      lapply(nonoverlapStarts[[k]], function(start) start:(start+blens[k]-1))
    })
    originCounts <- lengths(nonoverlapStarts)
  } else {
    originRanges <- lapply(seq_len(ndims), function(k) {
      lapply(seq_len(dlens[k]), function(start) start:(start+blens[k]-1))
    })
    originCounts <- dlens
  }
  blockRanges <- vector("list",ndims)
  if (ndims == 3L) {
    originRanges1 <- originRanges[[1L]]
    originRanges2 <- originRanges[[2L]]
    originRanges3 <- originRanges[[3L]]
    originStartValues1 <- as.integer(vapply(originRanges1, `[`, 1L, 1L))
    originStartValues2 <- as.integer(vapply(originRanges2, `[`, 1L, 1L))
    originStartValues3 <- as.integer(vapply(originRanges3, `[`, 1L, 1L))
    originCount1 <- originCounts[1L]
    originCount2 <- originCounts[2L]
    originCount3 <- originCounts[3L]
    useNative3D <- typeof(arr) == "double" && is.loaded("boodd_fill_tiles_3d")
    useNativeRandom3D <- isTRUE(fast.random) && useNative3D &&
      is.loaded("boodd_fill_tiles_3d_random")
    if (useNative3D) {
      blockStart1 <- integer(tnum)
      blockStart2 <- integer(tnum)
      blockStart3 <- integer(tnum)
      blens3 <- as.integer(blens)
    }
  }
  
  for (i in 1:B) {
    if (ndims == 3L && useNativeRandom3D) {
      narr <- .Call("boodd_fill_tiles_3d_random", narr, arr,
                    tileStart1, tileStart2, tileStart3,
                    originStartValues1, originStartValues2, originStartValues3,
                    blens3, PACKAGE="boodd")
    } else {
      for (j in 1:tnum) {
        if (ndims == 3L) {
          ind1 <- sample.int(originCount1,1)
          ind2 <- sample.int(originCount2,1)
          ind3 <- sample.int(originCount3,1)
          if (useNative3D) {
            blockStart1[j] <- originStartValues1[ind1]
            blockStart2[j] <- originStartValues2[ind2]
            blockStart3[j] <- originStartValues3[ind3]
          } else {
            blockRange1 <- originRanges1[[ind1]]
            blockRange2 <- originRanges2[[ind2]]
            blockRange3 <- originRanges3[[ind3]]
            narr[tileRanges1[[j]],tileRanges2[[j]],tileRanges3[[j]]] <-
              arr[blockRange1,blockRange2,blockRange3]
          }
        } else {
          # Draw a random block in the original array
          for (k in 1:ndims) {
            origin <- sample.int(originCounts[k],1)
            blockRanges[[k]] <- originRanges[[k]][[origin]]
          }
          block <- do.call("[", c(list(arr), blockRanges))
          narr <- do.call("[<-", c(list(narr), tileRanges[[j]],
                                   list(value=block)))
        }
      }
    }
    if (ndims == 3L && useNative3D && !useNativeRandom3D) {
      narr <- .Call("boodd_fill_tiles_3d", narr, arr,
                    tileStart1, tileStart2, tileStart3,
                    blockStart1, blockStart2, blockStart3, blens3,
                    PACKAGE="boodd")
    }
    
    # Apply the statistics to the rebuilt array (trimmed to the
    # original dimensions)
    if (!is.null(pe)) {
      pe$push(if (trimNeeded) do.call("[", c(list(narr), dataRanges)) else narr)
    } else if (trimNeeded) {
      res[i,] <- func(do.call("[", c(list(narr), dataRanges)),...)
    } else {
      res[i,] <- func(narr,...)
    }
  }
  if (!is.null(pe)) res <- pe$finish()
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- c("randomfield",method[1])
  attr(obj,"func") <- func
  return(obj)
}
