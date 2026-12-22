##
# ------------------------------------------------------------------------
#
# "regenboot(x,func,B,...,atom,s=mean(x),eps)" --
#
# Regenerative bootstrap for Markov chains.
#
# ------------------------------------------------------------------------
##
#' Regenerative and Approximative Regenerative Block Bootstrap.
#' 
#' Performs regenerative block bootstrap and approximately regenerative block
#' bootstrap on a Markov chain, either in the atomic case or in the general
#' Harris case.
#' 
#' This function \code{regenboot} implements two different kinds of
#' regenerative bootstrap: \itemize{ \item \emph{A regenerative block
#' bootstrap} used for atomic Markov chains. \item \emph{An approximate
#' regenerative block bootstrap} used to bootstrap Harris recurrent Markov
#' chains based on a given small set of the form \eqn{[s-eps,s+eps]} where
#' \emph{s} is the center and \emph{eps} the radius. }
#' 
#' One must specify either the \code{atom} argument or the \code{small}
#' argument. In the first case, \code{atom} is the state used to split the
#' Markov chain into blocks ending with the atom. In the second case,
#' \code{small} is an object of class \code{smallEnsemble} representing the
#' small ensemble. Such objects are typically obtained using the
#' \code{find_best_epsilon} function but may also be constructed manually using
#' the \code{small_ensemble} function.
#' 
#' The optional \code{fast.random = TRUE} mode is available only for the atomic
#' case. It is intended for simulations where distributional equivalence is
#' more important than reproducing the same bootstrap sample obtained with the
#' default implementation and the same seed.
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
#' @param x A numeric vector representing a Markov process.
#' @param func The function to apply to each sample.
#' @param B A positive integer; the number of bootstrap replications.
#' @param ... Optional additional arguments for the \code{func} function. Their names must differ from the names of the other arguments of \code{regenboot} and must not be abbreviations of them (for instance, \code{plot = FALSE} would be matched to the argument \code{plot}).
#' @param atom A numeric value or a string; an atom of the Markov chain in the
#' atomic case.
#' @param small An object of class \code{\link{small_ensemble}}. It can be
#' created optimally using the function \code{\link{find_best_epsilon}}.
#' @param s A real number specifying the center of the small set. Default is
#' the median of \code{x}.
#' @param plot Logical. If \code{TRUE} then the function returns a plot of the
#' time series with the approximative regenerative blocks. Does not plot
#' anything in the atomic case. Default is \code{FALSE}.
#' @param moon A positive integer. Default is length of \code{x}. \code{moon}
#' should be smaller than the length of \code{x}, then it creates bootstrap
#' samples of size \code{moon}: the statistic is computed on the first
#' \code{moon} observations of each regenerative pseudo-trajectory (m out of n
#' regenerative bootstrap), both in the atomic and in the small set case.
#' @param fast.random Logical. Default is \code{FALSE}. In the atomic case,
#' \code{TRUE} uses a faster native block-drawing path. This changes the random
#' number stream for a fixed seed compared with the default path, but targets
#' the same bootstrap distribution.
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
#' @param plotIt Former name of the argument \code{plot} (deprecated, still
#' accepted with a warning).
#' @return Returns an object of class \code{boodd}.
#' @seealso \code{\link{boots}}, \code{\link{blockboot}},
#' \code{\link{plot.boodd}}, \code{\link{confint.boodd}},
#' \code{\link{find_best_epsilon}},\code{\link{small_ensemble}}.
#' @references Bertail, P. and Dudek, A. (2025). \emph{Bootstrap for Dependent
#' Data, with an R package} (by Bernard Desgraupes and Karolina Łukasiewicz) -
#' submitted.
#' 
#' Bertail, P., Clémençon, S. (2006a). Regenerative Block Bootstrap for Markov
#' Chains. \emph{Bernoulli}, \bold{12}, 689-712.
#' 
#' Bertail, P. and Clémençon, S. (2006b). Regeneration-based statistics for
#' Harris recurrent Markov chains. \emph{Lecture notes in Statistics}, vol.
#' \bold{187}, pp. 1-54, Springer.
#' 
#' Radulović, D. (2004). Renewal type bootstrap for Markov chains. \emph{Test},
#' \bold{13}, 147-192.
#' @keywords "Approximative "Atom" "Markov "Regenerative "Small Block Bootstrap" Regenerative chain" set"
#' @examples
#' 
#' \donttest{
#' B <- 299
#' n <- 200
#' 
#' # Atomic Bootstrap
#' acgt <- c("A","C","G","T")
#' probs <- c(.3,.1,.3,.3)
#' atom <- "C"
#' set.seed(1)
#' x <- sample(acgt,n,prob=probs,repl=TRUE)
#' propAtom <- function(x) {
#'   tbl <- as.vector(table(x))
#'   prop <- tbl[3]/length(x)
#'    return(prop)
#' }
#' boo <- regenboot(x,propAtom,B,atom=atom)
#' plot(boo)
#' 
#' # Approximate regenerative bootstrap with estimated small set
#' ar <- arima.sim(list(c(1,0,0),ar=0.6),n=500)
#' # Find the small ensemble with the largest number of regenerations
#' sm <- find_best_epsilon(ar,s=0,plot=TRUE)
#' # Approximate regenerative bootstrap of the mean
#' rboo <- regenboot(ar,mean,small=sm,B=999, plot=TRUE)
#' # Plot the corresponding bootstrap distribution
#' plot(rboo)
#' # Compute the bootstrap percentile confidence interval
#' confint(rboo)
#' }
#' 
#' @export
##
regenboot <- function(x,func,B,...,atom,small=NULL,s=median(x),plot=FALSE,moon=length(x),fast.random=FALSE,
                      parallel=c("no","multicore","snow"),
                      ncpus=getOption("boodd.ncpus",1L),cl=NULL, plotIt) {
  # Former argument names (deprecated) are still accepted
  if (!missing(plotIt)) { .boodd_deprecated_arg("plotIt", "plot"); plot <- plotIt }
  plotIt <- plot
  # Check the arguments
  .boodd_check_data(x,numeric=missing(atom))
  .boodd_check_func(func)
  .boodd_check_count(B)
  parallel <- match.arg(parallel)
  # Test the value returned by func
  y <- func(x,...)
  if (!is.vector(y) || is.list(y)) {
    stop("Function 'func' must return a vector")
  }
  len <- length(y)
  cnames <- names(y)
  
  if (!missing(atom)) {
    # This is the atomic case
    res <- regenboot.atom(x,func,B,...,atom=atom,moon_len=moon,
                          fast.random=fast.random,
                          parallel=parallel,ncpus=ncpus,cl=cl)
  } else {
    if (is.null(small)) {
      small <- find_best_epsilon(x,s)
    }
    res <- regenboot.smallEnsemble(x,func,B,...,small=small,moon_len=moon,plotIt=plotIt,
                                   parallel=parallel,ncpus=ncpus,cl=cl)
  }
  
  if (len == 1) {
    res <- as.vector(res)
  } else if (!is.null(cnames)) {
    colnames(res) <- cnames
  }
  obj <- list(s=res,Tn=y)
  class(obj) <- "boodd"
  attr(obj,"kind") <- "regenerative"
  attr(obj,"func") <- func
  return(obj)
}


##
# ------------------------------------------------------------------------
#
# "regenboot.atom <- function(x,func,B,...,atom,moon_len)" --
#
# Atomic regenerative bootstrap for finite states Markov chains.
#
# ------------------------------------------------------------------------
##
# The internal arguments follow ..., so that the arguments of 'func' given
# through the ... of regenboot() (e.g. 'm' of ftrunc) are not captured by them
regenboot.atom <- function(x,func,B,...,atom,moon_len=length(x),fast.random=FALSE,
                           parallel="no",ncpus=1L,cl=NULL) {
  n <- length(x)
  
  if (moon_len>n)  {
    stop(" moon size must be much smaller than n")
  }
  if (length(atom) != 1) {
    stop("atom must be a single value")
  }
  if ( !(atom %in% x) ) {
    stop("atom must be an element of x")
  }
  n <- length(x)
  y <- func(x,...)
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func,list(...),B,len,parallel,ncpus,cl)
  if (!is.null(pe)) on.exit(pe$close(),add=TRUE)
  idx <- which(x==atom)
  li <- length(idx)
  starts <- idx+1
  lens <- diff(c(idx,n))
  # Drop the last block, either because it is incomplete or because it is
  # past the last position
  nb <- li - 1
  useNativeFill <- typeof(x) %in% c("double","integer","logical","character",
                                    "complex","raw") &&
    is.loaded("boodd_regen_atom_fill")
  if (!useNativeFill) {
    blocks <- lapply(seq_len(nb), function(bi) {
      start <- starts[bi]
      x[start:(start+lens[bi]-1)]
    })
  }
  starts <- as.integer(starts)
  lens <- as.integer(lens)
  maxDraws <- n
  draws <- integer(maxDraws)
  nx <- vector(typeof(x), n+max(lens)-1)
  keep <- seq_len(moon_len)
  useNativeDrawFill <- isTRUE(fast.random) && useNativeFill &&
    is.loaded("boodd_regen_atom_draw_fill")
  
  for (i in 1:B) {
    if (useNativeDrawFill) {
      nx <- .Call("boodd_regen_atom_draw_fill", nx, x, starts, lens, n,
                  PACKAGE="boodd")
    } else {
      tot <- 0
      pos <- 1
      drawCount <- 0L
      while (pos <= n) {
        # Draw a block
        bi <- sample.int(nb,1)
        drawCount <- drawCount + 1L
        draws[drawCount] <- bi
        len <- lens[bi]
        if (!useNativeFill) {
          nx[pos:(pos+len-1)] <- blocks[[bi]]
        }
        pos <- pos + len
      }
    }
    if (useNativeFill && !useNativeDrawFill) {
      nx <- .Call("boodd_regen_atom_fill", nx, x, starts, lens,
                  draws[seq_len(drawCount)], PACKAGE="boodd")
    }
    if (is.null(pe)) res[i,] <- func(nx[keep],...) else pe$push(nx[keep])
  }
  if (!is.null(pe)) res <- pe$finish()
  
  return(res)
}


##
# ------------------------------------------------------------------------
#
# "regenboot.smallEnsemble <- function(x,func,B,...,small,moon_len)" --
#
# Small ensemble regenerative bootstrap for homogeneous Markov chains.
#
# ------------------------------------------------------------------------
##
regenboot.smallEnsemble <- function(x,func,B,...,small,moon_len=length(x),plotIt=FALSE,
                                    parallel="no",ncpus=1L,cl=NULL) {
  
  n=length(x)
  if (moon_len>n)  {
    stop("moon size must be much smaller than n")
  }
  
  if (class(small)[1] != "smallEnsemble") {
    stop("expecting an object of class 'smallEnsemble'.")
  }
  
  y <- func(x,...)
  len <- length(y)
  res <- matrix(nrow=B,ncol=len)
  pe <- .boodd_par_eval(func,list(...),B,len,parallel,ncpus,cl)
  if (!is.null(pe)) on.exit(pe$close(),add=TRUE)
  
  s <- small$s
  eps <- small$epsilon
  delta <- small$delta
  p_XiXip1 <- small$trans
  
  # Find indices of pairs (X_i,X_{i+1}) belonging to the small ensemble
  isInSmall <- (x[1:(n-1)]>=s-eps)*(x[1:(n-1)]<=s+eps)*(x[2:n]>=s-eps)*(x[2:n]<=s+eps)
  
  # Compute the Bernoulli parameter if (X_i,X_{i+1}) \in S
  prob_regen <- delta*isInSmall/p_XiXip1
  
  # Simulate the Bernoulli drawing
  regen <- c((prob_regen>runif(n-1)),0)
  
  # Build the partition in blocks (ignoring first and last blocks)
  blocknums <- cumsum(c(0,regen[1:(n-1)]))
  if (regen[n-1]==1) {
    nb <- max(blocknums)
  } else {
    nb <- max(blocknums)-1
  }
  # S: start index of block - L: block length
  S <- numeric(nb)
  L <- numeric(nb)
  block_indices <- split(seq_along(blocknums), blocknums)
  for (i in 1:nb) {
    idx <- block_indices[[as.character(i)]]
    S[i] <- idx[1]
    L[i] <- length(idx)
  }
  useNativeFill <- typeof(x) == "double" && is.loaded("boodd_regen_atom_fill")
  if (!useNativeFill) {
    blocks <- lapply(seq_len(nb), function(bi) {
      start <- S[bi]
      x[start:(start+L[bi]-1)]
    })
  }
  S <- as.integer(S)
  L <- as.integer(L)
  draws <- integer(n)
  
  # Bootstrap now
  nx <- numeric(n+max(L)-1)
  # The statistic is computed on the first m (moon) observations of each
  # pseudo-trajectory, as in the atomic case (it used n-1 observations before
  # and moon truncated the number of replicates instead).
  keep <- seq_len(moon_len)
  for (i in 1:B) {
    tot <- 0
    pos <- 1
    drawCount <- 0L
    while (pos <= n) {
      # Draw a block
      bi <- sample.int(nb,1)
      drawCount <- drawCount + 1L
      draws[drawCount] <- bi
      len <- L[bi]
      if (!useNativeFill) {
        nx[pos:(pos+len-1)] <- blocks[[bi]]
      }
      pos <- pos + len
    }
    if (useNativeFill) {
      nx <- .Call("boodd_regen_atom_fill", nx, x, S, L,
                  draws[seq_len(drawCount)], PACKAGE="boodd")
    }
    if (is.null(pe)) res[i,] <- func(nx[keep],...) else pe$push(nx[keep])
  }
  if (!is.null(pe)) res <- pe$finish()
  
  if (plotIt) {
    # Display the series
    plot(x,type="l",col="gray",xlab="",ylab="x",pch=16,main="(a)RBB Blocks")
    abline(h=s,col="gray")
    abline(h=c(s-eps,s+eps),lty=2,col="red")
    
    #  Draw the blocks
    for (i in 1:nb) {
      b <- S[i]
      l <- L[i]
      lines(b:(b+l),x[b:(b+l)],col=i)
      abline(v=b,lty=3,col="blue")
    }
  }
  return(res)
}
