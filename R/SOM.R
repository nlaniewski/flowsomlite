#' @title Build a Self-Organizing Map (SOM)
#'
#' @param data  Matrix containing training data.
#' @param xdim  Integer -- default `10`; width of the grid.
#' @param ydim  Integer -- default `10`; hight of the grid.
#' @param rlen  Integer -- default `10`; number of times to loop over the training data for each MST.
#' @param alpha Length-2 numeric vector -- default `c(0.05, 0.01)`; start and end learning rate.
#' @param radius Start and end radius.
#' @param distf Integer, one of 1:4 -- default `2`; distance function (`1` = 'manhattan', `2` = 'euclidean', `3` = 'chebyshev',
#'              `4` = 'cosine').
#' @param map Logical -- default `FALSE`; if `TRUE`, `data` is mapped to the SOM.
#' @param seed.val a single value, interpreted as an integer -- default `1337`; sets the RNG state for reproducible results.
#'
#' @return A list containing all parameter settings and results.
#'
#' @references This code is strongly based on the \code{kohonen} package.
#'             R. Wehrens and L.M.C. Buydens, Self- and Super-organising Maps
#'             in R: the kohonen package J. Stat. Softw., 21(5), 2007
#' @useDynLib flowsomlite, .registration = TRUE
#' @export
#'
#' @examples
#'
#' fs <- readRDS(system.file("extdata", "HD2322_SEB_flowstate.rds", package = "flowsomlite"))
#'
#' dims <- c('CD3', 'CD4', 'CD8a', 'CD56')
#'
#' fsom <- SOM(
#' data = as.matrix(as.data.frame(fs$data)[, dims])
#' )
#'
#' # historic digest
#' #digest::digest(apply(fsom$codes,2,digest::digest))
#' #"6fa0b09ebbe6bd350b58a98be1ba64ae"
SOM <- function (
    data,
    xdim = 10,
    ydim = 10,
    rlen = 10,
    alpha = c(0.05, 0.01),
    radius = stats::quantile(nhbrdist, 0.67) * c(1, 0),
    distf = 2,
    map = FALSE,
    seed.val = 1337
) {
  ##
  if (is.null(colnames(data))) {
    colnames(data) <- as.character(seq_len(ncol(data)))
  }
  ## initialize the grid
  grid <- expand.grid(seq_len(xdim), seq_len(ydim))
  nCodes <- nrow(grid)
  set.seed(seed.val)
  codes <- data[sample(seq_len(nrow(data)), nCodes, replace = FALSE), , drop = FALSE]

  ## initialize the neighborhood
  nhbrdist <- as.matrix(stats::dist(grid, method = "maximum"))

  ## compute the SOM using complied C code
  res <- .C(
    "C_SOM",
    data = as.double(data),
    codes = as.double(codes),
    nhbrdist = as.double(nhbrdist),
    alpha = as.double(alpha),
    radius = as.double(radius),
    xdists = double(nCodes),
    n = as.integer(nrow(data)),
    px = as.integer(ncol(data)),
    ncodes = as.integer(nCodes),
    rlen = as.integer(rlen),
    distf = as.integer(distf)
  )

  codes <- matrix(res$codes, nrow(codes), ncol(codes))
  colnames(codes) <- colnames(data)

  if (map) {
    mapping <- MapDataToCodes(codes, data)
  } else {
    mapping <- NULL
  }

  return(
    list(
      xdim = xdim,
      ydim = ydim,
      rlen = rlen,
      alpha = alpha,
      radius = radius,
      distf = distf,
      grid = grid,
      codes = codes,
      mapping = mapping,
      nNodes = nCodes
    )
  )
}

#' @title Map test data to training data
#
#' @param codes matrix; `[['codes']]` (named list component) from the return of [SOM].
#' @param newdata Matrix containing test data.
#' @param distf Integer, one of 1:4 -- default `2`; distance function (`1` = 'manhattan', `2` = 'euclidean', `3` = 'chebyshev',
#'              `4` = 'cosine').
#'
#' @return A 2-column matrix containing nearest-node id and distance-from-center for each data point in `newdata`.
#' @export
#'
#' @examples
#'
#' fs <- readRDS(system.file("extdata", "HD2322_SEB_flowstate.rds", package = "flowsomlite"))
#'
#' dims <- c('CD3', 'CD4', 'CD8a', 'CD56')
#'
#' fsom <- SOM(
#' data = as.matrix(as.data.frame(fs$data)[, dims]),
#' map = TRUE
#' )
#' res1 <- fsom$mapping
#'
#' res2 <- MapDataToCodes(
#' codes = fsom$codes,
#' newdata = as.matrix(as.data.frame(fs$data[,-45]))
#' )
#'
#' all(res1 == res2)
#'
MapDataToCodes <- function (codes, newdata, distf = 2) {

  nnCodes <- .C(
    "C_mapDataToCodes",
    as.double(newdata[, colnames(codes)]),
    as.double(codes),
    as.integer(nrow(codes)),
    as.integer(nrow(newdata)),
    as.integer(ncol(codes)),
    nnCodes = integer(nrow(newdata)),
    nnDists = double(nrow(newdata)),
    distf = as.integer(distf)
  )
  return(cbind(nnCodes$nnCodes, nnCodes$nnDists))
}
