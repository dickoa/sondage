#' Nearest Sampled Neighbors on the Spreading Variables
#'
#' For each unit of a sample, finds the nearest other sampled units on the
#' spreading variables, with the metric and the ties of the spatially
#' balanced samplers.
#'
#' @param spread A numeric matrix or data frame (N x d) of spreading
#'   variables, such as
#'   coordinates, or a numeric vector for d = 1, as passed to
#'   [balanced_wor()].
#' @param sample The sampled units, distinct indices into the rows of
#'   `spread`, such as `s$sample` of a design drawn without replacement
#'   (use `unique()` on a sample drawn with replacement).
#' @param k Number of nearest neighbors, a whole number from 1 to
#'   `length(sample) - 1` (default 3).
#'
#' @details
#' The neighbors of a sampled unit are the `k` nearest other sampled units,
#' plus every sampled unit at the same distance as the `k`-th, so a unit
#' can have more than `k` neighbors when distances tie. The unit itself is
#' not listed. This is the neighborhood of the local mean variance
#' estimator of \enc{Grafström}{Grafstrom} and Schelin (2014) for
#' spatially balanced samples.
#'
#' Distances are Euclidean on the columns of `spread` as given, the metric
#' of [balanced_wor()] with `method = "lpm2"` or `"scps"` and of
#' [sample_balance()]. sondage does not standardize `spread`, so rescale
#' the columns first when their units differ, and pass the same matrix to
#' the sampler and here. Two units tie when their squared distances,
#' computed by the samplers' function, are equal.
#'
#' The search uses a k-d tree over the sample, in O(n log n) expected time
#' for n sampled units and fixed `k`. Ties enlarge the output: a group of m
#' sampled units at one point lists all m (m - 1) pairs among them, so
#' output and time grow with the square of m.
#'
#' @return A data frame with one row per pair, ordered by the position of
#'   the unit in `sample`, then by distance, then by neighbor:
#'   \describe{
#'     \item{`unit`}{The sampled unit, an index into the rows of `spread`.}
#'     \item{`neighbor`}{One of its neighbors, an index into the rows of
#'       `spread`.}
#'     \item{`distance`}{The Euclidean distance between them.}
#'     \item{`rank`}{One plus the number of the unit's neighbors strictly
#'       nearer, so tied neighbors share a rank.}
#'   }
#'
#' @references
#' \enc{Grafström}{Grafstrom}, A. and Schelin, L. (2014). How to select
#'   representative samples. \emph{Scandinavian Journal of Statistics},
#'   41(2), 277-290. \doi{10.1111/sjos.12016}
#'
#' @seealso [balanced_wor()] for the spatially balanced samplers,
#'   [sample_balance()] for the spatial balance of a sample.
#'
#' @examples
#' set.seed(1)
#' N <- 200
#' coords <- cbind(runif(N), runif(N))
#' s <- balanced_wor(rep(20 / N, N), spread = coords, method = "lpm2")
#' nb <- spread_neighbors(coords, s$sample)
#' head(nb)
#'
#' # On a grid, ties make neighborhoods larger than k
#' grid <- as.matrix(expand.grid(x = 1:3, y = 1:3))
#' spread_neighbors(grid, 1:9, k = 1)[1:6, ]
#'
#' @export
spread_neighbors <- function(spread, sample, k = 3L) {
  if (!is.matrix(spread)) {
    # as.matrix() fails on NULL with an error of its own
    if (!is.numeric(spread) && !is.data.frame(spread)) {
      .abort("'spread' must be a numeric vector or matrix", call. = FALSE)
    }
    spread <- as.matrix(spread)
  }
  N <- nrow(spread)
  spread <- .check_cube_aux(spread, N, what = "spread")
  if (ncol(spread) == 0L) {
    .abort("'spread' must have at least one column", call. = FALSE)
  }
  ok <- is.numeric(sample) &&
    is.null(dim(sample)) &&
    !anyNA(sample) &&
    all(is.finite(sample)) &&
    all(sample == floor(sample)) &&
    all(sample >= 1 & sample <= N) &&
    !anyDuplicated(sample)
  if (!ok) {
    .abort(
      sprintf(
        "'sample' must hold distinct unit indices between 1 and nrow(spread) = %d",
        N
      ),
      call. = FALSE
    )
  }
  n <- length(sample)
  k <- .check_number(k, "k", integer = TRUE)
  if (k < 1L || k >= n) {
    .abort(
      sprintf(
        "'k' must be a whole number from 1 to length(sample) - 1 = %d",
        n - 1L
      ),
      call. = FALSE
    )
  }
  # One power of 2, set by the sampled rows (the only ones read), keeps
  # squared distances finite and nonzero
  spread <- .scale_spread(spread, rows = sample)
  e <- attr(spread, "exp2")
  attr(spread, "exp2") <- NULL
  res <- .Call(
    C_spread_neighbors,
    spread,
    as.integer(sample),
    as.integer(k)
  )
  data.frame(
    unit = res[[1L]],
    neighbor = res[[2L]],
    distance = .pow2(sqrt(res[[3L]]), e),
    rank = res[[4L]]
  )
}
