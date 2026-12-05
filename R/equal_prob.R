#' Equal Probability Sampling Without Replacement
#'
#' Draws a sample with equal inclusion probabilities, without replacement.
#'
#' @param N Population size (positive integer).
#' @param n Sample size. For `"srs"` and `"systematic"`, a positive
#'   integer not exceeding `N` (exact realized size). For `"bernoulli"`,
#'   a non-negative number (not required to be an integer) interpreted
#'   as the expected sample size, and `p = n / N` is used as the
#'   selection probability.
#' @param method The sampling method:
#'   \describe{
#'     \item{`"srs"`}{Simple Random Sampling. Each possible sample of size n
#'       has equal probability. Fixed sample size. Supports `prn`.}
#'     \item{`"systematic"`}{Systematic sampling with interval `k = N/n`.
#'       A random start is drawn from `(0, k]`. Fixed sample size.
#'       Implicit stratification based on unit ordering.}
#'     \item{`"bernoulli"`}{Bernoulli sampling. Each unit selected
#'       independently with probability `p = n/N`. Random sample size.
#'       Note: the realized sample size varies across draws. Supports
#'       `prn`.}
#'   }
#' @param nrep Number of replicate samples (default 1). When `nrep > 1`,
#'   `$sample` holds a matrix (fixed-size) or list (random-size) of all
#'   replicates. The design object and all generics remain usable.
#' @param prn Optional vector of permanent random numbers (length N,
#'   values in the open interval (0, 1)) for sample coordination.
#'   Supported by `"srs"` and `"bernoulli"`. With `"srs"`, the sample is
#'   the `n` units with the smallest values, listed in increasing index
#'   order, so samples drawn with the same PRNs are nested in `n`, and a
#'   sample drawn with `1 - prn` shares no unit with one drawn with `prn`
#'   when the two sizes sum to at most `N` and the values are distinct. The
#'   design is simple random sampling when the PRNs are independent
#'   uniform draws, by the random sort procedure of \enc{Tillé}{Tille}
#'   (2006, Section 4.4.6), and keeping the PRNs from one draw to the next
#'   gives the sequential simple random sampling described by Ohlsson
#'   (1995). Tied
#'   values at the boundary go to the smallest index
#'   with `prn` and with `1 - prn` alike, so ties can put a unit in both
#'   samples. Cannot be used with `nrep > 1` (identical PRN would produce
#'   identical replicates).
#' @param ... Reserved for extensions. Built-in methods currently take no
#'   additional arguments.
#'
#' @return An object of class `c("equal_prob", "wor", "sondage_sample")`.
#'   When `nrep = 1`, `$sample` is an integer vector. When `nrep > 1`,
#'   `$sample` is a matrix (n x nrep) for fixed-size methods, or a list
#'   of integer vectors of varying lengths for `"bernoulli"`.
#'   `$n` is an integer for `"srs"` and `"systematic"` (realized size)
#'   and a double for `"bernoulli"` (expected size). See [sondage_sample].
#'
#' @references
#' Ohlsson, E. (1995). Coordination of samples using permanent random
#'   numbers. In B. G. Cox, D. A. Binder, B. N. Chinnappa, A. Christianson,
#'   M. J. Colledge and P. S. Kott (Eds.), \emph{Business Survey Methods},
#'   153-169. Wiley, New York.
#'
#' \enc{Tillé}{Tille}, Y. (2006). \emph{Sampling Algorithms}. Springer.
#'
#' @seealso [equal_prob_wr()] for with-replacement designs,
#'   [unequal_prob_wor()] for unequal probability designs.
#'
#' @examples
#' set.seed(1)
#' s <- equal_prob_wor(10, 3)
#' s$sample
#'
#' # Systematic sampling
#' s <- equal_prob_wor(12, 3, method = "systematic")
#' s$sample
#'
#' # Bernoulli sampling (random size, expected n = 30)
#' s <- equal_prob_wor(100, 30, method = "bernoulli")
#' length(s$sample)
#'
#' # Nested simple random samples with permanent random numbers
#' u <- runif(10)
#' s1 <- equal_prob_wor(10, 3, prn = u)
#' s2 <- equal_prob_wor(10, 5, prn = u)
#' all(s1$sample %in% s2$sample)
#'
#' @export
equal_prob_wor <- function(
  N,
  n,
  method = c("srs", "systematic", "bernoulli"),
  nrep = 1L,
  prn = NULL,
  ...
) {
  method <- .match_choice(
    method,
    c("srs", "systematic", "bernoulli"),
    "method"
  )
  nrep <- .check_nrep_prn(
    nrep,
    prn,
    method,
    supports_prn = .method_supports_prn(method, "ep_wor"),
    supported = c("srs", "bernoulli")
  )
  if (...length()) {
    .check_dots(...length(), ...names())
  }

  if (nrep == 1L) {
    switch(
      method,
      srs = .srs_wor_sample(N, n, prn = prn, ...),
      systematic = .systematic_ep_sample(N, n, ...),
      bernoulli = .bernoulli_sample(N, n, prn = prn, ...),
      .stop_unknown_method(method) # nocov
    )
  } else {
    .batch_ep_wor(N, n, method, nrep, ...)
  }
}

#' Equal Probability Sampling With Replacement
#'
#' Draws a simple random sample with replacement.
#'
#' @param N Population size (positive integer).
#' @param n Sample size (positive integer).
#' @param method The sampling method. Currently only `"srs"`.
#' @param nrep Number of replicate samples (default 1).
#' @param prn Optional vector of permanent random numbers for sample
#'   coordination. No equal-probability WR method currently supports `prn`;
#'   supplying it is an error.
#' @param ... Reserved for extensions. Built-in methods currently take no
#'   additional arguments.
#'
#' @return An object of class `c("equal_prob", "wr", "sondage_sample")`.
#'   When `nrep = 1`, `$sample` is an integer vector and `$hits` is an
#'   integer vector. When `nrep > 1`, `$sample` is a matrix (n x nrep)
#'   and `$hits` is a matrix (N x nrep). See [sondage_sample].
#'
#' @seealso [equal_prob_wor()] for without-replacement designs,
#'   [unequal_prob_wr()] for unequal probability designs.
#'
#' @examples
#' set.seed(1)
#' s <- equal_prob_wr(10, 3)
#' s$sample
#' s$hits
#'
#' @export
equal_prob_wr <- function(N, n, method = "srs", nrep = 1L, prn = NULL, ...) {
  method <- .match_choice(method, "srs", "method")
  nrep <- .check_nrep_prn(nrep, prn, method, supports_prn = FALSE)
  if (...length()) {
    .check_dots(...length(), ...names())
  }

  if (nrep == 1L) {
    .srs_wr_sample(N, n, ...)
  } else {
    .batch_ep_wr(N, n, method, nrep, ...)
  }
}

#' @noRd
.srs_wor_sample <- function(N, n, prn = NULL) {
  N <- .check_ep_args(N, n, replace = FALSE)
  n <- .check_number(n, "n", integer = TRUE)

  if (is.null(prn)) {
    idx <- .srs_wor_draw(N, n)
  } else {
    .check_prn(prn, N)
    # The n smallest PRNs, ties toward the smallest index
    idx <- sort(order(prn)[seq_len(n)])
  }

  .new_wor_sample(
    sample = idx,
    pik = rep(n / N, N),
    n = n,
    N = N,
    method = "srs",
    fixed_size = TRUE,
    prob_class = "equal_prob"
  )
}

#' @noRd
.systematic_ep_sample <- function(N, n) {
  N <- .check_ep_args(N, n, replace = FALSE)
  n <- .check_number(n, "n", integer = TRUE)

  .new_wor_sample(
    sample = .systematic_ep_draw(N, n),
    pik = rep(n / N, N),
    n = n,
    N = N,
    method = "systematic",
    fixed_size = TRUE,
    prob_class = "equal_prob"
  )
}

#' @noRd
.bernoulli_sample <- function(N, n, prn = NULL) {
  N <- .check_ep_args(N, n, replace = FALSE, fixed = FALSE)

  p <- n / N
  if (is.null(prn)) {
    sel <- as.logical(rbinom(N, 1, p))
  } else {
    .check_prn(prn, N)
    sel <- prn < p
  }
  idx <- which(sel)

  .new_wor_sample(
    sample = idx,
    pik = rep(p, N),
    n = n,
    N = N,
    method = "bernoulli",
    fixed_size = FALSE,
    prob_class = "equal_prob"
  )
}

#' Raw equal-probability WOR draws for validated inputs.
#'
#' @noRd
.srs_wor_draw <- function(N, n) {
  if (n == 0L) integer(0) else sample.int(N, n)
}

#' @noRd
.systematic_ep_draw <- function(N, n, u = runif(1, 0, N / n)) {
  if (n == 0L) {
    return(integer(0))
  }
  k <- N / n
  # k * n can round above N, and u can round to 0: keep indices in 1..N
  pmin(as.integer(N), pmax(1L, as.integer(ceiling(u + k * (0:(n - 1))))))
}

#' @noRd
.srs_wr_sample <- function(N, n) {
  N <- .check_ep_args(N, n, replace = TRUE)
  n <- .check_number(n, "n", integer = TRUE)

  prob <- rep(1 / N, N)

  idx <- .srs_wr_draw(N, n)
  realized_hits <- tabulate(idx, nbins = N)

  .new_wr_sample(
    sample = idx,
    prob = prob,
    hits = realized_hits,
    n = n,
    N = N,
    method = "srs",
    fixed_size = TRUE,
    prob_class = "equal_prob"
  )
}

#' @noRd
.srs_wr_draw <- function(N, n) {
  if (n == 0L) integer(0) else sample.int(N, n, replace = TRUE)
}

#' @noRd
.check_ep_args <- function(N, n, replace = FALSE, fixed = TRUE) {
  N <- .check_number(N, "N", integer = TRUE)
  if (N < 1L) {
    .abort("'N' must be a positive integer", call. = FALSE)
  }
  n <- .check_number(n, "n")
  if (n < 0) {
    .abort("'n' must be non-negative", call. = FALSE)
  }
  # A fixed size is tested as the whole number the draw uses
  if (fixed) {
    n <- .check_number(n, "n", integer = TRUE)
  }
  if (fixed && n == 0) {
    .abort("n = 0; need at least n = 1 for fixed-size sampling", call. = FALSE)
  }
  if (!replace && n > N) {
    .abort(
      "'n' cannot exceed 'N' when sampling without replacement",
      call. = FALSE
    )
  }
  N
}

#' @noRd
.batch_ep_wor <- function(N, n, method, nrep) {
  # prn is rejected upstream in equal_prob_wor when nrep > 1; no prn
  # forwarding here.
  fixed_size <- .method_is_fixed_size(method, "ep_wor")
  N_int <- .check_ep_args(N, n, replace = FALSE, fixed = fixed_size)

  if (!fixed_size) {
    p <- n / N_int
    sample_data <- lapply(seq_len(nrep), function(i) {
      which(as.logical(rbinom(N_int, 1, p)))
    })
    pik <- rep(p, N_int)
  } else {
    n_int <- .check_number(n, "n", integer = TRUE)
    n <- n_int
    mat <- matrix(0L, n_int, nrep)
    draw_fn <- switch(
      method,
      srs = .srs_wor_draw,
      systematic = .systematic_ep_draw,
      .stop_unknown_method(method) # nocov
    )
    for (i in seq_len(nrep)) {
      mat[, i] <- draw_fn(N_int, n_int)
    }
    sample_data <- mat
    pik <- rep(n_int / N_int, N_int)
  }

  .new_wor_sample(
    sample = sample_data,
    pik = pik,
    n = n,
    N = N_int,
    method = method,
    fixed_size = fixed_size,
    prob_class = "equal_prob"
  )
}

#' @noRd
.batch_ep_wr <- function(N, n, method, nrep) {
  # prn is rejected upstream in equal_prob_wr (srs-WR does not support
  # PRN); no prn forwarding here.
  N_int <- .check_ep_args(N, n, replace = TRUE)
  n_int <- .check_number(n, "n", integer = TRUE)
  prob <- rep(1 / N_int, N_int)

  sample_mat <- matrix(0L, n_int, nrep)
  hits_mat <- matrix(0L, N_int, nrep)
  for (i in seq_len(nrep)) {
    idx <- .srs_wr_draw(N_int, n_int)
    sample_mat[, i] <- idx
    hits_mat[, i] <- tabulate(idx, nbins = N_int)
  }

  .new_wr_sample(
    sample = sample_mat,
    prob = prob,
    hits = hits_mat,
    n = n_int,
    N = N_int,
    method = "srs",
    fixed_size = TRUE,
    prob_class = "equal_prob"
  )
}
