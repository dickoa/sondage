#' Balanced Sampling With Replacement
#'
#' Draws a sample with replacement whose hit counts satisfy balancing
#' equations on auxiliary variables, with the with-replacement cube method
#' of Rubin and Chauvet (2026).
#'
#' @param hits Expected hits, a non-negative numeric vector of length N
#'   whose sum, the sample size n, is a whole number of at least 1. Values
#'   may exceed 1. Use [expected_hits()] to compute them from size
#'   measures.
#' @param aux Optional matrix or data frame of auxiliary balancing
#'   variables (N x q).
#'   The sample size constraint (`hits` itself) is always added as the
#'   first column. The landing phase relaxes the columns from the last,
#'   so order them by importance.
#' @param strata An optional vector (length N) of stratum indicators:
#'   positive integers, a character vector or a factor, without missing
#'   values. Uses the stratified cube scheme of
#'   [balanced_wor()] (Chauvet & \enc{Tillé}{Tille}, 2006; Chauvet, 2009)
#'   in its with-replacement form, which keeps the number of hits in each
#'   stratum while balancing on `aux`. Requires `sum(hits)` within each
#'   stratum to be close to a whole number for exact stratum totals. If
#'   not, a warning is issued and `fixed_size` is set to `FALSE`.
#' @param spread,bounds Not supported, and an error unless `NULL`. They
#'   keep the positions they have in [balanced_wor()], so the arguments
#'   after `strata` line up in both dispatchers.
#' @param method The sampling method. Only `"cube"` is available.
#' @param nrep Number of replicate samples (default 1). When `nrep > 1`,
#'   `$hits` is an N x nrep matrix, and `$sample` an n x nrep matrix, or a
#'   list of `nrep` vectors when `strata` have expected hits that are not
#'   whole, since the replicates then differ in size.
#' @param prn Not supported: the method does not use permanent random
#'   numbers, and supplying `prn` is an error.
#' @param ... Options of the cube method, as for [balanced_wor()]:
#'   \describe{
#'     \item{`eps`}{Boundary tolerance of the walk (default `1e-10`, at
#'       most `1e-6`). A fractional part of `hits` within `eps` of 0 or 1
#'       without being 0 is an error, as for `pik` in [balanced_wor()].
#'       Each expected hit is kept to within `eps`. A draw whose totals
#'       the tolerance moved, so that it misses the sample size, the hits
#'       of a stratum with a whole sum, or the floor or ceiling of a
#'       stratum without one, is refused with
#'       `sondage_error_invalid_sample`.}
#'     \item{`condition_aux`}{If `TRUE`, columns of `aux` that are constant
#'       or collinear on the units the walk moves are removed first.
#'       Default `FALSE`.}
#'     \item{`qr_tol`}{Tolerance of that rank test (default
#'       `sqrt(.Machine$double.eps)`).}
#'   }
#'
#' @details
#' A balanced sample with replacement has hit counts \eqn{n_k} with
#' \eqn{E(n_k) = \mu_k}{E(n_k) = mu_k}, the expected hits, and, as far as
#' integer counts allow, the balancing equations
#' \deqn{\sum_k n_k x_k / \mu_k = \sum_k x_k.}{sum_k n_k x_k / mu_k = sum_k x_k.}
#' The Hansen-Hurwitz estimator \eqn{\sum_k n_k y_k / \mu_k}{sum_k n_k y_k /
#' mu_k} then reproduces the totals of the balancing variables.
#'
#' Each unit first receives the whole part of its expected hits with
#' certainty. The flight phase then walks on the fractional parts as the
#' cube method does, but with only the lower bound 0: a value may pass 1,
#' and its whole part is added to the unit's hits (Rubin and Chauvet,
#' 2026, Algorithm 5). The flight keeps the balancing equations exactly.
#' The landing phase, which is not in the paper, is that of
#' [balanced_wor()]: it relaxes the balancing columns from the last and
#' keeps the sample size to the end, so without `strata` the hits are whole
#' numbers summing to n. Every step is a martingale step, so \eqn{E(n_k) = \mu_k}{E(n_k) =
#' mu_k} holds exactly.
#'
#' Booking the whole parts first departs from the paper, whose walk starts
#' from \eqn{\mu}{mu} itself. Both are unbiased and balanced, but the paper's
#' version can leave a unit with 2.3 expected hits with none, while here
#' it always receives at least 2. When the variable of interest is
#' roughly proportional to the expected hits, as in sampling with
#' probability proportional to size, the hit counts of the large units
#' then vary less and so does the estimator. A unit whose expected hits
#' are a whole number receives exactly that number, and a unit with none
#' is never selected.
#'
#' Booking can also rule out exact balance in a small frame, where the
#' landing then relaxes `aux` more often.
#'
#' The design is not of minimum replacement: a unit can receive more hits
#' than the ceiling of its expected hits. For the first stage of a survey,
#' where each unit should receive the floor or the ceiling of its
#' expected hits, use [unequal_prob_wr()] with `"systematic_mr"` or
#' `"chromy"`.
#'
#' With `strata`, the draw follows the three phases of the stratified cube:
#' a flight within each stratum on its size and `aux`, a flight across
#' strata on the units left, with one size constraint per stratum, and a
#' landing within each stratum that keeps its size constraint to the end.
#' Every phase runs in the with-replacement mode above, so each stratum
#' receives exactly its expected number of hits when that number is whole.
#' A stratum whose expected hits are not whole receives the whole number
#' below or above them, and the total number of hits then varies.
#' The scheme is published for sampling without replacement; its
#' with-replacement form is this package's, and it keeps the expected hits
#' for the same reason as the unstratified draw: every step is a
#' martingale step.
#' Many small strata make the flight across strata slow, as described in
#' [balanced_wor()].
#'
#' The design has no joint expected hits in this version:
#' [joint_expected_hits()] and [sampling_cov()] stop with an error of
#' class `sondage_error_no_joint`. For variance estimation, Rubin and
#' Chauvet (2026) give an approximation of the covariance of the hit
#' counts, the balanced-sampling form of Deville and \enc{Tillé}{Tille}
#' (2005) with \eqn{c_k = \mu_k}{c_k = mu_k}. It is derived for their walk,
#' which starts from \eqn{\mu}{mu}, and does not account for the hits the
#' draw fixes in advance, whole expected hits and the booked whole parts.
#' [sample_balance()] reports how well a drawn sample is balanced.
#'
#' @return An object of class `c("balanced", "unequal_prob", "wr",
#'   "sondage_sample")` with components `sample` (the unit indices,
#'   repeated by their hits, in ascending order; with `nrep > 1`, an
#'   n x nrep matrix, or a list when the size is random), `hits` (the hit
#'   counts), `prob` (`hits / sum(hits)` of the input), `n` (`sum(hits)`,
#'   a whole number when the size is fixed), `N`, `method` (`"cube"`),
#'   `fixed_size` (`FALSE` only with strata whose expected hits are not
#'   whole) and `balance`, as for [balanced_wor()]: `aux_used`, `relaxed`
#'   (whose `"size"` row stands for the stratum totals with `strata`) and
#'   `landing_units`. See [sondage_sample].
#'
#' @references
#' Rubin, J. and Chauvet, G. (2026). With-replacement balanced sampling.
#'   \emph{Scandinavian Journal of Statistics}. \doi{10.1111/sjos.70091}
#'
#' Chauvet, G. and \enc{Tillé}{Tille}, Y. (2006). A fast algorithm for
#'   balanced sampling. \emph{Computational Statistics}, 21(1), 53-62.
#'
#' Chauvet, G. (2009). Stratified balanced sampling. \emph{Survey
#'   Methodology}, 35, 115-119.
#'
#' Deville, J.-C. and \enc{Tillé}{Tille}, Y. (2005). Variance
#'   approximation under balanced sampling. \emph{Journal of Statistical
#'   Planning and Inference}, 128(2), 569-591.
#'   \doi{10.1016/j.jspi.2003.11.011}
#'
#' @seealso [balanced_wor()] for balanced sampling without replacement,
#'   [unequal_prob_wr()] for unbalanced sampling with replacement,
#'   [sample_balance()] to measure the balance of a sample.
#'
#' @examples
#' set.seed(1)
#' N <- 50
#' size <- rgamma(N, 2)
#' x <- cbind(income = rnorm(N, 100, 20))
#' hits <- expected_hits(size, n = 12)
#'
#' s <- balanced_wr(hits, aux = x)
#' s
#' table(s$hits)
#'
#' # The Hansen-Hurwitz estimate of the total of x is close to the total
#' sum(s$hits * x[, 1] / hits)
#' sum(x[, 1])
#' sample_balance(s, aux = x)
#'
#' # Units above one expected hit always receive at least the whole part
#' big <- c(3, 2.5, rep(0.25, 26))
#' b <- balanced_wr(big, nrep = 200)
#' range(b$hits[1, ])
#' range(b$hits[2, ])
#'
#' # Strata: four hits in each of five strata, balanced on income
#' st <- rep(1:5, each = 10)
#' h5 <- unlist(lapply(split(size, st), function(z) 4 * z / sum(z)))
#' s5 <- balanced_wr(h5, aux = x, strata = st)
#' tapply(s5$hits, st, sum)
#'
#' @export
balanced_wr <- function(
  hits,
  aux = NULL,
  strata = NULL,
  spread = NULL,
  bounds = NULL,
  method = "cube",
  nrep = 1L,
  prn = NULL,
  ...
) {
  .stop_if_n_arg(sys.call(), "balanced_wr", "sum(hits)")
  if (.is_method_name(method) && is_registered_method(method)) {
    .abort(
      sprintf(
        "registered method '%s' cannot be used with balanced_wr(); ",
        method
      ),
      "balanced_wr() has built-in methods only",
      call. = FALSE
    )
  }
  method <- .match_choice(method, "cube", "method")
  # In the positions they have in balanced_wor(), so the arguments after
  # strata line up in both dispatchers
  for (arg in c("spread", "bounds")) {
    if (!is.null(get(arg))) {
      .abort(
        sprintf(
          "'%s' is not supported by balanced_wr(); it applies to balanced_wor()",
          arg
        ),
        call. = FALSE
      )
    }
  }
  if (...length()) {
    .check_dots(
      ...length(),
      ...names(),
      allowed = c("eps", "condition_aux", "qr_tol")
    )
  }
  nrep <- .check_nrep_prn(nrep, prn, method, supports_prn = FALSE)
  n <- .check_hits(hits)
  N <- length(hits)
  hits <- as.double(hits)
  dots <- list(...)

  options <- .check_cube_options(
    hits - floor(hits),
    dots[["eps"]],
    dots[["condition_aux"]],
    dots[["qr_tol"]],
    what = "hits"
  )
  # With strata the C code adds one size constraint per stratum, so the
  # size column is not prepended, as in balanced_wor()
  strata_int <- NULL
  whole <- TRUE
  if (!is.null(strata)) {
    strata_int <- .check_strata(strata, N)
    whole <- .check_stratum_sizes(hits, strata, what = "hits")
  }
  fixed_size <- all(whole)
  X <- .build_cube_aux(
    hits,
    aux,
    N,
    prepend_pik = is.null(strata_int),
    condition_aux = options$condition_aux,
    qr_tol = options$qr_tol,
    strata = strata_int,
    active = hits - floor(hits) > 0,
    ref = "hits"
  )

  eps <- as.double(options$eps)
  drawn <- if (is.null(strata_int)) {
    if (nrep == 1L) {
      .Call(C_cube_wr, hits, X, eps)
    } else {
      .Call(C_cube_wr_batch, hits, X, eps, as.integer(nrep))
    }
  } else if (nrep == 1L) {
    .Call(C_cube_wr_stratified, hits, X, strata_int, eps)
  } else {
    .Call(
      C_cube_wr_stratified_batch,
      hits,
      X,
      strata_int,
      eps,
      as.integer(nrep)
    )
  }
  .check_cube_takes(
    drawn,
    hits,
    strata_int,
    if (!is.null(strata)) .strata_labels(strata),
    whole,
    eps,
    wr = TRUE,
    n = n
  )
  diag <- .cube_balance(drawn, X)
  counts <- diag$sample
  units <- seq_len(N)
  sample_data <- if (!is.matrix(counts)) {
    rep.int(units, counts)
  } else if (fixed_size) {
    matrix(rep.int(rep.int(units, ncol(counts)), as.vector(counts)), nrow = n)
  } else {
    lapply(seq_len(ncol(counts)), function(j) rep.int(units, counts[, j]))
  }

  out <- .new_wr_sample(
    sample = sample_data,
    prob = hits / sum(hits),
    hits = counts,
    n = if (fixed_size) n else sum(hits),
    N = N,
    method = method,
    fixed_size = fixed_size,
    prob_class = "unequal_prob",
    extra_class = "balanced"
  )
  out$balance <- diag$balance
  out
}
