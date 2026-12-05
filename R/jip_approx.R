#' High-Entropy Approximation for Joint Inclusion Probabilities
#'
#' Computes the joint inclusion probability matrix using the
#' high-entropy approximation of Brewer & Donadio (2003, eq. 18):
#' \deqn{\pi_{ij} \approx \pi_i \pi_j \frac{c_i + c_j}{2}}{pi_ij ~ pi_i pi_j (c_i + c_j) / 2}
#' where \eqn{c_k = \frac{n-1}{n - \frac{2n-1}{n-1}\pi_k +
#' \frac{\sum_\ell \pi_\ell^2}{n-1}}}{c_k = (n - 1) / (n - (2n - 1) pi_k / (n - 1) + sum_l pi_l^2 / (n - 1))} and \eqn{n = \sum_k \pi_k}.
#'
#' @param pik Numeric vector of inclusion probabilities
#'   (\eqn{0 \le \pi_k \le 1}).
#' @param sample Unique integer vector of 1-based indices for the
#'   sampled units, or `NULL` (default) for the full population matrix.
#'   When non-`NULL`, returns the submatrix for those units only, without
#'   allocating the full N x N matrix. The returned matrix has at most
#'   10,000 rows, as for [joint_inclusion_prob()], so a population above
#'   that size needs `sample`. The name is that of the numeric route of
#'   [joint_inclusion_prob()], [sample_balance()] and
#'   [spread_neighbors()].
#' @param sample_idx The same units under the name the `joint_fn`
#'   contract of [register_method()] uses, so the function works as a
#'   `joint_fn`. Give `sample` or `sample_idx`, not both.
#' @param eps Boundary tolerance (default 1e-6). Units with
#'   \eqn{\pi_k \ge 1 - \varepsilon}{pi_k >= 1 - eps} are treated as certainty
#'   selections, and units with \eqn{\pi_k \le \varepsilon}{pi_k <= eps}
#'   are treated as zero.
#' @param ... Additional arguments (ignored). Present so that the
#'   function matches the `joint_fn` signature required by
#'   [register_method()]. `sampled_only` is refused, since it belongs to
#'   [joint_inclusion_prob()]. Use `sample` here instead.
#'
#' @details
#' The high-entropy (HE) approximation is the recommended default
#' for designs that are close to maximum entropy, which includes
#' most common unequal-probability without-replacement designs:
#' Brewer, Sampford, \enc{Tillé}{Tille}, SPS, Pareto, cube, and CPS itself.
#' It is not exact for them in general, although equal `pik` give the
#' exact matrix of simple random sampling. With a `pik` near 1 it can be
#' far off without a marginal defect warning, and it can give
#' `pi_ij > pi_i pi_j` for a pair of units with large `pik`, so a
#' Sen-Yates-Grundy variance estimate built on it can be negative.
#'
#' The approximation guarantees symmetry,
#' \eqn{\max(0, \pi_i + \pi_j - 1) \le \pi_{ij} \le \min(\pi_i, \pi_j)}{max(0, pi_i + pi_j - 1) <= pi_ij <= min(pi_i, pi_j)},
#' and correct
#' diagonal (\eqn{\pi_{ii} = \pi_i}{pi_ii = pi_i}). A value of the formula
#' below \eqn{\pi_i + \pi_j - 1}{pi_i + pi_j - 1}, which no design can
#' have, is raised to it, which happens at high sampling fractions. The
#' approximation does not exactly satisfy the marginal identity
#' \eqn{\sum_{j \neq i} \pi_{ij} = (n-1)\pi_i}{sum_(j != i) pi_ij = (n - 1) pi_i}. The defect is
#' typically small but grows with skewed \eqn{\pi_k} and small
#' \eqn{n}.
#'
#' Internally, this calls the same C implementation used by
#' [joint_inclusion_prob()] for Brewer, SPS, Pareto, and cube
#' methods. Exported so that custom methods registered via
#' [register_method()] can use it directly as their `joint_fn`:
#'
#' ```
#' register_method("my_method", sample_fn = my_fn, joint_fn = he_jip)
#' ```
#'
#' For a lighter alternative based on conditional Poisson theory,
#' see [hajek_jip()].
#'
#' @return A symmetric matrix of joint inclusion probabilities:
#'   N x N when `sample` is `NULL`, or
#'   `length(sample)` x `length(sample)` otherwise.
#'   Diagonal entries are \eqn{\pi_i}. Rows and columns are named after
#'   `names(pik)`, as in [joint_inclusion_prob()]. A submatrix of unnamed
#'   `pik` is labeled with the indices in `sample`.
#'
#' @references
#' Brewer, K.R.W. and Donadio, M.E. (2003). The high entropy
#'   variance of the Horvitz-Thompson estimator.
#'   \emph{Survey Methodology}, 29(2), 189-196.
#'
#' @seealso [hajek_jip()] for the Hajek approximation,
#'   [joint_inclusion_prob()] for design-based dispatch,
#'   [register_method()] for custom method registration.
#'
#' @examples
#' pik <- inclusion_prob(c(2, 3, 4, 5, 6, 7, 8, 9), n = 4)
#'
#' # Full N x N matrix
#' pikl <- he_jip(pik)
#' round(pikl, 4)
#'
#' # Submatrix for specific units
#' he_jip(pik, sample = c(1, 3, 5))
#'
#' # Use as joint_fn in register_method()
#' register_method("my_method", sample_fn = function(pik, n, prn, ...) {
#'   sample.int(length(pik), n, prob = pik)
#' }, joint_fn = he_jip)
#' unregister_method("my_method")
#'
#' @export
he_jip <- function(pik, sample = NULL, eps = 1e-6, sample_idx = NULL, ...) {
  sample_idx <- .jip_units(sample, sample_idx)
  sample_idx <- .check_jip_approx_args(pik, sample_idx, ...names(), "he_jip")
  eps <- .check_eps(eps)

  pikl <- if (is.null(sample_idx)) {
    .Call(C_high_entropy_jip, as.double(pik), as.double(eps))
  } else {
    .he_jip_sampled(pik, sample_idx, eps)
  }
  .label_jip_approx(pikl, pik, sample_idx)
}


#' Hajek Approximation for Joint Inclusion Probabilities
#'
#' Computes the joint inclusion probability matrix using the
#' Hajek (1964) approximation based on conditional Poisson
#' (rejective) sampling theory:
#' \deqn{\pi_{ij} \approx \pi_i \pi_j
#'   \left[1 - \frac{(1-\pi_i)(1-\pi_j)}{D}\right]}{pi_ij ~ pi_i pi_j (1 - (1 - pi_i)(1 - pi_j) / D)}
#' where \eqn{D = \sum_k \pi_k (1 - \pi_k)}.
#'
#' @inheritParams he_jip
#'
#' @details
#' The Hajek approximation is simpler and computationally lighter
#' than the high-entropy approximation ([he_jip()]), but generally
#' slightly less accurate. It is derived from the asymptotic
#' theory of rejective (conditional Poisson) sampling, where the
#' design is obtained by conditioning independent Bernoulli trials
#' (Poisson sampling) on the total sample size.
#'
#' The formula is valid for any high-entropy design, but is most
#' accurate when the design is close to rejective sampling. For CPS,
#' the maximum-entropy design, and for other high-entropy designs such
#' as Sampford's, [he_jip()] tends to give tighter results. Both CPS and
#' Sampford have exact joint probabilities in [joint_inclusion_prob()]. In practice, both approximations agree
#' closely for moderate to large populations with well-spread
#' inclusion probabilities.
#'
#' Like [he_jip()], this function matches the `joint_fn`
#' signature required by [register_method()]:
#'
#' ```
#' register_method("my_method", sample_fn = my_fn, joint_fn = hajek_jip)
#' ```
#'
#' @section Properties:
#' \itemize{
#'   \item Symmetric: \eqn{\pi_{ij} = \pi_{ji}}{pi_ij = pi_ji}
#'   \item Diagonal: \eqn{\pi_{ii} = \pi_i}{pi_ii = pi_i} (set directly)
#'   \item Bounded:
#'     \eqn{\max(0, \pi_i + \pi_j - 1) \le \pi_{ij} \le \min(\pi_i, \pi_j)}{max(0, pi_i + pi_j - 1) <= pi_ij <= min(pi_i, pi_j)}.
#'     The formula never exceeds \eqn{\min(\pi_i, \pi_j)}{min(pi_i, pi_j)}.
#'     A value below 0 is set to 0, and a value below
#'     \eqn{\pi_i + \pi_j - 1}{pi_i + pi_j - 1}, which no design can have,
#'     is raised to it. The latter happens when
#'     \eqn{D < \pi_i \pi_j}{D < pi_i pi_j}, as on skewed frames with a
#'     small \eqn{n}.
#'   \item Marginal defect:
#'     \eqn{|\sum_{j \ne i} \pi_{ij} - (n-1)\pi_i| =
#'     O(1/N)}{|sum_(j != i) pi_ij - (n - 1) pi_i| = O(1/N)} for well-spread \eqn{\pi_k}
#' }
#'
#' @return A symmetric matrix of joint inclusion probabilities:
#'   N x N when `sample` is `NULL`, or
#'   `length(sample)` x `length(sample)` otherwise.
#'   Diagonal entries are \eqn{\pi_i}. Rows and columns are named after
#'   `names(pik)`, as in [joint_inclusion_prob()]. A submatrix of unnamed
#'   `pik` is labeled with the indices in `sample`.
#'
#' @references
#' Hajek, J. (1964). Asymptotic theory of rejective sampling with
#'   varying probabilities from a finite population.
#'   \emph{Annals of Mathematical Statistics}, 35(4), 1491-1523.
#'
#' @seealso [he_jip()] for the high-entropy approximation,
#'   [joint_inclusion_prob()] for design-based dispatch,
#'   [register_method()] for custom method registration.
#'
#' @examples
#' pik <- inclusion_prob(c(2, 3, 4, 5, 6, 7, 8, 9), n = 4)
#'
#' # Full N x N matrix
#' pikl <- hajek_jip(pik)
#' round(pikl, 4)
#'
#' # Compare with high-entropy approximation
#' he <- he_jip(pik)
#' max(abs(pikl - he))
#'
#' @export
hajek_jip <- function(pik, sample = NULL, eps = 1e-6, sample_idx = NULL, ...) {
  sample_idx <- .jip_units(sample, sample_idx)
  sample_idx <- .check_jip_approx_args(pik, sample_idx, ...names(), "hajek_jip")
  eps <- .check_eps(eps)
  .label_jip_approx(.hajek_jip_matrix(pik, sample_idx, eps), pik, sample_idx)
}

#' Hajek joint inclusion probabilities, unlabeled
#'
#' `sample_idx` is `NULL` or already validated.
#'
#' @noRd
.hajek_jip_matrix <- function(pik, sample_idx, eps) {
  N <- length(pik)
  hi <- .he_certain_from(pik, eps)
  cert <- which(pik >= hi)
  valid <- which(pik > eps & pik < hi)

  if (!is.null(sample_idx)) {
    ns <- length(sample_idx)
    pik_out <- pik[sample_idx]
  } else {
    ns <- N
    pik_out <- pik
  }

  pikl <- matrix(0, ns, ns)
  diag(pikl) <- pik_out

  if (length(cert) > 0L) {
    if (!is.null(sample_idx)) {
      cert_s <- which(sample_idx %in% cert)
    } else {
      cert_s <- cert
    }
    # A pair takes its smaller probability, so two near-certainty units do
    # not depend on the processing order.
    for (ci in cert_s) {
      pikl[ci, ] <- pmin(pik_out, pik_out[ci])
      pikl[, ci] <- pmin(pik_out, pik_out[ci])
    }
  }

  if (!is.null(sample_idx)) {
    valid_s <- which(pik_out > eps & pik_out < hi)
  } else {
    valid_s <- valid
  }
  # Raise to the Frechet lower bound pi_i + pi_j - 1
  raise <- function(m) {
    if (length(valid_s) >= 2L) {
      p <- pik_out[valid_s]
      lo <- pmax(outer(p, p, "+") - 1, 0)
      diag(lo) <- p
      m[valid_s, valid_s] <- pmax(m[valid_s, valid_s], lo)
    }
    m
  }

  n_sum <- sum(pik[valid])
  if (n_sum <= 1 + eps) {
    return(raise(pikl))
  }

  # D = sum of pi_k * (1 - pi_k) over valid (non-certainty, non-zero) units
  D <- sum(pik[valid] * (1 - pik[valid]))

  if (D < 1e-15 || length(valid) < 2L || length(valid_s) < 2L) {
    return(raise(pikl))
  }

  pik_v <- pik_out[valid_s]
  q_v <- 1 - pik_v

  # pi_ij = pi_i * pi_j * [1 - (1 - pi_i)(1 - pi_j) / D], which never
  # exceeds min(pi_i, pi_j) and is clamped below at 0
  J <- outer(pik_v, pik_v) * (1 - outer(q_v, q_v) / D)
  J[J < 0] <- 0
  diag(J) <- pik_v

  pikl[valid_s, valid_s] <- J
  raise(pikl)
}

#' Shared argument checks of he_jip() and hajek_jip()
#'
#' Validates `pik` and `sample_idx`, refuses `sampled_only` (which belongs
#' to the design generics, not to these functions), and refuses an output
#' matrix above the same 10,000-unit limit as [joint_inclusion_prob()].
#' Other arguments in `...` stay accepted, as the `joint_fn` contract of
#' [register_method()] requires. Returns the validated `sample_idx`.
#'
#' @noRd
.check_jip_approx_args <- function(pik, sample_idx, dot_names, fn) {
  .check_pik(pik)
  if ("sampled_only" %in% dot_names) {
    .abort(
      sprintf(
        "'sampled_only' is not an argument of %s(); pass the sampled ",
        fn
      ),
      "units as 'sample' to get their submatrix",
      call. = FALSE
    )
  }
  if (is.null(sample_idx)) {
    N <- length(pik)
    if (N > 10000L) {
      .abort(
        sprintf(
          "N = %d is too large for a dense joint probability matrix (N x N = %.1f GB). ",
          N,
          N^2 * 8 / 1e9
        ),
        "Pass the sampled units as 'sample' to compute their submatrix.",
        class = "sondage_error_dense_too_large",
        data = list(size = N, bytes = N^2 * 8),
        call. = FALSE
      )
    }
    return(NULL)
  }
  sample_idx <- .check_sample_idx(sample_idx, length(pik))
  ns <- length(sample_idx)
  if (ns > 10000L) {
    .abort(
      sprintf(
        "length(sample_idx) = %d is too large for a dense joint probability matrix (%.1f GB).",
        ns,
        ns^2 * 8 / 1e9
      ),
      class = "sondage_error_dense_too_large",
      data = list(size = ns, bytes = ns^2 * 8),
      call. = FALSE
    )
  }
  sample_idx
}

#' Label he_jip() and hajek_jip() output as joint_inclusion_prob() does
#'
#' Rows and columns take `names(pik)`. A submatrix of unnamed `pik` is
#' labeled with the population indices in `sample_idx`.
#'
#' @noRd
.label_jip_approx <- function(pikl, pik, sample_idx) {
  labels <- if (is.null(sample_idx)) {
    .joint_labels(pik)
  } else {
    .joint_labels(pik, sample_idx)
  }
  .set_joint_dimnames(pikl, labels)
}

#' Units of he_jip() and hajek_jip(), under either name
#'
#' `sample` is the name for a direct call, and `sample_idx` the one the
#' dispatchers pass to a `joint_fn`.
#'
#' @noRd
.jip_units <- function(sample, sample_idx) {
  if (!is.null(sample) && !is.null(sample_idx)) {
    .abort(
      "give the units as 'sample' or as 'sample_idx', not both",
      call. = FALSE
    )
  }
  if (is.null(sample)) sample_idx else sample
}
