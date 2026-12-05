#' Unequal Probability Sampling Without Replacement
#'
#' Draws a sample with unequal inclusion probabilities, without replacement.
#'
#' @param pik A numeric vector of inclusion probabilities.
#'   For fixed-size methods, `sum(pik)` must be an integer to
#'   floating-point accuracy: an exact fixed-size design cannot have a
#'   non-integer sum, so looser sums are rejected rather than silently
#'   rounded. Their target sample size, `sum(pik)`, must be at least 1.
#'   Units with `pik` of exactly 0 are never selected and
#'   units with exactly 1 are always selected and values in between
#'   are sampled as given.
#' @param method The sampling method:
#'   \describe{
#'     \item{`"cps"`}{Conditional Poisson Sampling (maximum entropy,
#'       Chen et al., 1994). Fixed size, exact joint probabilities.
#'       Two units with probabilities strictly between 0 and 1 have
#'       \eqn{\pi_{ij} > 0}{pi_ij > 0} when the design selects at least two
#'       such units. Calibration and the conditional
#'       probability table are O(Nn) (probability-domain
#'       Poisson-binomial recurrence), each draw is O(N) thereafter.
#'       Equal `pik` are drawn directly as SRS.}
#'     \item{`"sampford"`}{Sampford's (1967) fixed-size PPS design.
#'       Gives the supplied first-order inclusion probabilities exactly
#'       and has exact joint inclusion probabilities. A native C kernel
#'       combines the fast rejection construction with
#'       \enc{Grafström}{Grafstrom}'s non-rejective conditional-Poisson
#'       fallback and draws the smaller of the sample and its complement.
#'       Typical O(N + n log N), and O(Nn) in the fallback.}
#'     \item{`"brewer"`}{Brewer's (1975) draw-by-draw method. Fixed
#'       size. Joint probabilities are exact when at most two draws remain
#'       after the units with `pik = 1` and on small frames (20 units below 1,
#'       or more with few draws), and use the high-entropy approximation
#'       otherwise (see [joint_inclusion_prob()]). O(Nn).}
#'     \item{`"systematic"`}{Systematic PPS. Fixed size, exact joint
#'       probabilities but \strong{some may be zero} (pairs that never
#'       co-occur), making the SYG estimator inapplicable. See
#'       [sampling_cov()]. O(N).}
#'     \item{`"poisson"`}{Poisson sampling. \strong{Random} sample
#'       size (expected \eqn{n = \sum \pi_k}). Units selected
#'       independently, so \eqn{\pi_{ij} = \pi_i \pi_j}{pi_ij = pi_i pi_j}. Supports
#'       PRN. O(N).}
#'     \item{`"sps"`}{Sequential Poisson Sampling (Ohlsson, 1998).
#'       Order sampling with key \eqn{\xi_k = u_k / \pi_k}, where the
#'       \eqn{n} smallest are selected. Fixed size, high-entropy.
#'       Supports PRN. Approximate joint probabilities. The true
#'       first-order inclusion probabilities are approximately equal
#'       to the supplied `pik`. See [inclusion_prob()].
#'       Expected O(N). Tied keys (possible with duplicated `prn`
#'       values) are broken toward the smallest population index.}
#'     \item{`"pareto"`}{Pareto sampling (Rosen, 1997). Order
#'       sampling with odds-ratio key
#'       \eqn{\xi_k = [u_k/(1-u_k)] / [\pi_k/(1-\pi_k)]}. Same
#'       properties as `"sps"`. Expected O(N).}
#'   }
#' @param nrep Number of replicate samples (default 1). When `nrep > 1`,
#'   `$sample` holds a matrix (fixed-size) or list (random-size) of all
#'   replicates. The design object and all generics remain usable.
#' @param prn Optional vector of permanent random numbers (length N,
#'   values in the open interval (0, 1)) for sample coordination.
#'   Supported by methods `"sps"`, `"pareto"`, and `"poisson"`.
#'   When `NULL`, random numbers are generated internally.
#'   Cannot be used with `nrep > 1` (identical PRN would produce
#'   identical replicates). Use a loop with different PRN vectors
#'   for coordinated repeated sampling.
#' @param ... Additional arguments passed to methods registered via
#'   [register_method()]. Built-in methods take no additional
#'   arguments.
#'
#' @return An object of class `c("unequal_prob", "wor", "sondage_sample")`.
#'   When `nrep = 1`, `$sample` is an integer vector of selected unit indices.
#'   When `nrep > 1`, `$sample` is a matrix (n x nrep) for fixed-size methods,
#'   or a list of integer vectors of varying lengths for random-size methods
#'   (`"poisson"` and registered methods with `fixed_size = FALSE`).
#'   `$n` is an integer for fixed-size methods (realized size) and a
#'   double for random-size methods (expected size, `sum(pik)`). See
#'   [sondage_sample].
#'
#' @references
#' Chen, X. H., Dempster, A. P., & Liu, J. S. (1994). Weighted finite
#'   population sampling to maximize entropy. \emph{Biometrika}, 81(3),
#'   457-469.
#'
#' Brewer, K.R.W. (1975). A simple procedure for sampling pi-ps wor.
#'   \emph{Australian Journal of Statistics}, 17(3), 166-172.
#'
#' Sampford, M.R. (1967). On sampling without replacement with unequal
#'   probabilities of selection. \emph{Biometrika}, 54(3/4), 499-513.
#'
#' \enc{Grafström}{Grafstrom}, A. (2009). Non-rejective implementations of the Sampford
#'   sampling design. \emph{Journal of Statistical Planning and Inference},
#'   139(6), 2111-2114.
#'
#' Ohlsson, E. (1998). Sequential Poisson sampling. \emph{Journal of
#'   Official Statistics}, 14(2), 149-162.
#'
#' Rosen, B. (1997). On sampling with probability proportional to size.
#'   \emph{Journal of Statistical Planning and Inference}, 62(2), 159-191.
#'
#' \enc{Tillé}{Tille}, Y. (2006). \emph{Sampling Algorithms}. Springer.
#'
#' @section Inclusion probabilities near 0 or 1 in CPS:
#' The CPS calibration meets each `pik` to an absolute error of 1e-9,
#' except near the bounds, where it works on the scale of the unit. A
#' `pik` below 1e-3 is met to a relative error of 1e-6, and so is
#' `1 - pik` for a `pik` above `1 - 1e-3`, so the weight `1 / pik` of a
#' rare unit is right to the same order.
#'
#' When the calibration stops short of these tolerances it warns with
#' class `sondage_warning_cps_calibration`. The warning gives the largest
#' absolute gap between the realized first-order inclusion probabilities
#' and `pik`, and the unit furthest from its own tolerance, which can be
#' another unit. It can arise when `pik` sum to `n` only to rounding and
#' the frame mixes units extremely close to 1 with units near 0, so that
#' no design meets all the targets. Clip `pik` away from 0 and 1 before
#' calling to avoid it.
#'
#' A design that selects more than half of the units is drawn through its
#' complement, where a unit has odds of about `1 / pik`. A `pik` so small
#' that these odds exceed the largest double (a `pik` below about 5e-309)
#' is refused with an error of class `sondage_error_invalid_pik`, in the
#' draw and in [joint_inclusion_prob()].
#'
#' @seealso [unequal_prob_wr()] for with-replacement designs,
#'   [equal_prob_wor()] for equal probability designs,
#'   [inclusion_prob()] to compute inclusion probabilities from size measures.
#'
#' @examples
#' pik <- c(0.2, 0.4, 0.6, 0.8)
#'
#' # Conditional Poisson Sampling
#' set.seed(123)
#' s <- unequal_prob_wor(pik, method = "cps")
#' s$sample
#'
#' # Brewer's method
#' s <- unequal_prob_wor(pik, method = "brewer")
#' s$sample
#'
#' # Sequential Poisson Sampling with PRN coordination
#' prn <- runif(4)
#' s <- unequal_prob_wor(pik, method = "sps", prn = prn)
#' s$sample
#'
#' # Pareto sampling
#' s <- unequal_prob_wor(pik, method = "pareto", prn = prn)
#' s$sample
#'
#' \donttest{
#' # Batch mode for simulations
#' sim <- unequal_prob_wor(pik, method = "cps", nrep = 1000)
#' dim(sim$sample)  # 2 x 1000
#' }
#'
#' @export
unequal_prob_wor <- function(
  pik,
  method = c(
    "cps",
    "sampford",
    "brewer",
    "systematic",
    "poisson",
    "sps",
    "pareto"
  ),
  nrep = 1L,
  prn = NULL,
  ...
) {
  .stop_if_n_arg(sys.call(), "unequal_prob_wor", "sum(pik)")
  if (.is_method_name(method) && is_registered_method(method)) {
    return(.dispatch_registered_wor(pik, method, nrep, prn, list(...)))
  }
  method <- .match_choice(
    method,
    c("cps", "sampford", "brewer", "systematic", "poisson", "sps", "pareto"),
    "method"
  )
  nrep <- .check_nrep_prn(
    nrep,
    prn,
    method,
    supports_prn = .method_supports_prn(method, "wor"),
    supported = c("poisson", "sps", "pareto")
  )
  # eps is kept so that .stop_eps_removed() can say it was removed
  if (...length()) {
    .check_dots(...length(), ...names(), allowed = "eps")
  }

  if (nrep == 1L) {
    .wor_sample(pik, method, prn = prn, ...)
  } else {
    .batch_wor(pik, method, nrep, ...)
  }
}

#' Unequal Probability Sampling With Replacement
#'
#' Draws a sample with unequal selection probabilities, with replacement
#' or minimum replacement.
#'
#' @param hits A numeric vector of expected hits (expected number of
#'   selections per unit). Typically computed via [expected_hits()].
#'   `sum(hits)` is the sample size, so it must be a whole number of at
#'   least 1 to floating-point accuracy. Looser sums are rejected rather
#'   than silently rounded.
#' @param method The sampling method:
#'   \describe{
#'     \item{`"chromy"`}{Chromy's (1979) sequential PPS with minimum
#'       replacement, started at a random unit of the circular list.
#'       Pairwise expectations \eqn{E(n_i n_j)} are exact (Chauvet, 2021).
#'       See [joint_expected_hits()]. Complexity: O(N + n).}
#'     \item{`"multinomial"`}{Multinomial PPS (independent draws).
#'       Units can be selected any number of times. Pairwise expectations
#'       are exact: \eqn{E(n_i n_j) = n(n-1) p_i p_j}.
#'       Complexity: O(N + n).}
#'     \item{`"systematic_mr"`}{Systematic PPS with minimum replacement
#'       (Madow, 1949), the design of `METHOD=PPS_SYS` in SAS
#'       SURVEYSELECT. One random start walks the cumulated expected hits in the order of
#'       `hits`, which acts as implicit stratification. Each unit receives
#'       the whole part of its expected hits or one more. Unlike
#'       `unequal_prob_wor(method = "systematic")`, which takes a unit
#'       larger than the sampling interval once, with certainty, this
#'       method hits it once per interval it spans. When every expected
#'       hit is below 1, both draw the same units from the same seed.
#'       Pairwise expectations are exact, and some are zero for units
#'       that are never selected together. See [sampling_cov()].
#'       Complexity: O(N + n), since the sample lists each hit.}
#'   }
#' @param nrep Number of replicate samples (default 1).
#' @param prn Optional vector of permanent random numbers for sample
#'   coordination. No built-in WR method currently supports `prn`;
#'   supplying it is an error. Registered methods can opt into PRN support.
#' @param ... Additional arguments passed to methods registered via
#'   [register_method()]. Built-in methods take no additional arguments.
#'
#' @return An object of class `c("unequal_prob", "wr", "sondage_sample")`.
#'   When `nrep = 1`, `$sample` is an integer vector and `$hits` is an
#'   integer vector. When `nrep > 1`, `$sample` is a matrix (n x nrep) and
#'   `$hits` is a matrix (N x nrep). See [sondage_sample].
#'
#' @references
#' Chromy, J.R. (1979). Sequential sample selection methods.
#'   \emph{Proceedings of the Survey Research Methods Section, ASA}, 401-406.
#'
#' Chauvet, G. (2021). A note on Chromy's sampling procedure.
#'   \emph{Journal of Survey Statistics and Methodology}, 9(5), 1050-1061.
#'   \doi{10.1093/jssam/smaa025}
#'
#' Chromy, J.R. (2009). Some generalizations of the Horvitz-Thompson
#'   estimator. \emph{Proceedings of the Survey Research Methods Section,
#'   American Statistical Association}.
#'
#' Madow, W.G. (1949). On the theory of systematic sampling, II.
#'   \emph{Annals of Mathematical Statistics}, 20(3), 333-354.
#'
#' @seealso [unequal_prob_wor()] for without-replacement designs,
#'   [expected_hits()] to compute expected hits from size measures.
#'
#' @examples
#' x <- c(40, 80, 50, 60, 70)
#' hits <- expected_hits(x, n = 3)
#'
#' set.seed(12345)
#' s <- unequal_prob_wr(hits, method = "chromy")
#' s$sample
#' s$hits
#'
#' # A unit larger than the sampling interval can be hit twice
#' hits <- expected_hits(c(40, 80, 50, 60, 270), n = 3)
#' s <- unequal_prob_wr(hits, method = "systematic_mr")
#' s$hits
#'
#' @export
unequal_prob_wr <- function(
  hits,
  method = c("chromy", "multinomial", "systematic_mr"),
  nrep = 1L,
  prn = NULL,
  ...
) {
  .stop_if_n_arg(sys.call(), "unequal_prob_wr", "sum(hits)")
  if (.is_method_name(method) && is_registered_method(method)) {
    return(.dispatch_registered_wr(hits, method, nrep, prn, list(...)))
  }
  method <- .match_choice(
    method,
    c("chromy", "multinomial", "systematic_mr"),
    "method"
  )
  nrep <- .check_nrep_prn(nrep, prn, method, supports_prn = FALSE)
  if (...length()) {
    .check_dots(...length(), ...names())
  }

  if (nrep == 1L) {
    switch(
      method,
      chromy = .chromy_sample(hits, ...),
      multinomial = .multinomial_sample(hits, ...),
      systematic_mr = .systematic_mr_sample(hits, ...),
      .stop_unknown_method(method) # nocov
    )
  } else {
    .batch_wr(hits, method, nrep, ...)
  }
}

#' CPS with equal interior probabilities is exactly SRS on those units:
#' the maximum-entropy fixed-size design with equal marginals. Draw it
#' directly instead of building the O(N * n) conditional table.
#'
#' Returns an index vector (nrep = 1), an n x nrep matrix (nrep > 1), or
#' NULL when the fast path does not apply.
#'
#' @noRd
.cps_equal_fast_path <- function(pik, nrep = 1L) {
  valid <- which(pik > 0 & pik < 1)
  if (length(valid) < 2L) {
    return(NULL)
  }
  pv <- pik[valid]
  if (max(pv) - min(pv) > 16 * .Machine$double.eps * max(1, pv[[1L]])) {
    return(NULL)
  }
  certain <- which(pik >= 1)
  n_total <- as.integer(round(sum(pik)))
  n_draw <- n_total - length(certain)
  draw_one <- function(i) {
    sort(c(certain, valid[sample.int(length(valid), n_draw)]))
  }
  if (nrep == 1L) {
    draw_one(1L)
  } else {
    matrix(vapply(seq_len(nrep), draw_one, integer(n_total)), nrow = n_total)
  }
}

#' @noRd
.draw_wor_once <- function(pik, method, prn = NULL) {
  if (method == "cps") {
    idx <- .cps_equal_fast_path(pik)
    if (!is.null(idx)) return(idx)
  }
  draw <- .get_builtin_spec(method, "wor")$draw
  if (is.null(draw)) {
    .stop_unknown_method(method)
  } # nocov
  draw(as.double(pik), if (is.null(prn)) NULL else as.double(prn))
}

#' @noRd
.wor_sample <- function(pik, method, prn = NULL, eps = NULL) {
  if (!is.null(eps)) {
    .stop_eps_removed()
  }
  fixed_size <- .method_is_fixed_size(method, "wor")
  .check_pik(pik, fixed_size = fixed_size)
  N <- length(pik)
  if (!is.null(prn)) {
    .check_prn(prn, N)
  }
  n <- sum(pik)
  .new_wor_sample(
    sample = .draw_wor_once(pik, method, prn),
    pik = pik,
    n = if (fixed_size) as.integer(round(n)) else n,
    N = N,
    method = method,
    fixed_size = fixed_size,
    prob_class = "unequal_prob"
  )
}

#' @noRd
.chromy_sample <- function(hits) {
  n <- .check_hits(hits)
  N <- length(hits)
  prob <- hits / sum(hits)

  # Draw from prob, the vector the exact joint reads
  idx <- .Call(C_up_chromy, as.double(prob), n)
  realized_hits <- tabulate(idx, nbins = N)

  .new_wr_sample(
    sample = idx,
    prob = prob,
    hits = realized_hits,
    n = n,
    N = N,
    method = "chromy",
    fixed_size = TRUE,
    prob_class = "unequal_prob"
  )
}

#' @noRd
.multinomial_sample <- function(hits) {
  n <- .check_hits(hits)
  N <- length(hits)
  prob <- hits / sum(hits)

  idx <- sample.int(N, n, replace = TRUE, prob = prob)
  realized_hits <- tabulate(idx, nbins = N)

  .new_wr_sample(
    sample = idx,
    prob = prob,
    hits = realized_hits,
    n = n,
    N = N,
    method = "multinomial",
    fixed_size = TRUE,
    prob_class = "unequal_prob"
  )
}

#' Systematic PPS with minimum replacement
#'
#' The kernel takes `n * prob`, the vector `joint_expected_hits()` and
#' `expected_hits()` later rebuild from the design object, so the draw and
#' its joint expected hits split the same values into whole and fractional
#' parts.
#'
#' @noRd
.systematic_mr_sample <- function(hits) {
  n <- .check_hits(hits)
  N <- length(hits)
  prob <- hits / sum(hits)

  draw <- .Call(C_up_wr_systematic, as.double(n * prob), n)

  .new_wr_sample(
    sample = draw[[1L]],
    prob = prob,
    hits = draw[[2L]],
    n = n,
    N = N,
    method = "systematic_mr",
    fixed_size = TRUE,
    prob_class = "unequal_prob"
  )
}

#' @noRd
.batch_wor <- function(pik, method, nrep, ...) {
  # prn is rejected upstream in unequal_prob_wor when nrep > 1, so batch
  # callers never carry a PRN vector, so no prn forwarding here.
  if (...length()) {
    .check_dots(...length(), ...names(), allowed = "eps")
    if (!is.null(list(...)[["eps"]])) .stop_eps_removed()
  }
  fixed_size <- .method_is_fixed_size(method, "wor")
  .check_pik(pik, fixed_size = fixed_size)

  N <- length(pik)
  n <- sum(pik)
  n_out <- if (fixed_size) as.integer(round(n)) else n

  if (method %in% .batch_optimized_methods) {
    sample_data <- .cps_equal_fast_path(pik, nrep)
    if (is.null(sample_data)) {
      design <- .cps_check_calibration(.Call(C_cps_design, as.double(pik)))
      sample_data <- .Call(C_cps_draw_batch, design, as.integer(nrep))
    }
  } else if (!fixed_size) {
    sample_data <- lapply(seq_len(nrep), function(i) {
      .draw_wor_once(pik, method)
    })
  } else {
    # Validation already ran above; call the C sampler directly per
    # replicate instead of building a full design object each time.
    n_int <- as.integer(round(n))
    mat <- matrix(0L, n_int, nrep)
    for (i in seq_len(nrep)) {
      mat[, i] <- .draw_wor_once(pik, method)
    }
    sample_data <- mat
  }

  .new_wor_sample(
    sample = sample_data,
    pik = pik,
    n = n_out,
    N = N,
    method = method,
    fixed_size = fixed_size,
    prob_class = "unequal_prob"
  )
}

#' @noRd
.batch_wr <- function(hits, method, nrep) {
  # prn is rejected upstream in unequal_prob_wr (WR methods do not support
  # PRN); no prn forwarding here.
  n <- .check_hits(hits)
  N <- length(hits)
  prob <- hits / sum(hits)

  if (method == "chromy") {
    # Draw from prob, the vector the exact joint reads
    draws <- .Call(
      C_up_chromy_batch,
      as.double(prob),
      n,
      as.integer(nrep)
    )
    sample_mat <- draws[[1L]]
    hits_mat <- draws[[2L]]
  } else if (method == "multinomial") {
    sample_mat <- matrix(0L, n, nrep)
    hits_mat <- matrix(0L, N, nrep)
    for (i in seq_len(nrep)) {
      idx <- sample.int(N, n, replace = TRUE, prob = prob)
      sample_mat[, i] <- idx
      hits_mat[, i] <- tabulate(idx, nbins = N)
    }
  } else if (method == "systematic_mr") {
    draws <- .Call(
      C_up_wr_systematic_batch,
      as.double(n * prob),
      n,
      as.integer(nrep)
    )
    sample_mat <- draws[[1L]]
    hits_mat <- draws[[2L]]
  } else {
    .stop_unknown_method(method) # nocov
  }

  .new_wr_sample(
    sample = sample_mat,
    prob = prob,
    hits = hits_mat,
    n = n,
    N = N,
    method = method,
    fixed_size = TRUE,
    prob_class = "unequal_prob"
  )
}

#' Warn from the CPS calibration diagnostic of the C code
#'
#' The C routines that calibrate CPS odds attach a list
#' `"cps_calibration"` to their result when the calibration stops short
#' of its tolerance, so the warning can be raised from R with a class
#' and its fields. Two units are reported: the one with the largest
#' absolute error, which bounds how far the realized first-order
#' inclusion probabilities are from `pik`, and the one furthest from its
#' own tolerance, which is relative near 0 and 1. The attribute is
#' removed before `x` is returned.
#'
#' @param x The result of `C_cps_single`, `C_cps_design`, `C_cps_jip` or
#'   `C_cps_jip_sub`.
#' @param context A prefix naming the caller, or `""`.
#' @noRd
.cps_check_calibration <- function(x, context = "") {
  d <- attr(x, "cps_calibration", exact = TRUE)
  if (is.null(d)) {
    return(x)
  }
  attr(x, "cps_calibration") <- NULL
  if (!is.na(d$degenerate_unit)) {
    # The odds of this unit left the range of a double and no table was
    # built: x holds no draw and no joint probability
    .abort(
      sprintf(
        paste0(
          "%sCPS cannot represent pik = %.3g (unit %d) in a design that ",
          "selects more than half of the units. Such a design is drawn ",
          "through its complement, where this unit has odds of about ",
          "1 / pik, beyond the largest double (about 1.8e308)."
        ),
        context,
        d$degenerate_pik,
        d$degenerate_unit
      ),
      class = "sondage_error_invalid_pik",
      data = list(unit = d$degenerate_unit, pik = d$degenerate_pik),
      call. = FALSE
    )
  }
  high <- isTRUE(d$worst_pik > 0.5)
  value <- if (high) 1 - d$worst_pik else d$worst_pik
  .warn(
    sprintf(
      paste0(
        "%sCPS calibration did not reach its tolerance after %d ",
        "iterations. Realized first-order inclusion probabilities differ ",
        "from pik by up to %.2e (unit %d). The unit furthest from its ",
        "tolerance is unit %d, whose %s = %.2e is off by %.2e against a ",
        "%s tolerance of %.0e."
      ),
      context,
      d$iterations,
      d$max_error,
      d$max_unit,
      d$worst_unit,
      if (high) "1 - pik" else "pik",
      value,
      d$worst_error,
      if (d$worst_relative) "relative" else "absolute",
      # The relative tolerance is tolerance / 1e-3 (CPS_SMALL in C). The
      # absolute one divided by the target is 0 for a subnormal target.
      if (d$worst_relative) d$tolerance / 1e-3 else d$worst_tolerance
    ),
    if (d$near_boundary > 0L) {
      sprintf(
        paste0(
          " %d unit(s) have pik within 1e-03 of 0 or 1 (first at unit ",
          "%d). These are the usual cause, since pik that sum to n only ",
          "to rounding can leave such a target out of reach. Clip pik ",
          "away from the boundary before calling to avoid it."
        ),
        d$near_boundary,
        d$first_boundary
      )
    },
    class = "sondage_warning_cps_calibration",
    data = d,
    call. = FALSE
  )
  x
}
