#' Inclusion Probabilities
#'
#' Compute inclusion probabilities from a size measure, or extract them
#' from a without-replacement design object.
#'
#' @param x A numeric vector of positive size measures, or a
#'   without-replacement design object (class `"wor"`).
#' @param n The desired sample size, or the expected sample size of a
#'   random-size design, which may be fractional. Required when `x` is a
#'   numeric vector. It must not be supplied when `x` is a design object.
#' @param ... Reserved for methods. The methods provided by sondage currently
#'   take no additional arguments.
#'
#' @return A numeric vector of inclusion probabilities. When applied to a
#'   design object, returns the stored `pik` vector. For most methods
#'   this equals the true first-order inclusion probabilities. For
#'   order-sampling methods (`sps`, `pareto`), it is the target used
#'   to define the design. The true probabilities are approximately
#'   equal to it and converge as N grows. Names on a numeric `x` are preserved.
#'
#' @seealso [expected_hits()] for the with-replacement analogue,
#'   [unequal_prob_wor()] for sampling with these probabilities.
#'
#' @examples
#' # From size measures
#' size <- c(10, 20, 30, 40)
#' pik <- inclusion_prob(size, n = 2)
#' sum(pik)  # 2
#'
#' # From a design object
#' s <- unequal_prob_wor(pik, method = "cps")
#' inclusion_prob(s)
#'
#' @export
inclusion_prob <- function(x, ...) {
  UseMethod("inclusion_prob")
}

#' @rdname inclusion_prob
#' @export
inclusion_prob.wor <- function(x, ...) {
  if (nargs() > 1L) {
    .check_dots(...length(), ...names())
  }
  x$pik
}

#' @rdname inclusion_prob
#'
#' @section With-replacement designs:
#' `inclusion_prob()` applies only to without-replacement (`wor`)
#' designs. Calling it on a with-replacement design object (e.g. from
#' [equal_prob_wr()] or [unequal_prob_wr()]) is an error; use
#' [expected_hits()] to obtain the expected number of selections.
#'
#' @export
inclusion_prob.wr <- function(x, ...) {
  .abort(
    "'inclusion_prob()' applies to without-replacement (WOR) designs only. ",
    "For with-replacement designs, use 'expected_hits()' instead.",
    call. = FALSE
  )
}

#' @rdname inclusion_prob
#'
#' @details
#' When `x` is a numeric vector and `n` is provided, computes inclusion
#' probabilities via iterative capping: units with \eqn{\pi_k \ge 1}
#' are set to 1 (certainty selections) and the remaining probabilities
#' are recomputed with reduced \eqn{n}. The result sums to exactly
#' \eqn{n}, and a probability within rounding of 1 is returned as 1.
#' This differs from [expected_hits()], which does simple
#' proportional allocation without capping. Negative values in `x`
#' are treated as zero (with a warning).
#'
#' `n` may be any real number from 0 to the number of units with positive
#' size. A fractional `n` is the expected size of a random-size design,
#' such as Poisson sampling. Fixed-size samplers, [unequal_prob_wor()]
#' among them, require probabilities that sum to a whole number and refuse
#' others.
#'
#' @examples
#' # With certainty selections (large units)
#' size <- c(1, 1, 1, 100)
#' pik <- inclusion_prob(size, n = 2)
#' pik  # Unit 4 gets probability 1
#'
#' # The expected size of a random-size design need not be a whole number
#' pik <- inclusion_prob(rep(1, 10), n = 2.6)
#' sum(pik)  # 2.6
#' unequal_prob_wor(pik, method = "poisson")       # valid
#' try(unequal_prob_wor(pik, method = "sampford")) # refused: fixed size
#'
#' @export
inclusion_prob.default <- function(x, n, ...) {
  if (nargs() > 1L + !missing(n)) {
    .check_dots(...length(), ...names())
  }
  if (missing(n)) {
    .abort("'n' is required when 'x' is not a design object", call. = FALSE)
  }
  n <- .check_number(n, "n")
  if (n < 0) {
    .abort("'n' must be non-negative", call. = FALSE)
  }

  if (!is.numeric(x) || !is.null(dim(x))) {
    .abort("'x' must be a numeric vector", call. = FALSE)
  }

  if (n > length(x)) {
    .abort("'n' cannot exceed length of 'x'", call. = FALSE)
  }

  if (anyNA(x)) {
    .abort("there are missing values in 'x'", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    .abort("'x' values must be finite (no Inf or NaN)", call. = FALSE)
  }

  storage.mode(x) <- "double"
  neg <- x < 0
  if (any(neg)) {
    .warn(
      "there are ",
      sum(neg),
      " negative value(s); treated as zero",
      call. = FALSE
    )
  }
  # Counted here so that the refusal is classed; the C code keeps the
  # same check for direct calls
  n_pos <- sum(x > 0)
  if (n > n_pos) {
    .abort(
      sprintf(
        "'n' (%.15g) exceeds the number of units with positive size (%d)",
        n,
        n_pos
      ),
      call. = FALSE
    )
  }
  pik <- .Call(C_inclusion_prob, x, as.double(n))
  names(pik) <- names(x)
  pik
}

#' Expected Hits
#'
#' Compute expected hits from a size measure, or extract them from a
#' with-replacement design object.
#'
#' @param x A numeric vector of positive size measures, or a
#'   with-replacement design object (class `"wr"`).
#' @param n The desired sample size, a whole number. Every
#'   with-replacement sampler requires expected hits with a whole sum, so
#'   a fractional `n` gives hits that none of them can draw from.
#'   Required when `x` is a numeric
#'   vector, and it must not be supplied when `x` is a design object. A
#'   negative size in `x` is treated as zero with a warning, as in
#'   [inclusion_prob()].
#' @param ... Reserved for methods. The methods provided by sondage currently
#'   take no additional arguments.
#'
#' @return A numeric vector of expected hits. Values can exceed 1 for
#'   with-replacement designs. A value within rounding of a whole number
#'   of at least one is returned as that number.
#'
#' @seealso [inclusion_prob()] for the without-replacement analogue,
#'   [unequal_prob_wr()] for sampling with expected hits.
#'
#' @examples
#' # From size measures
#' x <- c(40, 80, 50, 60, 70)
#' hits <- expected_hits(x, n = 3)
#' sum(hits)  # 3
#'
#' # From a design object
#' s <- unequal_prob_wr(hits, method = "chromy")
#' expected_hits(s)
#'
#' @export
expected_hits <- function(x, ...) {
  UseMethod("expected_hits")
}

#' @rdname expected_hits
#' @export
expected_hits.default <- function(x, n, ...) {
  if (nargs() > 1L + !missing(n)) {
    .check_dots(...length(), ...names())
  }
  if (missing(n)) {
    .abort("'n' is required when 'x' is not a design object", call. = FALSE)
  }
  # Every with-replacement sampler needs a whole sum(hits)
  n <- .check_number(n, "n", integer = TRUE)
  if (n < 0) {
    .abort("'n' must be non-negative", call. = FALSE)
  }
  if (!is.numeric(x) || !is.null(dim(x))) {
    .abort("'x' must be a numeric vector", call. = FALSE)
  }
  # max(numeric(0)) warns and returns -Inf
  if (length(x) == 0L) {
    .abort("'x' must hold at least one size measure", call. = FALSE)
  }
  if (anyNA(x)) {
    .abort("there are missing values in 'x'", call. = FALSE)
  }
  if (any(!is.finite(x))) {
    .abort("'x' values must be finite (no Inf or NaN)", call. = FALSE)
  }
  # As inclusion_prob() does
  neg <- x < 0
  if (any(neg)) {
    .warn(
      "there are ",
      sum(neg),
      " negative value(s); treated as zero",
      call. = FALSE
    )
    x[neg] <- 0
  }
  if (max(x) == 0) {
    .abort("sum of 'x' must be positive", call. = FALSE)
  }
  # Scale by the largest size first so the result is invariant to
  # rescaling of x and immune to overflow/underflow of sum(x).
  xs <- x / max(x)
  .snap_whole(n * xs / .Call(C_sum_compensated, as.double(xs)))
}

#' @rdname expected_hits
#' @export
expected_hits.wr <- function(x, ...) {
  if (nargs() > 1L) {
    .check_dots(...length(), ...names())
  }
  .snap_whole(x$n * x$prob)
}

#' @rdname expected_hits
#' @export
expected_hits.wor <- function(x, ...) {
  .abort(
    "'expected_hits()' applies to with-replacement (WR) designs only. ",
    "For without-replacement designs, use 'inclusion_prob()' instead.",
    call. = FALSE
  )
}

#' Joint Inclusion Probabilities
#'
#' Computes the matrix of joint inclusion probabilities
#' \eqn{\pi_{ij} = P(i \in S \text{ and } j \in S)}{pi_ij = P(i in S and j in S)} for a
#' without-replacement sampling design.
#'
#' @param x A without-replacement design object (class `"wor"`), or a
#'   numeric vector of inclusion probabilities with `method`.
#' @param sampled_only If `TRUE`, return only the n x n submatrix for
#'   the sampled units (requires `nrep = 1`). Useful when N is large
#'   but n is manageable. Default `FALSE`.
#' @param ... Additional arguments passed to the `joint_fn` of methods
#'   registered via [register_method()].
#'
#' @details
#' The computation depends on the method stored in the design object:
#'
#' \describe{
#'   \item{Exact}{`cps` (probability-domain Poisson-binomial
#'     recurrences), `sampford` (elementary-symmetric recurrences),
#'     `systematic` (circular interval overlap, where an overlap within
#'     the rounding of the stored `pik` is returned as 0, see below), `poisson`
#'     (\eqn{\pi_{ij} = \pi_i \pi_j}{pi_ij = pi_i pi_j}), `srs`, and `bernoulli`.
#'     Also `brewer` when at most two draws remain after the units with
#'     \eqn{\pi_k = 1}{pi_k = 1}: with one draw no two of the other units
#'     occur together, and with two draws in the closed form of Brewer's
#'     two-unit procedure, whose joint probabilities equal those of Sampford's at
#'     \eqn{n = 2}{n = 2} (Brewer, 1975), and `brewer` with three draws or
#'     more on a small frame, where the law of the draws is enumerated.
#'     That covers every frame with at most 20 units of
#'     \eqn{0 < \pi_k < 1}{0 < pi_k < 1}, and larger frames with few draws.
#'     The exact rule, which `eps` does not affect, is stated in
#'     [method_spec()].}
#'   \item{Approximate}{`brewer` on a larger frame, `sps`, `pareto`,
#'     and `cube` use the
#'     high-entropy approximation (Brewer & Donadio, 2003, eq. 18):
#'     \eqn{\pi_{ij} \approx \pi_i \pi_j (c_i + c_j) / 2}{pi_ij ~ pi_i pi_j (c_i + c_j) / 2}.
#'     This guarantees symmetry,
#'     \eqn{\max(0, \pi_i + \pi_j - 1) \leq \pi_{ij} \leq \min(\pi_i, \pi_j)}{max(0, pi_i + pi_j - 1) <= pi_ij <= min(pi_i, pi_j)},
#'     and correct
#'     diagonal, but \strong{not} the marginal identity
#'     \eqn{\sum_{j \neq i} \pi_{ij} = (n-1)\pi_i}{sum_(j != i) pi_ij = (n - 1) pi_i}. A
#'     value of the formula below \eqn{\pi_i + \pi_j - 1}{pi_i + pi_j - 1},
#'     which no design can have, is raised to it. This happens at high
#'     sampling fractions. The defect is
#'     typically small but grows with skewed \eqn{\pi_k} and small
#'     \eqn{n}. A warning is issued when it exceeds 5% of \eqn{n}.
#'     The defect is measured on row sums of the formula before that
#'     raise, so errors that cancel within a
#'     row go unseen. With a \eqn{\pi_k}{pi_k} near 1 the approximation
#'     can be far off without a warning. It can also give
#'     \eqn{\pi_{ij} > \pi_i \pi_j}{pi_ij > pi_i pi_j} for a pair of units
#'     with large \eqn{\pi_k}{pi_k}, whatever the design has, so a
#'     Sen-Yates-Grundy variance estimate built on it can be negative.
#'     For `cube`, the approximation ignores strata and balancing
#'     constraints, see [balanced_wor()]. A cube design of random size,
#'     drawn with strata whose `pik` do not sum to whole numbers, has no
#'     approximation, and the call stops with an error of class
#'     `sondage_error_no_joint`.
#'     Use `method = "cps"` when exact second-order probabilities are
#'     needed. For `sps` and `pareto`, the approximation uses the
#'     stored target `pik`, not the exact finite-population
#'     probabilities.}
#'   \item{Not available}{`lpm2` and `scps` of [balanced_wor()], for which
#'     sondage computes no joint probabilities, and registered methods
#'     without a `joint_fn`. The call stops with an error of class
#'     `sondage_error_no_joint`.}
#' }
#'
#' For \strong{systematic PPS}, some off-diagonal entries may be
#' exactly zero (pairs that never co-occur). Values such as 0.2 or 1/3
#' have no exact double, so arcs that abut in the intended design overlap
#' by a rounding residue in the stored values. An overlap within the
#' rounding of the probabilities stored between the two units, a few
#' `.Machine$double.eps` times their sum, is therefore returned as 0. A
#' true overlap that small cannot be told apart from an intended zero and
#' is returned as 0 too. See [sampling_cov()].
#'
#' When `sampled_only = TRUE`, only the n x n submatrix for sampled
#' units is returned. All methods compute this directly without
#' allocating the full N x N matrix, so large N is feasible. The
#' marginal defect diagnostic
#' runs on both routes and warns on the same designs. On this route the
#' row sums of the full matrix are computed without forming it, in
#' O(N log N) time.
#'
#' Given a numeric vector of inclusion probabilities and a `method`, the
#' function computes what it would for a sample drawn with that method,
#' without a design object. This suits a caller that holds the
#' probabilities and the selected units of a sample drawn in pieces, such
#' as one stratum or stage at a time. `sample` takes the place of
#' `sampled_only = TRUE`, and the submatrix follows its order.
#'
#' An exact joint describes the design that is drawn, and a draw cannot
#' always meet `pik` exactly. `cps` meets it to its calibration tolerance
#' (see [unequal_prob_wor()]), and `sampford`, `systematic` and `brewer`
#' where it is exact to the rounding of `sum(pik)`. For these methods the
#' diagonal holds the first-order inclusion probabilities the design
#' realizes, not `pik`. The pairs of each row then sum to
#' \eqn{(n - 1)} times its diagonal entry, and [sampling_cov()], which
#' centers on that diagonal, has rows that sum to zero. For `systematic`,
#' a pair returned as 0 under the rule above leaves its two rows short by
#' its overlap. The other methods have `pik` on the diagonal. The stored
#' `pik` and [inclusion_prob()] are the supplied values for every method.
#'
#' For `cps`, the calibration warns with class
#' `sondage_warning_cps_calibration` when the targets cannot all be met.
#' The diagonal then differs from `pik` by up to the reported
#' `max_error`.
#'
#' @references
#' Brewer, K.R.W. (1975). A simple procedure for sampling pi-ps wor.
#'   \emph{Australian Journal of Statistics}, 17(3), 166-172.
#'
#' Brewer, K.R.W. and Donadio, M.E. (2003). The high entropy variance of
#'   the Horvitz-Thompson estimator. \emph{Survey Methodology}, 29(2),
#'   189-196.
#'
#' @return A symmetric N x N matrix (or n x n if `sampled_only = TRUE`)
#'   of joint inclusion probabilities. Diagonal entries are the
#'   first-order inclusion probabilities \eqn{\pi_i}: those the design
#'   realizes for the exact joints of `cps`, `sampford`, `systematic` and
#'   `brewer`, which equal `pik` to the tolerances given in
#'   Details, and `pik` itself otherwise. When the stored
#'   probability vector is named, those names are used as row and column
#'   names. An otherwise unnamed sampled-only matrix is labeled with the
#'   sampled population indices.
#'
#' @seealso [joint_expected_hits()] for the with-replacement analogue,
#'   [sampling_cov()] for the covariance matrix.
#'
#' @examples
#' pik <- c(0.2, 0.4, 0.6, 0.8)
#' s <- unequal_prob_wor(pik, method = "cps")
#' joint_inclusion_prob(s)
#'
#' # Only the n x n submatrix for sampled units
#' joint_inclusion_prob(s, sampled_only = TRUE)
#'
#' # From the probabilities alone, for units in a chosen order
#' joint_inclusion_prob(pik, method = "cps", sample = c(4, 2))
#'
#' @export
joint_inclusion_prob <- function(x, ...) {
  UseMethod("joint_inclusion_prob")
}

#' Refuse a design without a joint quantity, before the size guards
#'
#' A built-in method that declares `joint_probabilities = "none"` (the
#' spatial samplers, `balanced_wr()`), or a registered method without a
#' `joint_fn`, has no joint matrix at any size. Checked first, so a large
#' frame gets that error and not the dense-size one, which suggests a
#' smaller query. The message is the one these designs get on a small
#' frame, from `.registered_joint_or_stop()`.
#'
#' Whether a balanced method is declared fixed-size
#'
#' The built-in cube is, and a registered method says so at registration.
#' A design of such a method has a random size only when strata whose
#' sums are not whole demoted it.
#'
#' @noRd
.balanced_declared_fixed <- function(method) {
  if (is_registered_method(method)) {
    return(isTRUE(.method_registry[[method]]$fixed_size))
  }
  isTRUE(.balanced_specs[[method]]$fixed_size)
}

#' Whether a WR method's joint expected hits read nsim
#'
#' Only a registered method whose joint_fn declares `nsim`. No built-in
#' joint is simulated.
#'
#' @noRd
.joint_uses_nsim <- function(method) {
  if (!is_registered_method(method)) {
    return(FALSE)
  }
  fn <- .method_registry[[method]]$joint_fn
  !is.null(fn) && "nsim" %in% names(formals(fn))
}

#' Whether a WOR method's joint probabilities read eps
#'
#' The high-entropy methods do, and a registered method whose joint_fn
#' declares `eps`. Brewer is among them although its joint is exact with
#' at most two draws left: whether that holds depends on `pik`, and a refusal
#' that depends on the data would fail some strata of a caller that
#' passes one `eps` to all of them.
#'
#' @noRd
.joint_uses_eps <- function(method) {
  if (is_registered_method(method)) {
    fn <- .method_registry[[method]]$joint_fn
    return(!is.null(fn) && "eps" %in% names(formals(fn)))
  }
  method %in% .he_jip_methods
}

#' @noRd
.stop_if_no_joint <- function(x, quantity) {
  method <- x$method
  if (is_registered_method(method)) {
    if (is.null(.method_registry[[method]]$joint_fn)) {
      .stop_no_joint(method, quantity)
    }
    return(invisible())
  }
  specs <- if (!inherits(x, "balanced")) {
    NULL
  } else if (inherits(x, "wr")) {
    .balanced_wr_specs
  } else {
    .balanced_specs
  }
  if (identical(specs[[method]]$joint_probabilities, "none")) {
    .stop_no_joint(method, quantity)
  }
  invisible()
}

#' @rdname joint_inclusion_prob
#' @param eps High-entropy approximation boundary tolerance (default
#'   1e-6), used only by the HE-approximate methods (`brewer`, `sps`,
#'   `pareto`, `cube`) and by registered methods whose `joint_fn` takes
#'   `eps`. See [he_jip()]. Brewer's exact joint probabilities, with at most
#'   two draws left or on a small frame, do not read it. The other methods treat only
#'   exact 0/1 as excluded or certainty units, and refuse an `eps` given
#'   to them, here or through [sampling_cov()].
#' @export
joint_inclusion_prob.wor <- function(x, sampled_only = FALSE, eps = 1e-6, ...) {
  eps_given <- !missing(eps)
  sampled_only <- .check_flag(sampled_only, "sampled_only")
  builtin <- x$method %in%
    c(
      names(.wor_specs),
      names(.ep_wor_specs),
      names(.balanced_specs)
    )
  if (...length()) {
    if (builtin) {
      .check_dots(...length(), ...names())
    }
  }
  pik <- x$pik
  N <- x$N
  n <- x$n
  sample_idx <- x$sample
  eps <- .check_eps(eps)
  # Brewer's joint is exact in closed form with at most two draws, and by
  # enumeration when the frame is small enough
  brewer_exact <- if (identical(x$method, "brewer")) {
    .brewer_exact_route(pik)
  } else {
    "none"
  }

  # The high-entropy matrix assumes a fixed size, so a random-size
  # balanced design is refused before the size guards
  if (
    inherits(x, "balanced") &&
      !isTRUE(x$fixed_size) &&
      .balanced_declared_fixed(x$method)
  ) {
    what <- if (identical(x$method, "cube")) {
      "a cube design"
    } else {
      sprintf("a design of method '%s'", x$method)
    }
    approx <- if (identical(x$method, "cube")) {
      "the high-entropy approximation assumes"
    } else {
      "the method's joint_fn was registered for"
    }
    .abort(
      "joint_inclusion_prob not available for ",
      what,
      " of random ",
      "size: the strata do not have whole sums of pik, and ",
      approx,
      " a fixed size. Use Monte Carlo ",
      "estimates of the joint probabilities, or strata whose pik sum to ",
      "whole numbers.",
      class = "sondage_error_no_joint",
      data = list(method = x$method, quantity = "joint_inclusion_prob"),
      call. = FALSE
    )
  }
  .stop_if_no_joint(x, "joint_inclusion_prob")
  # An eps given to a method that does not read it is refused
  if (eps_given && !.joint_uses_eps(x$method)) {
    .abort(
      sprintf(
        if (is_registered_method(x$method)) {
          "'eps' has no effect for method '%s', whose joint_fn takes no 'eps'"
        } else {
          paste0(
            "'eps' has no effect for method '%s', whose joint ",
            "probabilities do not use the high-entropy approximation"
          )
        },
        x$method
      ),
      call. = FALSE
    )
  }

  if (sampled_only) {
    if (is.matrix(sample_idx) || is.list(sample_idx)) {
      .abort(
        "sampled_only = TRUE is not supported for batch designs (nrep > 1). ",
        "Use sampled_only = FALSE and subset manually:\n",
        "  pikl[s$sample[, i], s$sample[, i]] for fixed-size designs, or\n",
        "  pikl[s$sample[[i]], s$sample[[i]]] for random-size designs.",
        call. = FALSE
      )
    }
    sample_idx <- .check_design_units(sample_idx, length(pik))
    n_sampled <- length(sample_idx)
    if (n_sampled > 10000L) {
      .abort(
        sprintf(
          "n = %d is too large for dense joint probability computation (n x n = %.1f GB).",
          n_sampled,
          n_sampled^2 * 8 / 1e9
        ),
        class = "sondage_error_dense_too_large",
        data = list(size = n_sampled, bytes = n_sampled^2 * 8),
        call. = FALSE
      )
    }
  } else {
    if (N > 10000L) {
      .abort(
        sprintf(
          "N = %d is too large for dense joint probability computation (N x N = %.1f GB). ",
          N,
          N^2 * 8 / 1e9
        ),
        "Consider using sampled_only = TRUE to compute the n x n submatrix, or ",
        "approximation-based variance estimators for large populations.",
        class = "sondage_error_dense_too_large",
        data = list(size = N, bytes = N^2 * 8),
        call. = FALSE
      )
    }
  }

  if (sampled_only) {
    pikl <- switch(
      x$method,
      cps = .cps_check_calibration(
        .Call(C_cps_jip_sub, as.double(pik), as.integer(sample_idx)),
        "joint_inclusion_prob: "
      ),
      sampford = .Call(
        C_sampford_jip_sub,
        as.double(pik),
        as.integer(sample_idx)
      ),
      systematic = .Call(
        C_up_systematic_jip_sub,
        as.double(pik),
        as.integer(sample_idx)
      ),
      brewer = switch(
        brewer_exact,
        one = .brewer_one_jip(pik, sample_idx),
        two = .brewer_two_jip(pik, sample_idx),
        enumerate = .brewer_enum_jip(pik, sample_idx),
        .he_jip_sampled(pik, sample_idx, eps)
      ),
      sps = ,
      pareto = ,
      cube = .he_jip_sampled(pik, sample_idx, eps),
      poisson = {
        pik_s <- pik[sample_idx]
        J <- outer(pik_s, pik_s)
        diag(J) <- pik_s
        J
      },
      srs = {
        ns <- length(sample_idx)
        .jip_srs(n, N, ns)
      },
      bernoulli = {
        p <- pik[1]
        ns <- length(sample_idx)
        J <- matrix(p * p, ns, ns)
        diag(J) <- p
        J
      },
      .registered_joint_or_stop(
        x$method,
        pik,
        sample_idx,
        "joint_inclusion_prob",
        list(eps = eps),
        list(...),
        .design_registered_type(x)
      )
    )
  } else {
    pikl <- switch(
      x$method,
      cps = .cps_check_calibration(
        .Call(C_cps_jip, as.double(pik)),
        "joint_inclusion_prob: "
      ),
      sampford = .Call(C_sampford_jip, as.double(pik)),
      brewer = switch(
        brewer_exact,
        one = .brewer_one_jip(pik),
        two = .brewer_two_jip(pik),
        enumerate = .brewer_enum_jip(pik),
        .Call(C_high_entropy_jip, as.double(pik), as.double(eps))
      ),
      systematic = .Call(C_up_systematic_jip, as.double(pik)),
      sps = .Call(C_high_entropy_jip, as.double(pik), as.double(eps)),
      pareto = .Call(C_high_entropy_jip, as.double(pik), as.double(eps)),
      cube = .Call(C_high_entropy_jip, as.double(pik), as.double(eps)),
      poisson = {
        J <- outer(pik, pik)
        diag(J) <- pik
        J
      },
      srs = .jip_srs(n, N),
      bernoulli = {
        p <- pik[1]
        J <- matrix(p * p, N, N)
        diag(J) <- p
        J
      },
      .registered_joint_or_stop(
        x$method,
        pik,
        NULL,
        "joint_inclusion_prob",
        list(eps = eps),
        list(...),
        .design_registered_type(x)
      )
    )
  }

  # Sums over the samples can round one ulp above 1
  if (builtin) {
    pikl[pikl > 1] <- 1
  }

  # Both routes read the same row sums, those of the approximation before
  # the lift to the Frechet lower bound, computed without the matrix
  if (x$method %in% .he_jip_methods && brewer_exact == "none") {
    .warn_he_defect(.he_row_sums(pik, eps), pik, n)
  }

  labels <- if (sampled_only) {
    .joint_labels(pik, sample_idx)
  } else {
    .joint_labels(pik)
  }
  .set_joint_dimnames(pikl, labels)
}

#' @rdname joint_inclusion_prob
#' @export
joint_inclusion_prob.wr <- function(x, ...) {
  .abort(
    "'joint_inclusion_prob()' applies to without-replacement (WOR) designs only. ",
    "For with-replacement designs, use 'joint_expected_hits()' instead.",
    call. = FALSE
  )
}

#' @rdname joint_inclusion_prob
#' @param method For a numeric `x`, the without-replacement method whose
#'   joint inclusion probabilities are wanted: a method of
#'   [equal_prob_wor()], [unequal_prob_wor()] or [balanced_wor()], or a
#'   registered `"wor"` or `"balanced_wor"` method. `"srs"` and `"bernoulli"`
#'   need equal values in `x`.
#' @param sample For a numeric `x`, the distinct units whose submatrix is
#'   wanted, as indices into `x`, or `NULL` (the default) for the full
#'   N x N matrix. The submatrix follows the order of `sample`.
#' @export
joint_inclusion_prob.default <- function(
  x,
  method,
  sample = NULL,
  eps = 1e-6,
  ...
) {
  if (!is.numeric(x) || !is.null(dim(x))) {
    .abort(
      "'joint_inclusion_prob()' requires a WOR design object created by ",
      "'equal_prob_wor()', 'unequal_prob_wor()', or 'balanced_wor()', ",
      "or a numeric vector of inclusion probabilities with 'method'",
      call. = FALSE
    )
  }
  .check_numeric_joint_dots(...names())
  spec <- .numeric_joint_spec(method, wr = FALSE)
  .check_pik(x, fixed_size = spec$fixed_size)
  .check_equal_chance(x, spec)
  N <- length(x)
  n <- if (spec$fixed_size) as.integer(round(sum(x))) else sum(x)
  design <- .new_wor_sample(
    NULL,
    x,
    n,
    N,
    spec$method,
    spec$fixed_size,
    spec$prob_class,
    extra_class = spec$extra_class
  )
  # eps only when the caller gave it, so the WOR method can refuse an eps
  # the method does not use
  eps_missing <- missing(eps)
  jip <- function(...) {
    if (eps_missing) {
      joint_inclusion_prob.wor(design, ...)
    } else {
      joint_inclusion_prob.wor(design, eps = eps, ...)
    }
  }
  if (is.null(sample)) {
    return(jip(...))
  }
  units <- .check_joint_units(sample, N)
  design$sample <- sort(units)
  J <- jip(sampled_only = TRUE, ...)
  .reorder_joint(J, units)
}

#' Joint Expected Hits
#'
#' Computes the matrix of pairwise expectations \eqn{E(n_i n_j)} for a
#' with-replacement sampling design, where \eqn{n_k} is the number of
#' times unit \eqn{k} is selected.
#'
#' @param x A with-replacement design object (class `"wr"`), or a numeric
#'   vector of expected hits with `method`.
#' @param sampled_only If `TRUE`, return only the submatrix for units
#'   selected at least once (requires `nrep = 1`). Useful when N is
#'   large but the number of distinct selected units is manageable.
#'   Default `FALSE`.
#' @param ... Additional arguments passed to the `joint_fn` of methods
#'   registered via [register_method()].
#'
#' @details
#' The computation depends on the method:
#'
#' \describe{
#'   \item{Exact}{`multinomial`
#'     (\eqn{E(n_i n_j) = n(n-1) p_i p_j}), `srs`
#'     (\eqn{E(n_i n_j) = n(n-1)/N^2}), `systematic_mr`, from the
#'     whole part of each unit's expected hits and the overlap of the arcs
#'     the units cover on the systematic walk, and `chromy`. For
#'     `systematic_mr`, two units below one expected hit whose arcs do not
#'     overlap are never selected together, and their entry is exactly
#'     zero. As for `systematic` in [joint_inclusion_prob()], an overlap
#'     within the rounding of the stored expected hits is returned as 0.}
#'   \item{Not available}{`cube` of [balanced_wr()] stops with an error
#'     of class `sondage_error_no_joint`.}
#' }
#'
#' For `chromy`, each unit receives the whole part of its expected hits
#' with certainty, and Chromy's sequential procedure, started at a random
#' unit of the circular list, selects among the fractional parts. That
#' randomized procedure has the closed-form joint probabilities of
#' Chauvet (2021), which are computed without simulation, in
#' \eqn{O(N (n + n_s^2))}{O(N (n + n_s^2))} time for the n_s x n_s
#' submatrix and \eqn{O(N^3)}{O(N^3)} at most for the full matrix. Every
#' pair of units below one expected hit has a positive entry, except when
#' the fractional parts sum to 1, so that a single unit is drawn among
#' them.
#'
#' The matrices of `chromy` and `systematic_mr` describe the design that
#' is drawn. Its expected hits equal the ones asked for to rounding, and
#' [sampling_cov()] centers on them, so its rows sum to zero.
#'
#' When `sampled_only = TRUE`, only the submatrix for units with
#' `hits > 0` is returned, in population order. All methods compute it
#' directly without allocating the full N x N matrix.
#'
#' Given a numeric vector of expected hits and a `method`, the function
#' computes what it would for a sample drawn with that method, without a
#' design object. `sample` takes the place of `sampled_only = TRUE`, and
#' the submatrix follows its order.
#'
#' @references
#' Chauvet, G. (2021). A note on Chromy's sampling procedure.
#'   \emph{Journal of Survey Statistics and Methodology}, 9(5), 1050-1061.
#'   \doi{10.1093/jssam/smaa025}
#'
#' @return A symmetric N x N matrix (or n_s x n_s if
#'   `sampled_only = TRUE`, where n_s is the number of distinct
#'   selected units). Diagonal entries are \eqn{E(n_i^2)} and
#'   off-diagonal entries are \eqn{E(n_i n_j)}. When the stored probability
#'   vector is named, those names are used as row and column names. An
#'   otherwise unnamed sampled-only matrix is labeled with the selected
#'   population indices.
#'
#' @seealso [joint_inclusion_prob()] for the without-replacement analogue,
#'   [sampling_cov()] for the covariance matrix.
#'
#' @examples
#' x <- c(40, 80, 50, 60, 70)
#' hits <- expected_hits(x, n = 3)
#' s <- unequal_prob_wr(hits, method = "chromy")
#' joint_expected_hits(s)
#'
#' # Only the submatrix for selected units
#' joint_expected_hits(s, sampled_only = TRUE)
#'
#' # From the expected hits alone, for units in a chosen order
#' joint_expected_hits(hits, method = "chromy", sample = c(5, 1, 3))
#'
#' @export
joint_expected_hits <- function(x, ...) UseMethod("joint_expected_hits")

#' @rdname joint_expected_hits
#'
#' @param nsim Number of simulations, passed to the `joint_fn` of a
#'   registered method that declares an `nsim` argument (default 10000).
#'   No built-in method simulates its joint expected hits, so an `nsim`
#'   given to one is an error, here or through [sampling_cov()], as it is
#'   for a registered `joint_fn` that takes no `nsim`.
#'
#' @export
joint_expected_hits.wr <- function(
  x,
  sampled_only = FALSE,
  nsim = 10000L,
  ...
) {
  pikl <- if (missing(nsim)) {
    .wr_joint(x, sampled_only = sampled_only, ...)
  } else {
    .wr_joint(x, sampled_only = sampled_only, nsim = nsim, ...)
  }
  attr(pikl, "realized") <- NULL
  pikl
}

#' Joint expected hits with the realized means attached
#'
#' The work of `joint_expected_hits.wr()`. For `"chromy"` and
#' `"systematic_mr"` the matrix carries the attribute `realized`, the
#' expected hits of the design that is drawn, for the units of the
#' matrix. They differ from `n * prob` by the rounding of the split into
#' whole and fractional parts, and `sampling_cov()` centers on them. The
#' generic drops the attribute.
#'
#' @noRd
.wr_joint <- function(x, sampled_only = FALSE, nsim, ...) {
  sampled_only <- .check_flag(sampled_only, "sampled_only")
  nsim_given <- !missing(nsim)
  if (!nsim_given) {
    nsim <- 10000L
  }
  if (.check_number(nsim, "nsim", integer = TRUE) < 1L) {
    .abort("'nsim' must be a positive integer", call. = FALSE)
  }
  # An nsim given to a method that does not read it is refused, as eps is
  if (nsim_given && !.joint_uses_nsim(x$method)) {
    .abort(
      sprintf(
        if (is_registered_method(x$method)) {
          "'nsim' has no effect for method '%s', whose joint_fn takes no 'nsim'"
        } else {
          paste0(
            "'nsim' has no effect for method '%s', whose joint expected ",
            "hits are computed without simulation"
          )
        },
        x$method
      ),
      call. = FALSE
    )
  }
  if (...length()) {
    builtin <- x$method %in% c(names(.wr_specs), names(.ep_wr_specs))
    if (builtin) {
      .check_dots(...length(), ...names())
    }
  }
  prob <- x$prob
  n <- x$n
  N <- x$N
  .stop_if_no_joint(x, "joint_expected_hits")

  if (sampled_only) {
    if (is.matrix(x$sample) || is.list(x$sample)) {
      .abort(
        "sampled_only = TRUE is not supported for batch designs (nrep > 1). ",
        "Use sampled_only = FALSE and subset manually:\n",
        "  pikl[s$sample[, i], s$sample[, i]] for fixed-size designs, or\n",
        "  pikl[s$sample[[i]], s$sample[[i]]] for random-size designs.",
        call. = FALSE
      )
    }
    if (length(x$hits) != length(prob)) {
      .abort(
        sprintf(
          "the design's $hits must have one count per unit, N = %d",
          length(prob)
        ),
        call. = FALSE
      )
    }
    sample_idx <- which(x$hits > 0)
    n_sampled <- length(sample_idx)
    if (n_sampled > 10000L) {
      .abort(
        sprintf(
          "n = %d is too large for dense joint probability computation (n x n = %.1f GB).",
          n_sampled,
          n_sampled^2 * 8 / 1e9
        ),
        class = "sondage_error_dense_too_large",
        data = list(size = n_sampled, bytes = n_sampled^2 * 8),
        call. = FALSE
      )
    }
  } else {
    if (N > 10000L) {
      .abort(
        sprintf(
          "N = %d is too large for dense joint probability computation (N x N = %.1f GB). ",
          N,
          N^2 * 8 / 1e9
        ),
        "Consider using sampled_only = TRUE to compute the n x n submatrix, or ",
        "approximation-based variance estimators for large populations.",
        class = "sondage_error_dense_too_large",
        data = list(size = N, bytes = N^2 * 8),
        call. = FALSE
      )
    }
  }

  pikl <- if (sampled_only) {
    prob_s <- prob[sample_idx]
    switch(
      x$method,
      chromy = .Call(
        C_chromy_joint_exact,
        as.double(prob),
        as.integer(n),
        as.integer(sample_idx)
      ),
      multinomial = {
        pikl <- n * (n - 1) * outer(prob_s, prob_s)
        diag(pikl) <- n * prob_s * (1 - prob_s) + (n * prob_s)^2
        pikl
      },
      systematic_mr = .Call(
        C_wr_systematic_jeh_sub,
        as.double(n * prob),
        as.integer(n),
        as.integer(sample_idx)
      ),
      srs = {
        p <- 1 / N
        ns <- n_sampled
        pikl <- matrix(n * (n - 1) * p * p, ns, ns)
        diag(pikl) <- n * p * (1 - p) + (n * p)^2
        pikl
      },
      .registered_joint_or_stop(
        x$method,
        n * prob,
        sample_idx,
        "joint_expected_hits",
        list(nsim = nsim),
        list(...),
        .design_registered_type(x)
      )
    )
  } else {
    switch(
      x$method,
      chromy = .Call(
        C_chromy_joint_exact,
        as.double(prob),
        as.integer(n),
        NULL
      ),
      multinomial = {
        pikl <- n * (n - 1) * outer(prob, prob)
        diag(pikl) <- n * prob * (1 - prob) + (n * prob)^2
        pikl
      },
      systematic_mr = .Call(
        C_wr_systematic_jeh,
        as.double(n * prob),
        as.integer(n)
      ),
      srs = {
        p <- 1 / N
        pikl <- matrix(n * (n - 1) * p * p, N, N)
        diag(pikl) <- n * p * (1 - p) + (n * p)^2
        pikl
      },
      .registered_joint_or_stop(
        x$method,
        n * prob,
        NULL,
        "joint_expected_hits",
        list(nsim = nsim),
        list(...),
        .design_registered_type(x)
      )
    )
  }

  labels <- if (sampled_only) {
    .joint_labels(prob, sample_idx)
  } else {
    .joint_labels(prob)
  }
  .set_joint_dimnames(pikl, labels)
}

#' @rdname joint_expected_hits
#' @export
joint_expected_hits.wor <- function(x, ...) {
  .abort(
    "'joint_expected_hits()' applies to with-replacement (WR) designs only. ",
    "For without-replacement designs, use 'joint_inclusion_prob()' instead.",
    call. = FALSE
  )
}

#' @rdname joint_expected_hits
#' @param method For a numeric `x`, the with-replacement method whose
#'   joint expected hits are wanted: a method of [equal_prob_wr()] or
#'   [unequal_prob_wr()], or a registered `"wr"` method. `"srs"` needs
#'   equal values in `x`.
#' @param sample For a numeric `x`, the distinct units whose submatrix is
#'   wanted, as indices into `x`, or `NULL` (the default) for the full
#'   N x N matrix. The submatrix follows the order of `sample`.
#' @export
joint_expected_hits.default <- function(
  x,
  method,
  sample = NULL,
  nsim = 10000L,
  ...
) {
  if (!is.numeric(x) || !is.null(dim(x))) {
    .abort(
      "'joint_expected_hits()' requires a WR design object created by ",
      "'equal_prob_wr()' or 'unequal_prob_wr()', or a numeric vector of ",
      "expected hits with 'method'",
      call. = FALSE
    )
  }
  .check_numeric_joint_dots(...names())
  spec <- .numeric_joint_spec(method, wr = TRUE)
  n <- .check_hits(x)
  .check_equal_chance(x, spec)
  N <- length(x)
  units <- if (is.null(sample)) NULL else .check_joint_units(sample, N)
  # The WR route takes the submatrix from the units with hits > 0
  hits <- integer(N)
  if (!is.null(units)) {
    hits[units] <- 1L
  }
  design <- .new_wr_sample(
    units,
    x / sum(x),
    hits,
    n,
    N,
    spec$method,
    spec$fixed_size,
    spec$prob_class,
    # The class marks the cube as a method with no joint
    extra_class = spec$extra_class
  )
  # nsim only when the caller gave it, so that one given to a method that
  # does not read it is refused
  nsim_missing <- missing(nsim)
  jeh <- function(...) {
    if (nsim_missing) {
      joint_expected_hits.wr(design, ...)
    } else {
      joint_expected_hits.wr(design, nsim = nsim, ...)
    }
  }
  if (is.null(units)) {
    return(jeh(...))
  }
  J <- jeh(sampled_only = TRUE, ...)
  .reorder_joint(J, units)
}

#' Refuse the design-object ways of choosing units on a numeric route
#'
#' A numeric vector has no `$sample`, so `sampled_only = TRUE` returned
#' a 0 x 0 matrix with replacement and an error about the design's
#' `$sample` without, and a `sample_idx` in `...` was refused with advice
#' to use `sampled_only`. Both now point to `sample`.
#'
#' @noRd
.check_numeric_joint_dots <- function(names) {
  if ("sampled_only" %in% names) {
    .abort(
      "'sampled_only' applies to a design object; with a numeric vector, ",
      "give the units with 'sample'",
      call. = FALSE
    )
  }
  if ("sample_idx" %in% names) {
    .abort(
      "'sample_idx' cannot be passed in '...'; give the units with 'sample'",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Registered type a design was drawn with, from its classes
#'
#' A registered method is `"wr"`, `"balanced_wor"` or `"wor"`, and the
#' dispatcher of each builds the classes read here.
#'
#' @noRd
.design_registered_type <- function(x) {
  if (inherits(x, "wr")) {
    "wr"
  } else if (inherits(x, "balanced")) {
    "balanced_wor"
  } else {
    "wor"
  }
}

#' Method of a numeric route to the joint generics
#'
#' Resolves `method` among the dispatchers of one family, without
#' replacement for `joint_inclusion_prob()` or with replacement for
#' `joint_expected_hits()`, so that a name shared within the family
#' (`"systematic"`) has one joint computation and a name shared across
#' families (`"srs"`) is read in the family of the generic.
#'
#' @noRd
.numeric_joint_spec <- function(method, wr) {
  generic <- if (wr) "joint_expected_hits()" else "joint_inclusion_prob()"
  if (missing(method)) {
    .abort(
      sprintf("'method' is required when 'x' is a numeric vector"),
      call. = FALSE
    )
  }
  method <- .check_method_name(method, "method")
  family <- if (wr) {
    c("equal_prob_wr", "unequal_prob_wr", "balanced_wr")
  } else {
    c("equal_prob_wor", "unequal_prob_wor", "balanced_wor")
  }
  if (is_registered_method(method)) {
    type <- .method_registry[[method]]$type
    if ((type == "wr") != wr) {
      .abort(
        sprintf(
          "method '%s' is registered as type '%s'; use %s",
          method,
          type,
          if (wr) "joint_inclusion_prob()" else "joint_expected_hits()"
        ),
        call. = FALSE
      )
    }
    return(list(
      method = method,
      fixed_size = .method_registry[[method]]$fixed_size,
      prob_class = "unequal_prob",
      extra_class = if (type == "balanced_wor") "balanced" else character(0),
      equal = FALSE
    ))
  }
  found <- family[vapply(
    family,
    function(d) !is.null(.dispatcher_specs[[d]][[method]]),
    logical(1)
  )]
  if (!length(found)) {
    other <- setdiff(names(.dispatcher_specs), family)
    if (
      any(vapply(
        other,
        function(d) !is.null(.dispatcher_specs[[d]][[method]]),
        logical(1)
      ))
    ) {
      .abort(
        sprintf(
          "method '%s' is not %s replacement; use %s",
          method,
          if (wr) "with" else "without",
          if (wr) "joint_inclusion_prob()" else "joint_expected_hits()"
        ),
        call. = FALSE
      )
    }
    .stop_unknown_method(method)
  }
  # "systematic" is in both families; the unequal one makes no claim on x
  d <- if ("unequal_prob_wor" %in% found) "unequal_prob_wor" else found[[1L]]
  list(
    method = method,
    fixed_size = isTRUE(.dispatcher_specs[[d]][[method]]$fixed_size),
    prob_class = if (startsWith(d, "equal_prob")) {
      "equal_prob"
    } else {
      "unequal_prob"
    },
    extra_class = if (startsWith(d, "balanced")) "balanced" else character(0),
    equal = startsWith(d, "equal_prob")
  )
}

#' Equal-probability methods read one chance, so they need equal values
#' @noRd
.check_equal_chance <- function(x, spec) {
  if (!spec$equal || length(x) < 2L) {
    return(invisible(NULL))
  }
  if (max(x) - min(x) > 16 * .Machine$double.eps * max(1, abs(x[[1L]]))) {
    .abort(
      sprintf(
        "method '%s' is an equal-probability method, so 'x' must hold one value",
        spec$method
      ),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Units of a numeric route's submatrix
#' @noRd
.check_joint_units <- function(sample, N) {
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
        "'sample' must hold distinct unit indices between 1 and length(x) = %d",
        N
      ),
      call. = FALSE
    )
  }
  as.integer(sample)
}

#' Put a submatrix computed on sort(units) into the order of units
#' @noRd
.reorder_joint <- function(J, units) {
  ord <- match(units, sort(units))
  J[ord, ord, drop = FALSE]
}

#' Sampling Covariance Matrix
#'
#' Computes the sampling covariance matrix used in variance estimation.
#'
#' For without-replacement designs:
#' \eqn{\Delta_{ij} = \pi_{ij} - \pi_i \pi_j}{Delta_ij = pi_ij - pi_i pi_j}.
#' The \eqn{\pi_i}{pi_i} are the diagonal of [joint_inclusion_prob()]. For
#' an exact joint these are the probabilities the design realizes, which
#' equal `pik` to a tolerance stated there, so the matrix is the
#' covariance of the selection indicators of the design that is drawn and
#' its rows sum to zero for a fixed size.
#'
#' For with-replacement designs:
#' \eqn{E(n_i n_j) - E(n_i) E(n_j)}. For `chromy` and `systematic_mr` the
#' \eqn{E(n_i)} are the expected hits the design realizes, as described
#' in [joint_expected_hits()].
#'
#' When `weighted = TRUE`, returns the Sen-Yates-Grundy check quantities:
#' \eqn{1 - \pi_i \pi_j / \pi_{ij}}{1 - pi_i pi_j / pi_ij} for WOR,
#' \eqn{1 - E(n_i) E(n_j) / E(n_i n_j)} for WR. The Sen-Yates-Grundy
#' estimator assumes a fixed sample size. For `bernoulli`, `poisson` and
#' other random-size designs, use the Horvitz-Thompson form of the
#' variance with the raw covariance.
#'
#' @param x A sampling design object (class `"sondage_sample"`). A numeric
#'   vector is refused, since `sampling_cov()` has no numeric route,
#'   unlike the joint generics.
#' @param weighted If `FALSE` (default), returns the raw covariance matrix.
#'   If `TRUE`, returns the weighted check quantities used in the
#'   Sen-Yates-Grundy variance estimator.
#' @param sampled_only If `TRUE`, compute only the submatrix for sampled
#'   units. Passed to [joint_inclusion_prob()] or [joint_expected_hits()].
#'   Default `FALSE`.
#' @param ... Additional arguments passed to [joint_inclusion_prob()] or
#'   [joint_expected_hits()].
#'
#' @details
#' Accuracy depends on the underlying joint probabilities. For `cps`,
#' `sampford`, `systematic`, `poisson`, `srs`, `bernoulli`, `multinomial`,
#' `systematic_mr` and `chromy`, joint probabilities or pairwise
#' expectations are exact and so is the covariance, and for `brewer` when
#' at most two draws remain after its certainty units or the frame is small. For
#' `brewer` otherwise, `sps`, `pareto`, and `cube` of [balanced_wor()], they use the
#' high-entropy approximation. `lpm2`, `scps` and `cube` of [balanced_wr()]
#' expose no joint probabilities, so `sampling_cov()` stops with an error
#' for them. See [joint_inclusion_prob()] and [joint_expected_hits()].
#'
#' Some designs (notably systematic PPS) produce \eqn{\pi_{ij} = 0}{pi_ij = 0} for
#' pairs that never co-occur, and `systematic_mr` gives such pairs zero
#' pairwise expected hits. When `weighted = TRUE`, the SYG quantity
#' \eqn{1 - \pi_i \pi_j / \pi_{ij}}{1 - pi_i pi_j / pi_ij} is undefined for such pairs and
#' set to `NA` with a warning. The raw covariance (`weighted = FALSE`)
#' is unaffected. The Sen-Yates-Grundy estimator is not applicable
#' for these designs (\enc{Tillé}{Tille}, 2006, Ch. 5).
#'
#' With `sampled_only = TRUE`, the matrix covers the pairs of sampled
#' units only. Two units that never occur together are never both in a
#' sample, so the submatrix has no such pair even for a design that has
#' them, and the absence of the warning on that route says nothing about
#' whether the Sen-Yates-Grundy estimator applies. The `joint_zeros`
#' element of [method_spec()] states it for the method: `"none"`,
#' `"possible"` or `"unknown"`.
#'
#' @return A symmetric N x N matrix (or n x n if `sampled_only = TRUE`).
#'   For WOR designs with `weighted = FALSE`, off-diagonal entries are
#'   typically negative for well-behaved designs. With `weighted = TRUE`,
#'   off-diagonal entries are typically non-positive (entries where
#'   \eqn{\pi_{ij} = 0}{pi_ij = 0} are set to `NA`). Unit labels are inherited from
#'   the underlying joint matrix.
#'
#' @references
#' Chromy, J.R. (2009). Some generalizations of the Horvitz-Thompson
#'   estimator. \emph{Proceedings of the Survey Research Methods Section,
#'   American Statistical Association}.
#'
#' \enc{Tillé}{Tille}, Y. (2006). \emph{Sampling Algorithms}. Springer.
#'
#' @seealso [joint_inclusion_prob()] for the without-replacement joint
#'   probabilities this is computed from, [joint_expected_hits()] for the
#'   with-replacement analogue.
#'
#' @examples
#' pik <- c(0.2, 0.4, 0.6, 0.8)
#' s <- unequal_prob_wor(pik, method = "cps")
#'
#' # Raw covariance
#' sampling_cov(s)
#'
#' # SYG check quantities
#' sampling_cov(s, weighted = TRUE)
#'
#' # Covariance for sampled units only
#' sampling_cov(s, sampled_only = TRUE)
#'
#' @export
sampling_cov <- function(x, ...) {
  UseMethod("sampling_cov")
}

#' @rdname sampling_cov
#' @export
sampling_cov.wor <- function(x, weighted = FALSE, sampled_only = FALSE, ...) {
  weighted <- .check_flag(weighted, "weighted")
  sampled_only <- .check_flag(sampled_only, "sampled_only")
  # Dispatch from the caller, so a method defined there is found
  pikl <- do.call(
    joint_inclusion_prob,
    list(x, sampled_only = sampled_only, ...),
    envir = parent.frame()
  )
  # The exact built-in joints carry the realized marginals on their
  # diagonal; the others are centered on pik
  builtin <- x$method %in%
    c(names(.wor_specs), names(.ep_wor_specs), names(.balanced_specs))
  pik <- if (builtin) {
    unname(diag(pikl))
  } else if (sampled_only) {
    x$pik[x$sample]
  } else {
    x$pik
  }
  if (weighted) {
    pip <- outer(pik, pik)
    zero <- pikl == 0 & pip > 0
    if (any(zero[lower.tri(zero)])) {
      .warn(
        "Some joint inclusion probabilities are zero while marginal ",
        "probabilities are positive. The Sen-Yates-Grundy variance ",
        "estimator is not applicable for this design (e.g. systematic ",
        "sampling). Affected entries are set to NA. Consider using an ",
        "approximation-based variance estimator instead.",
        class = "sondage_warning_zero_joint",
        call. = FALSE
      )
    }
    # Handle 0/0 case (both pikl and pip are zero)
    both_zero <- pikl == 0 & pip == 0
    m <- 1 - pip / pikl
    m[zero] <- NA_real_
    m[both_zero] <- NA_real_
    diag(m) <- ifelse(pik == 0, NA_real_, 1 - pik)
    m
  } else {
    pikl - outer(pik, pik)
  }
}

#' @rdname sampling_cov
#' @export
sampling_cov.wr <- function(x, weighted = FALSE, sampled_only = FALSE, ...) {
  weighted <- .check_flag(weighted, "weighted")
  sampled_only <- .check_flag(sampled_only, "sampled_only")
  # A subclass method, also one defined by the caller, supplies its matrix
  caller <- parent.frame()
  own <- NULL
  for (cl in class(x)) {
    own <- utils::getS3method(
      "joint_expected_hits",
      cl,
      optional = TRUE,
      envir = caller
    )
    if (!is.null(own)) break
  }
  pikl <- if (identical(own, joint_expected_hits.wr)) {
    .wr_joint(x, sampled_only = sampled_only, ...)
  } else {
    do.call(
      joint_expected_hits,
      list(x, sampled_only = sampled_only, ...),
      envir = caller
    )
  }
  # chromy and systematic_mr are centered on the expected hits they realize
  ehits <- attr(pikl, "realized")
  attr(pikl, "realized") <- NULL
  if (is.null(ehits)) {
    ehits <- if (sampled_only) {
      expected_hits(x)[which(x$hits > 0)]
    } else {
      expected_hits(x)
    }
  }
  if (weighted) {
    eep <- outer(ehits, ehits)
    zero <- pikl == 0 & eep > 0
    if (any(zero[lower.tri(zero)])) {
      .warn(
        "Some pairwise expected hits are zero while marginal expected ",
        "hits are positive. The weighted covariance is undefined for ",
        "these entries. Affected entries are set to NA.",
        class = "sondage_warning_zero_joint",
        call. = FALSE
      )
    }
    both_zero <- pikl == 0 & eep == 0
    m <- 1 - eep / pikl
    m[zero] <- NA_real_
    m[both_zero] <- NA_real_
    d <- diag(pikl)
    diag(m) <- ifelse(d == 0, NA_real_, 1 - ehits^2 / d)
    m
  } else {
    pikl - outer(ehits, ehits)
  }
}

#' @rdname sampling_cov
#' @export
sampling_cov.default <- function(x, ...) {
  .abort(
    "'sampling_cov()' requires a design object created by one of the ",
    "sampling functions ('equal_prob_wor()', 'equal_prob_wr()', ",
    "'unequal_prob_wor()', 'unequal_prob_wr()', 'balanced_wor()', or ",
    "'balanced_wr()').",
    call. = FALSE
  )
}

#' Marginal defect diagnostic for the high-entropy approximation
#'
#' `row_sums` are the row sums of the full N x N matrix that
#' `C_high_entropy_jip` returns, so both routes of
#' `joint_inclusion_prob()` warn on the same designs.
#'
#' @noRd
.warn_he_defect <- function(row_sums, pik, n) {
  if (round(n) < 2L) {
    return(invisible(NULL))
  }
  defect <- max(abs(row_sums - n * pik))
  if (defect / n > 0.05) {
    .warn(
      sprintf(
        "High-entropy approximation: marginal defect = %.4f (%.1f%% of n). ",
        defect,
        100 * defect / n
      ),
      "The marginal identity sum(pi_ij, j!=i) = (n-1)*pi_i is not well ",
      "satisfied for this pik vector. Consider using method = \"cps\" for ",
      "exact joint inclusion probabilities.",
      class = "sondage_warning_high_entropy_defect",
      data = list(defect = defect),
      call. = FALSE
    )
  }
  invisible(NULL)
}

#' Row sums of the high-entropy joint matrix, without the matrix
#'
#' Returns the row sums of the matrix of `C_high_entropy_jip` before its
#' last step, the lift of each pair to `pi_i + pi_j - 1`, in O(N log N)
#' time and O(N) memory, so the marginal defect can be checked when N is
#' too large for the matrix. Both routes of `joint_inclusion_prob()` read
#' these, so they warn on the same designs. The lift only happens at high
#' sampling fractions and moves an entry toward any valid design's joint.
#'
#' Before the lift, the matrix has `pik` on the diagonal, `min(pi_i, pi_l)` in the rows and
#' columns of certainty units (`pik >= 1 - eps`), zero for the other pairs
#' that involve a unit at or below `eps`, and for two valid units
#' `clamp(f_ij, 0, min(pi_i, pi_j))` with
#' `f_ij = pi_i pi_j (c_i + c_j) / 2` and `c_k = (n - 1) / (A - B pi_k)`,
#' where `n` is the sum over valid units, `B = (2n - 1) / (n - 1) > 0` and
#' `A = n + sum(pi^2) / (n - 1)`.
#'
#' `c` increases in `pi` on each side of the pole `A / B`, and is negative
#' above it, so the valid units form at most two pieces that are sorted
#' by `pi` and by `c` at once. Unit k's denominator times `n - 1` is
#' `S^2 - S + SS`, with `S` and `SS` the sum and sum of squares of the
#' other valid units, so a unit lies above the pole only when the others
#' sum to less than 1. That needs a valid sum below 2, as when `eps`
#' classes a unit near 1 as certain. For row i, with `a = c_i`, a pair is
#' clamped to 0 when `c_j < -a`. When `pi_j <= pi_i` it is clamped to
#' `pi_j` when `c_j > 2 / pi_i - a`. When `pi_j > pi_i` it is clamped to
#' `pi_i` when `pi_j (a + c_j) > 2`, which is monotone within a piece once
#' `a + c_j >= 0`. Each piece then splits into at most three ranges, found
#' by binary search, and the unclamped range sums to
#' `pi_i / 2 * (a * sum(pi_j) + sum(pi_j c_j))` from prefix sums. The
#' summand is continuous at each boundary, so a comparison that rounds the
#' other way changes a row sum by rounding error only.
#'
#' The C code replaces a denominator below 1e-15 in absolute value by
#' 1e-15, which breaks the monotonicity. Units it touches are summed
#' directly, at O(N) each.
#'
#' @noRd
.he_row_sums <- function(pik, eps) {
  N <- length(pik)
  hi <- .he_certain_from(pik, eps)
  cert <- pik >= hi
  valid <- pik > eps & pik < hi
  n_cert <- sum(cert)
  out <- pik

  # Certainty rows: the sum over l of min(pi_i, pi_l)
  if (n_cert > 0L) {
    srt <- sort(pik)
    below <- findInterval(pik[cert], srt, left.open = TRUE)
    out[cert] <- c(0, cumsum(srt))[below + 1L] + pik[cert] * (N - below)
  }
  # Other rows: diagonal, plus pi_i for each certainty partner
  out[!cert] <- pik[!cert] * (1 + n_cert)

  n <- sum(pik[valid])
  if (sum(valid) < 2L || n <= 1 + eps) {
    return(out)
  }
  he <- .he_ck(pik, valid)
  ck <- he$ck
  patched <- he$patched

  vi <- which(valid)
  pv <- pik[vi]
  av <- ck[vi]
  pair_sum <- numeric(length(vi))

  # Sum of clamp(f_ij) over j in one piece (sorted by p, hence by c), for
  # every valid row at once
  piece_sums <- function(idx) {
    ord <- idx[order(pik[idx])]
    pg <- pik[ord]
    cg <- ck[ord]
    m <- length(ord)
    if (is.unsorted(cg)) {
      .abort(
        "internal error: high-entropy coefficients are not monotone",
        call. = FALSE
      )
    }
    P <- c(0, cumsum(pg))
    Q <- c(0, cumsum(pg * cg))
    k0 <- findInterval(pv, pg)
    n_low <- findInterval(-av, cg, left.open = TRUE)
    # Left part, p_j <= p_i: [1, lL] to 0, (lL, uL] unclamped, (uL, k0] to p_j
    lL <- pmin(k0, n_low)
    uL <- pmax(lL, pmin(k0, findInterval(2 / pv - av, cg)))
    left <- pv /
      2 *
      (av * (P[uL + 1L] - P[lL + 1L]) + (Q[uL + 1L] - Q[lL + 1L])) +
      (P[k0 + 1L] - P[uL + 1L])
    # Right part, p_j > p_i: (k0, lR] to 0, (lR, t) unclamped, [t, m] to p_i,
    # with t the first index where p_j (a + c_j) > 2
    lR <- pmax(k0, n_low)
    lo <- lR
    hi <- rep(m + 1L, length(pv))
    open <- which(hi - lo > 1L)
    while (length(open)) {
      mid <- (lo[open] + hi[open]) %/% 2L
      above <- pg[mid] * (av[open] + cg[mid]) > 2
      hi[open[above]] <- mid[above]
      lo[open[!above]] <- mid[!above]
      open <- open[hi[open] - lo[open] > 1L]
    }
    right <- pv /
      2 *
      (av * (P[hi] - P[lR + 1L]) + (Q[hi] - Q[lR + 1L])) +
      pv * (m + 1L - hi)
    left + right
  }

  regular <- valid & !patched
  # By the sign of the denominator, which is that of c_k since n > 1
  for (piece in list(which(regular & ck > 0), which(regular & ck < 0))) {
    if (length(piece)) {
      pair_sum <- pair_sum + piece_sums(piece)
    }
  }
  clamp <- function(f, pi, pj) pmin(pmax(f, 0), pmin(pi, pj))
  # Patched partners, column by column
  for (j in which(patched)) {
    pair_sum <- pair_sum + clamp(pv * pik[j] * (av + ck[j]) / 2, pv, pik[j])
  }
  # Every valid j was summed, j = i included, so drop the self term
  pair_sum <- pair_sum - clamp(pv * pv * av, pv, pv)
  out[vi] <- out[vi] + pair_sum
  out
}

#' @noRd
.jip_srs <- function(n, N, ns = N) {
  if (n < 2 || N < 2) {
    pikl <- matrix(0, ns, ns)
    diag(pikl) <- n / N
    return(pikl)
  }
  pi_ij <- n * (n - 1) / (N * (N - 1))
  pikl <- matrix(pi_ij, ns, ns)
  diag(pikl) <- n / N
  pikl
}

#' Where the certainty band of the high-entropy routines starts
#'
#' A unit with `pik >= 1 - eps` is taken as certain, unless at most one
#' draw is left to the units below 1. No two of them can then occur
#' together, so only a unit at exactly 1 is certain.
#' @noRd
.he_certain_from <- function(pik, eps) {
  if (sum(pik[pik > 0 & pik < 1]) <= 1 + eps) 1 else 1 - eps
}

#' Number of draws of Brewer's method: the units with 0 < pik < 1, as in
#' `up_brewer.c`, which takes units at 1 first and skips units at 0
#' @noRd
.brewer_draws <- function(pik) {
  as.integer(round(sum(pik[pik > 0 & pik < 1])))
}

#' Which exact route Brewer's joint probabilities take, if any
#'
#' With m units of 0 < pik < 1 and n draws among them: "one" for n <= 1,
#' "two" for n = 2 (closed form), "enumerate" for n >= 3 when the enumeration of
#' `C_brewer_jip` costs at most 20 * 2^20 weights, which 20 units never
#' exceed, and "none" otherwise.
#' @noRd
.brewer_exact_route <- function(pik) {
  n <- .brewer_draws(pik)
  if (n <= 1L) {
    return("one")
  }
  if (n == 2L) {
    return("two")
  }
  m <- sum(pik > 0 & pik < 1)
  if (n >= 3L && n <= m && m * sum(choose(m, 0:(n - 1L))) <= 20 * 2^20) {
    return("enumerate")
  }
  "none"
}

#' Exact joint inclusion probabilities of Brewer's method by enumeration
#'
#' `C_brewer_jip` enumerates the law of the units with 0 < pik < 1. A unit
#' at 1 is in every sample and a unit at 0 in none, so their pairs are
#' products. The diagonal holds the marginals the law realizes, which are
#' `pik` up to rounding when the sum of `pik` is whole.
#'
#' @param sample_idx Units of the submatrix, in its order, or `NULL` for
#'   all.
#' @noRd
.brewer_enum_jip <- function(pik, sample_idx = NULL) {
  valid <- pik > 0 & pik < 1
  Jv <- .Call(C_brewer_jip, as.double(pik[valid]), .brewer_draws(pik))
  r_all <- as.numeric(pik >= 1)
  r_all[valid] <- diag(Jv)
  idx <- if (is.null(sample_idx)) seq_along(pik) else sample_idx
  r <- r_all[idx]
  pikl <- outer(r, r)
  pos <- match(idx, which(valid))
  inside <- !is.na(pos)
  pikl[inside, inside] <- Jv[pos[inside], pos[inside]]
  diag(pikl) <- r
  pikl
}

#' Exact joint inclusion probabilities of Brewer's method with one draw
#'
#' With one draw among the units of 0 < pik < 1, C_up_brewer takes unit k
#' with chance pik_k / n, n their unrounded sum, so no two of them occur
#' together. With no draw none of them is selected. A unit at 1 is in
#' every sample, so its pairs are the other unit's marginal.
#'
#' @param sample_idx Units of the submatrix, in its order, or `NULL` for
#'   all.
#' @noRd
.brewer_one_jip <- function(pik, sample_idx = NULL) {
  valid <- pik > 0 & pik < 1
  p <- if (is.null(sample_idx)) pik else pik[sample_idx]
  inside <- p > 0 & p < 1
  r <- as.numeric(p >= 1)
  if (.brewer_draws(pik) == 1L) {
    r[inside] <- p[inside] / sum(pik[valid])
  }
  pikl <- outer(r, r)
  pikl[inside, inside] <- 0
  diag(pikl) <- r
  pikl
}

#' Exact joint inclusion probabilities of Brewer's method with two draws
#'
#' With n the sum of the probabilities below 1 (unrounded, as the sampler
#' uses it), the first draw takes k with chance proportional to
#' pi_k (n - pi_k) / (n - 2 pi_k) and the second takes l with chance
#' pi_l / (n - pi_k) (Brewer, 1975, eq. 5 and 6). Summing both orders,
#'
#'   pi_kl = pi_k pi_l (1 / (n - 2 pi_k) + 1 / (n - 2 pi_l)) / D,
#'   D = sum_j pi_j (n - pi_j) / (n - 2 pi_j),
#'
#' the n = 2 joint probabilities of Brewer (1963), which equal those of
#' Sampford (1967) (Brewer, 1975, p. 170). A unit at 1 is in every sample,
#' so its pairs are the other unit's pik, and a unit at 0 has zero pairs:
#' both are pik_k pik_l. O(N) for D, O(1) per pair.
#'
#' When n falls short of 2, n - 2 pi_k can be zero or negative for a unit
#' near 1. C_up_brewer floors that divisor at 1e-15, and so does this.
#'
#' The diagonal holds the marginals that law realizes, the sum of a
#' unit's pairs over the frame. They are pik when n is exactly 2, and
#' differ by about the residue of the sum otherwise. The pairs are clamped
#' into the Frechet bounds of those marginals.
#'
#' @param sample_idx Units of the submatrix, in its order, or `NULL` for
#'   all.
#' @noRd
.brewer_two_jip <- function(pik, sample_idx = NULL) {
  # The floor of the first-draw divisor in C_up_brewer
  floor_div <- 1e-15
  valid <- pik > 0 & pik < 1
  pv <- pik[valid]
  n <- sum(pv)
  gv <- 1 / pmax(n - 2 * pv, floor_div)
  D <- sum(pv * (n - pv) * gv)
  G <- sum(pv * gv)
  p <- if (is.null(sample_idx)) pik else pik[sample_idx]
  inside <- p > 0 & p < 1
  pin <- p[inside]
  g <- 1 / pmax(n - 2 * pin, floor_div)
  # Realized marginals: the pairs of a unit summed over the other valid
  # units of the frame, pik_k (g_k (n - pik_k) + sum(pik g) - pik_k g_k) / D
  r <- as.numeric(p >= 1)
  r[inside] <- pin * (g * (n - pin) + G - pin * g) / D
  raw <- outer(pin, pin) * outer(g, g, "+") / D
  if (length(pv) == 2L) {
    # Two draws among two units: both are drawn, whatever their pik
    r[inside] <- 1
    raw[] <- 1
  }
  pikl <- outer(r, r)
  rin <- r[inside]
  pikl[inside, inside] <- pmin(
    pmax(raw, pmax(0, outer(rin, rin, "+") - 1)),
    outer(rin, rin, pmin)
  )
  diag(pikl) <- r
  pikl
}

#' Coefficients c_k of the high-entropy approximation
#'
#' `pi_kl = pi_k pi_l (c_k + c_l) / 2` with
#' `c_k = (n - 1) / (n - (2n - 1) pi_k / (n - 1) + sum(pi^2) / (n - 1))`
#' over the valid units. A denominator within 1e-15 of 0 is set to 1e-15,
#' as `C_high_entropy_jip()` does. The row sums and the sampled submatrix
#' both read this function.
#' Entries of units that are not valid are 0. `patched` marks the units
#' whose denominator was replaced.
#'
#' @noRd
.he_ck <- function(pik, valid) {
  n <- sum(pik[valid])
  nm1 <- n - 1
  den <- n - (2 * n - 1) / nm1 * pik + sum(pik[valid]^2) / nm1
  patched <- valid & abs(den) < 1e-15
  den[patched] <- 1e-15
  ck <- nm1 / den
  ck[!valid] <- 0
  list(ck = ck, patched = patched)
}

#' @noRd
.he_jip_sampled <- function(pik, sample_idx, eps = 1e-6) {
  pik_s <- pik[sample_idx]
  n_s <- length(pik_s)

  pikl <- matrix(0, n_s, n_s)
  diag(pikl) <- pik_s

  # Handle certainty units in sample. A pair takes its smaller probability,
  # so two near-certainty units do not depend on the processing order.
  hi <- .he_certain_from(pik, eps)
  cert_s <- which(pik_s >= hi)
  if (length(cert_s) > 0) {
    for (ci in cert_s) {
      pikl[ci, ] <- pmin(pik_s, pik_s[ci])
      pikl[, ci] <- pmin(pik_s, pik_s[ci])
    }
  }

  # Valid (non-certainty, non-zero) units from FULL population
  valid <- pik > eps & pik < hi
  n_sum <- sum(pik[valid])

  if (n_sum <= 1 + eps) {
    # No high-entropy pair: valid pairs keep 0, raised to the Frechet
    # lower bound as in C_high_entropy_jip
    vs <- which(pik_s > eps & pik_s < hi)
    if (length(vs) >= 2L) {
      lo <- pmax(outer(pik_s[vs], pik_s[vs], "+") - 1, 0)
      diag(lo) <- pik_s[vs]
      pikl[vs, vs] <- lo
    }
    return(pikl)
  }

  ck <- .he_ck(pik, valid)$ck

  # Valid units in sample
  valid_s <- which(pik_s > eps & pik_s < hi)
  if (length(valid_s) < 2) {
    return(pikl)
  }

  pik_v <- pik_s[valid_s]
  ck_v <- ck[sample_idx[valid_s]]
  J <- outer(pik_v, pik_v) * (outer(ck_v, ck_v, "+") / 2)
  J <- pmin(J, outer(pik_v, pik_v, pmin))
  J[J < 0] <- 0
  # The Frechet lower bound, as in C_high_entropy_jip
  J <- pmax(J, outer(pik_v, pik_v, "+") - 1)
  diag(J) <- pik_v
  pikl[valid_s, valid_s] <- J

  pikl
}

#' Canonical unit labels for a joint matrix.
#' @noRd
.joint_labels <- function(prob, index) {
  labels <- names(prob)
  if (missing(index)) {
    return(labels)
  }
  if (is.null(labels)) {
    as.character(index)
  } else {
    labels[index]
  }
}

#' Apply the same unit labels to both dimensions of a joint matrix.
#' @noRd
.set_joint_dimnames <- function(x, labels) {
  if (!is.null(labels)) {
    dimnames(x) <- list(labels, labels)
  }
  x
}
