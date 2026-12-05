#' Sampling Design Objects
#'
#' All sampling functions in `sondage` return objects inheriting from class
#' `"sondage_sample"`. These objects store the realized sample together with
#' the design-defining quantities needed by the query generics.
#'
#' @details
#' All `sondage_sample` objects contain:
#' \describe{
#'   \item{`$sample`}{Sample indices (integer vector, or matrix/list
#'   when `nrep > 1`). Built-in without-replacement methods return the
#'   indices in ascending order, except `equal_prob_wor(method = "srs")`
#'   without `prn`, which keeps the order drawn by [sample.int()].
#'   With-replacement methods and registered methods keep the order in
#'   which their sampler returns the units.}
#'   \item{`$n`}{Sample size. For designs with `$fixed_size = TRUE`, an
#'   integer equal to the realized sample size. For random-size designs
#'   (`$fixed_size = FALSE`), a double equal to the expected sample size:
#'   `sum(pik)` for `"poisson"`, for registered methods with
#'   `fixed_size = FALSE`, and for a balanced design whose strata, with
#'   sums that are not whole, make its size random ([balanced_wor()] with
#'   the cube or a registered method, [balanced_wr()] with `sum(hits)`),
#'   and the user-supplied target for `"bernoulli"`.}
#'   \item{`$N`}{Population size.}
#'   \item{`$method`}{Sampling method name.}
#'   \item{`$fixed_size`}{Whether the sample size is fixed by design.}
#' }
#'
#' Without-replacement (`"wor"`) objects also contain:
#' \describe{
#'   \item{`$pik`}{Inclusion probability vector, as supplied. For most
#'   methods the design realizes it, exactly or to a rounding-level
#'   tolerance (see [joint_inclusion_prob()], whose diagonal holds the
#'   realized values for the exact methods). For `"sps"` and `"pareto"`,
#'   this is the target vector.}
#' }
#'
#' Cube designs, from `balanced_wor(method = "cube")` and [balanced_wr()],
#' also contain `$balance`, the record of the landing phase described in
#' [balanced_wor()].
#'
#' With-replacement (`"wr"`) objects also contain:
#' \describe{
#'   \item{`$prob`}{Per-draw selection probability vector.}
#'   \item{`$hits`}{Realized selection counts (integer vector, or
#'   `N x nrep` matrix when `nrep > 1`).}
#' }
#'
#' The class vector records the design family:
#' \describe{
#'   \item{`c("equal_prob", "wor", "sondage_sample")`}{Equal probability, without replacement.}
#'   \item{`c("equal_prob", "wr", "sondage_sample")`}{Equal probability, with replacement.}
#'   \item{`c("unequal_prob", "wor", "sondage_sample")`}{Unequal probability, without replacement.}
#'   \item{`c("balanced", "unequal_prob", "wor", "sondage_sample")`}{Balanced
#'   or spatially balanced sampling, including cube, LPM2, SCPS, and
#'   registered methods. Dispatch falls through to `unequal_prob` /
#'   `wor` methods unless a `balanced`-specific method is defined.}
#'   \item{`c("unequal_prob", "wr", "sondage_sample")`}{Unequal probability, with replacement.}
#'   \item{`c("balanced", "unequal_prob", "wr", "sondage_sample")`}{Balanced
#'   sampling with replacement, from [balanced_wr()].}
#' }
#'
#' @seealso [equal_prob_wor()], [equal_prob_wr()], [unequal_prob_wor()],
#'   [unequal_prob_wr()], [balanced_wor()], [balanced_wr()],
#'   [inclusion_prob()],
#'   [expected_hits()], [joint_inclusion_prob()], [joint_expected_hits()],
#'   [sampling_cov()], [sample_balance()], [print.sondage_sample],
#'   [sondage_conditions]
#'
#' @examples
#' set.seed(1)
#' s <- unequal_prob_wor(c(0.2, 0.4, 0.6, 0.8), method = "cps")
#' s
#' class(s)
#' s$n
#' s$pik
#'
#' @name sondage_sample
NULL

#' @keywords internal
#' @noRd
.new_wor_sample <- function(
  sample,
  pik,
  n,
  N,
  method,
  fixed_size,
  prob_class,
  extra_class = character(0)
) {
  if (is.numeric(sample) && !is.matrix(sample)) {
    sample <- as.integer(sample)
  }
  # Fixed-size contract: the realized sample size must equal the declared
  # size. This also covers methods added through register_method().
  if (isTRUE(fixed_size) && (is.matrix(sample) || is.numeric(sample))) {
    size <- if (is.matrix(sample)) nrow(sample) else length(sample)
    if (size != n) {
      .abort(
        sprintf(
          "fixed-size method '%s' returned %d units, expected %d",
          method,
          size,
          as.integer(round(n))
        ),
        call. = FALSE
      )
    }
  }
  structure(
    list(
      sample = sample,
      pik = pik,
      n = n,
      N = as.integer(N),
      method = method,
      fixed_size = fixed_size
    ),
    class = c(extra_class, prob_class, "wor", "sondage_sample")
  )
}

#' @keywords internal
#' @noRd
.new_wr_sample <- function(
  sample,
  prob,
  hits,
  n,
  N,
  method,
  fixed_size,
  prob_class,
  extra_class = character(0)
) {
  if (is.numeric(sample) && !is.matrix(sample)) {
    sample <- as.integer(sample)
  }
  if (is.numeric(hits) && !is.matrix(hits)) {
    hits <- as.integer(hits)
  }
  structure(
    list(
      sample = sample,
      prob = prob,
      hits = hits,
      n = n,
      N = as.integer(N),
      method = method,
      fixed_size = fixed_size
    ),
    class = c(extra_class, prob_class, "wr", "sondage_sample")
  )
}
