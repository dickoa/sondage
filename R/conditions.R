#' Conditions Signaled by sondage
#'
#' Every error and warning that sondage signals from R carries a class, so
#' code that calls sondage can react to a condition without reading its
#' message.
#'
#' Each error inherits from `"sondage_error"` and each warning from
#' `"sondage_warning"`. Both also inherit from `"sondage_condition"`, so one
#' handler catches everything sondage signals. The conditions below carry a
#' more specific class first, and some carry fields, read as elements of the
#' condition object (`cnd$method`).
#'
#' | Class | Signaled when | Fields |
#' |---|---|---|
#' | `sondage_error_unknown_method` | `method` names no built-in or registered method | `method` |
#' | `sondage_error_no_joint` | a design has no joint inclusion probabilities or joint expected hits, including a cube design of random size | `method`, `quantity` |
#' | `sondage_error_dense_too_large` | a dense joint matrix would exceed 10,000 rows | `size`, `bytes` |
#' | `sondage_error_invalid_pik` | `pik` is not a valid vector of inclusion probabilities, or holds a value that `cps` cannot represent | none, or `unit` and `pik` for `cps` |
#' | `sondage_error_invalid_hits` | `hits` is not a valid vector of expected hits | none |
#' | `sondage_error_invalid_sample` | a registered method's `sample_fn` returns indices that are not valid, a sample of the wrong size in total or in a stratum, a unit with zero inclusion probability or zero expected hits, or, for a method with `probabilities = "exact"`, a sample without a unit whose `pik` is 1; or a cube, `lpm2` or `scps` draw whose boundary tolerance `eps` moved its size, or a cube draw whose `eps` moved a stratum's take | `method`, and `units` for a unit at 0 or 1, or `strata`, `expected` and `realized` for a stratum. A cube draw adds `replicate` (`NA` for a single draw), `expected` and `realized` for a wrong total too, and for a stratum `expected_max`, which differs from `expected` when the stratum's sum is not whole and its take may be the floor or the ceiling |
#' | `sondage_error_singular_spread` | [sample_balance()] gets `spread` columns that are constant or collinear | `columns` |
#' | `sondage_warning_bounds_relaxed` | the cube landing relaxed inequality bounds | `relaxed` (one draw), or `replicates` and `nrep` (batch) |
#' | `sondage_warning_stratum_size_not_integer` | a stratum's `pik`, or its expected hits in [balanced_wr()], do not sum to a whole number | `strata`, the labels as the caller wrote them |
#' | `sondage_warning_high_entropy_defect` | the high-entropy joint approximation misses its marginal identity by more than 5% of `n` | `defect` |
#' | `sondage_warning_certainty_missed` | a registered WOR or balanced method declared `probabilities = "approximate"` leaves out a unit whose `pik` is 1 | `method`, `units`, `replicates`, `nrep` |
#' | `sondage_warning_cps_calibration` | the CPS calibration of `pik` stops short of its tolerance, in a draw or in [joint_inclusion_prob()] | `max_error` and `max_unit`, the largest absolute gap between the realized first-order probabilities and `pik`; `worst_unit`, `worst_pik`, `worst_error`, `worst_tolerance` and `worst_relative`, the unit furthest from its own tolerance; `iterations`, `tolerance`, `near_boundary`, `first_boundary` |
#' | `sondage_warning_partial_match` | a `method`, `type` or `probabilities` value is an abbreviation of a choice, which it selects; abbreviations are deprecated | `argument`, `value`, `match` |
#' | `sondage_warning_zero_joint` | [sampling_cov()] with `weighted = TRUE` meets a zero joint quantity with positive marginals, and sets the entry to `NA` | none |
#'
#' Classes and fields are part of the interface and do not change without a
#' NEWS entry. Message text may be reworded, so code should test the class,
#' not the message. Errors raised inside the compiled code, such as a cube
#' flight phase that does not converge on collinear balancing variables, are
#' plain `simpleError` conditions.
#'
#' @examples
#' res <- tryCatch(
#'   unequal_prob_wor(c(0.5, 0.5), method = "not_a_method"),
#'   sondage_error_unknown_method = function(cnd) cnd$method
#' )
#' res
#'
#' # Turn relaxed bounds into an error, as a caller requiring hard bounds may
#' pik <- rep(0.5, 4)
#' B <- cbind(c(1, 1, 0, 0), c(0, 1, 1, 0), c(1, 0, 1, 0))
#' set.seed(11)
#' tryCatch(
#'   balanced_wor(pik, bounds = list(B = B, lower = c(1, 1, 1), upper = c(1, 1, 1))),
#'   sondage_warning_bounds_relaxed = function(cnd) {
#'     sprintf("%d bound(s) relaxed", cnd$relaxed)
#'   }
#' )
#'
#' @seealso [joint_inclusion_prob()], [sampling_cov()], [balanced_wor()],
#'   [balanced_wr()] and [unequal_prob_wor()], which signal most of these
#'   conditions.
#'
#' @name sondage_conditions
NULL
