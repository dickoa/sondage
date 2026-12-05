# Built-in method spec tables and internal helpers
#
# One source of truth for built-in method capabilities, split by dispatcher
# context to avoid cross-contamination (e.g. bernoulli never appears in
# unequal-prob PRN checks). These tables, the resolver, and the hook helpers
# are the future insertion points for custom method registration.

# A method declares its variance with three fields. variance_family names
# the class of the design, which decides which variance forms a consumer
# (e.g. a survey-export package) may apply. joint_probabilities grades the
# joint quantities sondage returns for it, and joint_zeros says whether a
# pair of units can have a zero joint quantity beyond the zeros the sample
# size forces. Every built-in entry states all three, so the resolver needs
# no default and a missing field shows in the spec snapshot test.
.variance_families <- c(
  "srs",
  "pps_brewer",
  "poisson",
  "wr",
  "unsupported",
  "systematic",
  "balanced",
  "spatial",
  "pmr"
)
.joint_probabilities <- c("exact", "approximate", "simulated", "none")
.joint_zeros <- c("none", "possible", "unknown")

.wor_specs <- list(
  cps = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "pps_brewer",
    joint_probabilities = "exact",
    joint_zeros = "none",
    draw = function(pik, prn = NULL) {
      .cps_check_calibration(.Call(C_cps_single, pik))
    }
  ),
  sampford = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "pps_brewer",
    joint_probabilities = "exact",
    joint_zeros = "none",
    draw = function(pik, prn = NULL) .Call(C_up_sampford, pik)
  ),
  brewer = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "pps_brewer",
    joint_probabilities = "approximate",
    joint_zeros = "none",
    draw = function(pik, prn = NULL) .Call(C_up_brewer, pik)
  ),
  systematic = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "systematic",
    joint_probabilities = "exact",
    joint_zeros = "possible",
    draw = function(pik, prn = NULL) .Call(C_up_systematic, pik)
  ),
  poisson = list(
    fixed_size = FALSE,
    prn = TRUE,
    variance_family = "poisson",
    joint_probabilities = "exact",
    joint_zeros = "none",
    draw = function(pik, prn = NULL) .Call(C_up_poisson, pik, prn)
  ),
  # The order-sampling pair honors pik to Rosen's documented
  # approximation rather than exactly; every other built-in is exact.
  sps = list(
    fixed_size = TRUE,
    prn = TRUE,
    variance_family = "pps_brewer",
    joint_probabilities = "approximate",
    joint_zeros = "none",
    probabilities = "approximate",
    draw = function(pik, prn = NULL) .Call(C_up_sps, pik, prn)
  ),
  pareto = list(
    fixed_size = TRUE,
    prn = TRUE,
    variance_family = "pps_brewer",
    joint_probabilities = "approximate",
    joint_zeros = "none",
    probabilities = "approximate",
    draw = function(pik, prn = NULL) .Call(C_up_pareto, pik, prn)
  )
)

.wr_specs <- list(
  chromy = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "pmr",
    joint_probabilities = "exact",
    joint_zeros = "none"
  ),
  multinomial = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "wr",
    joint_probabilities = "exact",
    joint_zeros = "none"
  ),
  systematic_mr = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "pmr",
    joint_probabilities = "exact",
    joint_zeros = "possible"
  )
)

.ep_wor_specs <- list(
  srs = list(
    fixed_size = TRUE,
    prn = TRUE,
    variance_family = "srs",
    joint_probabilities = "exact",
    joint_zeros = "none"
  ),
  systematic = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "systematic",
    joint_probabilities = "exact",
    joint_zeros = "possible"
  ),
  bernoulli = list(
    fixed_size = FALSE,
    prn = TRUE,
    variance_family = "poisson",
    joint_probabilities = "exact",
    joint_zeros = "none"
  )
)

.ep_wr_specs <- list(
  srs = list(
    fixed_size = TRUE,
    prn = FALSE,
    variance_family = "wr",
    joint_probabilities = "exact",
    joint_zeros = "none"
  )
)

.balanced_specs <- list(
  # The cube's joint quantities are the high-entropy approximation, which
  # ignores the balancing, hence "approximate" and zeros "unknown".
  cube = list(
    fixed_size = TRUE,
    prn = FALSE,
    aux = TRUE,
    strata = TRUE,
    spread = FALSE,
    variance_family = "balanced",
    joint_probabilities = "approximate",
    joint_zeros = "unknown"
  ),
  lpm2 = list(
    fixed_size = TRUE,
    prn = FALSE,
    aux = FALSE,
    strata = FALSE,
    spread = TRUE,
    variance_family = "spatial",
    joint_probabilities = "none",
    joint_zeros = "unknown"
  ),
  scps = list(
    fixed_size = TRUE,
    prn = TRUE,
    aux = FALSE,
    strata = FALSE,
    spread = TRUE,
    variance_family = "spatial",
    joint_probabilities = "none",
    joint_zeros = "unknown"
  )
)

.balanced_wr_specs <- list(
  # Rubin and Chauvet (2026); type "balanced_wr" means c_k = pi_k in the
  # Deville-Tille form. No joint expected hits.
  cube = list(
    fixed_size = TRUE,
    prn = FALSE,
    aux = TRUE,
    strata = TRUE,
    spread = FALSE,
    variance_family = "balanced",
    joint_probabilities = "none",
    joint_zeros = "unknown"
  )
)

.dispatcher_specs <- list(
  equal_prob_wor = .ep_wor_specs,
  equal_prob_wr = .ep_wr_specs,
  unequal_prob_wor = .wor_specs,
  unequal_prob_wr = .wr_specs,
  balanced_wor = .balanced_specs,
  balanced_wr = .balanced_wr_specs
)

.dispatcher_types <- c(
  equal_prob_wor = "wor",
  equal_prob_wr = "wr",
  unequal_prob_wor = "wor",
  unequal_prob_wr = "wr",
  balanced_wor = "balanced_wor",
  balanced_wr = "balanced_wr"
)

#' @noRd
.format_dispatcher_choices <- function(dispatchers) {
  quoted <- paste0('"', dispatchers, '"')
  if (length(quoted) == 1L) {
    return(quoted)
  }
  if (length(quoted) == 2L) {
    return(paste(quoted, collapse = " or "))
  }
  paste0(
    paste(quoted[-length(quoted)], collapse = ", "),
    ", or ",
    quoted[[length(quoted)]]
  )
}

# Methods using the high-entropy JIP approximation (Brewer & Donadio, 2003).
# Spans wor + balanced; used in joint_inclusion_prob.wor marginal defect check.
.he_jip_methods <- c("brewer", "sps", "pareto", "cube")

# Methods with C-level batch optimization (workspace reuse).
.batch_optimized_methods <- "cps"

#' Look up the spec for a built-in method.
#'
#' @param method Method name string.
#' @param context One of `"wor"`, `"wr"`, `"ep_wor"`, `"ep_wr"`,
#'   `"balanced"`.
#' @return The spec list, or `NULL` if `method` is not in the table.
#' @noRd
.get_builtin_spec <- function(method, context) {
  specs <- switch(
    context,
    wor = .wor_specs,
    wr = .wr_specs,
    ep_wor = .ep_wor_specs,
    ep_wr = .ep_wr_specs,
    balanced = .balanced_specs,
    balanced_wr = .balanced_wr_specs,
    .abort("unknown context: ", context, call. = FALSE)
  )
  specs[[method]]
}

#' Query Method Metadata
#'
#' Return the capabilities of a sampling method. Works for built-in
#' methods and methods added via [register_method()].
#'
#' @param name Method name (character string), as used by the sondage
#'   dispatchers (e.g. `"brewer"`, `"cube"`, `"srs"`).
#' @param dispatcher Optional sampling entry point. One of
#'   `"equal_prob_wor"`, `"equal_prob_wr"`, `"unequal_prob_wor"`,
#'   `"unequal_prob_wr"`, `"balanced_wor"`, or `"balanced_wr"`. Required
#'   when `name` is available through more than one entry point, as with
#'   `"srs"`, `"systematic"` and `"cube"`. Values must match exactly.
#'
#' @return A list with elements `dispatcher` (the sampling entry point),
#'   `type` (`"wor"`, `"wr"`, `"balanced_wor"` or `"balanced_wr"`), `replacement` (`"wor"` or `"wr"`, whether a unit
#'   can be selected more than once, for every method whatever its
#'   `type`), `fixed_size` (logical),
#'   `variance_family` (one of `"srs"`, `"pps_brewer"`, `"poisson"`,
#'   `"wr"`, `"systematic"`, `"balanced"`, `"spatial"`, `"pmr"`,
#'   `"unsupported"`, or `NULL` for a registered method that did not
#'   declare one), `joint_probabilities` (`"exact"`, `"approximate"`,
#'   `"simulated"` or `"none"`, or `NULL` for a registered method with a
#'   `joint_fn` that did not declare it), `joint_zeros` (`"none"`,
#'   `"possible"` or `"unknown"`), as [register_method()] describes them,
#'   `supports_prn` (logical), `supports_aux`
#'   (logical), `supports_strata` (logical), `supports_spread`
#'   (logical), and `probabilities` (where the method sits in the
#'   first-order probability taxonomy: `"exact"` for every built-in
#'   except `"sps"` and `"pareto"`, which honor `pik` to a documented
#'   approximation and report `"approximate"`; for a registered
#'   method the declared tier, `"unknown"` when the author did not
#'   establish one), plus `sample_fn` and `joint_fn` (the registered
#'   implementation functions for a registered method, `NULL` for
#'   built-ins, whose implementations are internal dispatch paths).
#'   Returns `NULL` if the method is unknown. The
#'   aux/strata/spread capabilities are only `TRUE` for balanced
#'   methods. An ambiguous built-in name without `dispatcher` is an
#'   error rather than silently selecting one variant.
#'
#' @section Declarations that vary with the design:
#' `joint_probabilities` and `joint_zeros` describe a method in general.
#' Where the joint quantities of a method depend on the design, the field
#' gives the general case and this section states the exceptions, so a
#' field is not a claim about every matrix. Two built-in methods have
#' such exceptions.
#'
#' For `"brewer"`, `joint_probabilities` is `"approximate"`: approximate
#' in general, and exact on the designs the following rule names. Let
#' `live <- pik > 0 & pik < 1`, `m <- sum(live)` and
#' `n <- round(sum(pik[live]))`, for the `pik` of the design or the `pik`
#' given to [joint_inclusion_prob()]. [joint_inclusion_prob()] and
#' [sampling_cov()] return the exact joint probabilities when `n <= 1`,
#' where no two live units occur together, when `n == 2`, in closed form,
#' and when `n >= 3` and
#' `m * sum(choose(m, 0:(n - 1))) <= 20 * 2^20`, by enumeration of the
#' draws. The second condition holds for every `n` when `m` is at most
#' 20, and up to `m` of 347 for three draws, 105 for four and 55 for five.
#' The units removed are
#' those with `pik` exactly 1, which the sampler takes first, and units at
#' exactly 0 never enter. No other value counts as resolved, and the
#' `eps` argument of [joint_inclusion_prob()] plays no part in the rule.
#' The rule is part of the package's contract with tests to pin it. A
#' later version may return the exact joint probabilities on more
#' designs, and will not return them on fewer, so code that applies the
#' rule of an earlier version never takes an approximate matrix for an
#' exact one.
#'
#' For `"cube"` of [balanced_wor()], `joint_probabilities` is
#' `"approximate"`, except for a design of random size, drawn with
#' strata whose `pik` do not sum to whole numbers, which has no joint
#' probabilities: [joint_inclusion_prob()] and [sampling_cov()] stop with
#' an error of class `sondage_error_no_joint`.
#'
#' @seealso [register_method()], [registered_methods()]
#'
#' @examples
#' method_spec("brewer")
#' method_spec("cube", dispatcher = "balanced_wor")
#' method_spec("cube", dispatcher = "balanced_wr")$type
#' method_spec("srs", dispatcher = "equal_prob_wr")
#' method_spec("systematic", dispatcher = "equal_prob_wor")
#' method_spec("nonexistent")
#'
#' @export
method_spec <- function(name, dispatcher = NULL) {
  name <- .check_method_name(name)
  dispatchers <- names(.dispatcher_specs)
  if (
    !is.null(dispatcher) &&
      (!is.character(dispatcher) ||
        length(dispatcher) != 1L ||
        !is.null(dim(dispatcher)) ||
        is.na(dispatcher) ||
        !(dispatcher %in% dispatchers))
  ) {
    .abort(
      "'dispatcher' must be NULL or exactly one of ",
      .format_dispatcher_choices(dispatchers),
      call. = FALSE
    )
  }

  if (is_registered_method(name)) {
    reg <- .method_registry[[name]]
    registered_dispatcher <- switch(
      reg$type,
      wor = "unequal_prob_wor",
      wr = "unequal_prob_wr",
      balanced_wor = "balanced_wor"
    )
    if (!is.null(dispatcher) && dispatcher != registered_dispatcher) {
      .abort(
        sprintf(
          "registered method '%s' uses dispatcher \"%s\", not \"%s\"",
          name,
          registered_dispatcher,
          dispatcher
        ),
        call. = FALSE
      )
    }
    return(list(
      dispatcher = registered_dispatcher,
      type = reg$type,
      replacement = sub("^.*_", "", registered_dispatcher),
      fixed_size = reg$fixed_size,
      # NULL when undeclared: list(x = NULL) keeps the element, so the
      # field is always present in the returned spec
      variance_family = reg$variance_family,
      joint_probabilities = reg$joint_probabilities,
      joint_zeros = reg$joint_zeros,
      supports_prn = reg$supports_prn,
      supports_aux = isTRUE(reg$supports_aux),
      supports_strata = isTRUE(reg$supports_strata),
      supports_spread = isTRUE(reg$supports_spread),
      probabilities = reg$probabilities,
      sample_fn = reg$sample_fn,
      joint_fn = reg$joint_fn
    ))
  }

  available <- dispatchers[vapply(
    .dispatcher_specs,
    function(specs) !is.null(specs[[name]]),
    logical(1)
  )]
  if (length(available) == 0L) {
    return(NULL)
  }
  if (is.null(dispatcher) && length(available) > 1L) {
    .abort(
      sprintf(
        "method '%s' is ambiguous; supply 'dispatcher' as %s",
        name,
        .format_dispatcher_choices(available)
      ),
      call. = FALSE
    )
  }
  if (!is.null(dispatcher) && !(dispatcher %in% available)) {
    .abort(
      sprintf(
        "method '%s' is not available through dispatcher \"%s\"; use %s",
        name,
        dispatcher,
        .format_dispatcher_choices(available)
      ),
      call. = FALSE
    )
  }
  if (is.null(dispatcher)) {
    dispatcher <- available[[1L]]
  }

  spec <- .dispatcher_specs[[dispatcher]][[name]]
  list(
    dispatcher = dispatcher,
    type = unname(.dispatcher_types[[dispatcher]]),
    replacement = sub("^.*_", "", dispatcher),
    fixed_size = isTRUE(spec$fixed_size),
    variance_family = spec$variance_family,
    joint_probabilities = spec$joint_probabilities,
    joint_zeros = spec$joint_zeros,
    supports_prn = isTRUE(spec$prn),
    supports_aux = isTRUE(spec$aux),
    supports_strata = isTRUE(spec$strata),
    supports_spread = isTRUE(spec$spread),
    # Exact is the built-in norm; only the order-sampling pair
    # (sps, pareto) carries "approximate" in its spec entry.
    probabilities = if (is.null(spec$probabilities)) {
      "exact"
    } else {
      spec$probabilities
    },
    # Built-in implementations are internal dispatch paths, not
    # registry entries; only registered methods expose functions.
    sample_fn = NULL,
    joint_fn = NULL
  )
}

#' @noRd
.method_supports_prn <- function(method, context) {
  spec <- .get_builtin_spec(method, context)
  if (!is.null(spec)) {
    return(isTRUE(spec$prn))
  }
  reg <- .method_registry[[method]]
  if (!is.null(reg)) {
    return(isTRUE(reg$supports_prn))
  }
  FALSE
}

#' @noRd
.method_is_fixed_size <- function(method, context) {
  spec <- .get_builtin_spec(method, context)
  if (!is.null(spec)) {
    return(isTRUE(spec$fixed_size))
  }
  reg <- .method_registry[[method]]
  if (!is.null(reg)) {
    return(isTRUE(reg$fixed_size))
  }
  FALSE
}

# For sampling dispatch (dispatchers + batch helpers).
# New error path, switch currently returns NULL silently; match.arg fires
# first in practice, so this is unreachable for built-in methods.
#' @noRd
.stop_unknown_method <- function(method) {
  .abort(
    sprintf("unknown sampling method '%s'", method),
    class = "sondage_error_unknown_method",
    data = list(method = method),
    call. = FALSE
  )
}

# For joint prob / expected hits dispatch (generics.R).
# IMPORTANT: message format is byte-compatible with the existing inline
# stop() calls:
#   "joint_inclusion_prob not implemented for method '%s'"
#   "joint_expected_hits not implemented for method '%s'"
#' @noRd
.stop_no_joint <- function(method, quantity) {
  .abort(
    sprintf("%s not implemented for method '%s'", quantity, method),
    class = "sondage_error_no_joint",
    data = list(method = method, quantity = quantity),
    call. = FALSE
  )
}
