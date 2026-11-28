## Conditions

#' The specific error class of an input validated by name, or none.
#' @noRd
.input_class <- function(name) {
  switch(
    name,
    pik = "sondage_error_invalid_pik",
    hits = "sondage_error_invalid_hits",
    character()
  )
}

#' Signal a classed error or warning.
#'
#' Every condition sondage signals from R goes through these two helpers.
#' The message is built by `.makeMessage()`, as `stop()` and `warning()`
#' build it, so the text is the same as before the classes existed. Each
#' condition inherits from `sondage_error` or `sondage_warning`, and from
#' `sondage_condition`, after any specific `class`. `data` holds fields
#' stored in the condition object. `call.` is accepted and ignored: no
#' sondage condition reports its call.
#'
#' @noRd
.abort <- function(..., class = character(), data = list(), call. = FALSE) {
  cnd <- errorCondition(
    .makeMessage(...),
    class = c(class, "sondage_error", "sondage_condition"),
    call = NULL
  )
  for (nm in names(data)) {
    cnd[[nm]] <- data[[nm]]
  }
  base::stop(cnd)
}

#' @noRd
.warn <- function(..., class = character(), data = list(), call. = FALSE) {
  cnd <- warningCondition(
    .makeMessage(...),
    class = c(class, "sondage_warning", "sondage_condition"),
    call = NULL
  )
  for (nm in names(data)) {
    cnd[[nm]] <- data[[nm]]
  }
  base::warning(cnd)
}

#' Validate a non-empty numeric vector
#'
#' Performs the shape and missing-value checks shared by the package's
#' domain-specific vector validators.
#'
#' @param x Vector to validate.
#' @param name Parameter name for error messages.
#'
#' @return Invisibly returns TRUE if valid, otherwise stops with error.
#'
#' @keywords internal
#' @noRd
.check_numeric_vector <- function(x, name) {
  if (!is.numeric(x) || !is.null(dim(x))) {
    .abort(
      sprintf("'%s' must be a numeric vector", name),
      class = .input_class(name),
      call. = FALSE
    )
  }
  if (length(x) == 0L) {
    .abort(
      sprintf("'%s' vector is empty", name),
      class = .input_class(name),
      call. = FALSE
    )
  }
  if (anyNA(x)) {
    .abort(
      sprintf("there are missing values in '%s'", name),
      class = .input_class(name),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Reject an argument named n in a dispatcher without an n formal
#'
#' `nrep` sits before `...`, so R would partially match `n = 2` to it and
#' silently return two replicates of the full sample size.
#'
#' @param call The dispatcher's `sys.call()`.
#' @param fn Name of the dispatcher, for the error message.
#' @param total Expression that gives the sample size, for the error message.
#'
#' @keywords internal
#' @noRd
.stop_if_n_arg <- function(call, fn, total) {
  if ("n" %in% names(call)) {
    .abort(
      sprintf(
        paste0(
          "%s() has no 'n' argument. The sample size is %s, ",
          "and 'nrep' sets the number of replicates."
        ),
        fn,
        total
      ),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Validate inclusion probability vector
#'
#' Checks that pik is a valid vector of inclusion probabilities.
#'
#' @param pik Vector to validate.
#' @param allow_zero If TRUE, allow pik values of exactly 0. Default TRUE.
#' @param allow_one If TRUE, allow pik values of exactly 1. Default TRUE.
#' @param fixed_size If TRUE, ensure sample size is fixed. Default FALSE.
#' @param tol Tolerance for integer check. The default (`NULL`) uses a
#'   strict floating-point tolerance scaled by the number and magnitude
#'   of the terms: large enough to absorb accumulation error from
#'   `inclusion_prob()` at large N, but far below any statistically
#'   meaningful deviation. An exact fixed-size design cannot have
#'   `sum(pik)` away from an integer, so looser sums are rejected
#'   rather than silently rounded.
#'
#' @return Invisibly returns TRUE if valid, otherwise stops with error.
#'
#' @keywords internal
#' @noRd
.check_pik <- function(
  pik,
  allow_zero = TRUE,
  allow_one = TRUE,
  fixed_size = FALSE,
  tol = NULL
) {
  .check_numeric_vector(pik, "pik")
  if (any(pik < 0 | pik > 1)) {
    .abort(
      "inclusion probabilities must be between 0 and 1",
      class = "sondage_error_invalid_pik",
      call. = FALSE
    )
  }
  if (!allow_zero && any(pik == 0)) {
    .abort(
      "'pik' values of exactly 0 are not allowed",
      class = "sondage_error_invalid_pik",
      call. = FALSE
    )
  }
  if (!allow_one && any(pik == 1)) {
    .abort(
      "'pik' values of exactly 1 are not allowed",
      class = "sondage_error_invalid_pik",
      call. = FALSE
    )
  }
  if (fixed_size) {
    .check_whole_sum(pik, "pik", tol = tol)
  }
  invisible(TRUE)
}

#' Validate that a vector sums to a whole number of at least 1
#'
#' Shared by `.check_pik()` (fixed-size designs) and `.check_hits()`. The
#' sum is the sample size, so it must be a whole number to floating-point
#' accuracy. A sum further away is rejected rather than rounded.
#'
#' @param x Numeric vector, already validated as finite and non-negative.
#' @param name Name used in error messages, as in `sum(name)`.
#' @param tol Tolerance for the whole-number check. The default (`NULL`)
#'   scales with the number and magnitude of the terms: large enough to
#'   absorb the accumulation error of `inclusion_prob()` or
#'   `expected_hits()` at large N, far below any meaningful deviation.
#'
#' @return The sample size, `round(sum(x))`, as an integer.
#'
#' @keywords internal
#' @noRd
.check_whole_sum <- function(x, name, tol = NULL) {
  # Compensated, so the check does not depend on the platform's sum()
  s <- .Call(C_sum_compensated, as.double(x))
  # Finite values can sum to Inf
  if (!is.finite(s)) {
    .abort(
      sprintf(
        "sum(%s) is not finite: the values exceed the range of a double",
        name
      ),
      class = .input_class(name),
      call. = FALSE
    )
  }
  if (is.null(tol)) {
    tol <- max(1e-10, 64 * .Machine$double.eps * (length(x) + s))
  }
  if (abs(s - round(s)) > tol) {
    .abort(
      # Enough digits to show the gap, which six digits rounded away:
      # 1.999999998 printed as 2
      sprintf(
        "sum(%s) = %.15g is not close to an integer (%.2g from %.0f, tolerance %.2g)",
        name,
        s,
        abs(s - round(s)),
        round(s),
        tol
      ),
      class = .input_class(name),
      call. = FALSE
    )
  }
  if (round(s) < 1L) {
    .abort(
      sprintf(
        "sum(%s) = %.4g rounds to 0; need at least n = 1 for fixed-size sampling",
        name,
        s
      ),
      class = .input_class(name),
      call. = FALSE
    )
  }
  # as.integer() would turn a larger sum into NA, which then reaches C.
  if (round(s) > .Machine$integer.max) {
    .abort(
      sprintf(
        "sum(%s) = %.6g exceeds the largest supported sample size, %d",
        name,
        s,
        .Machine$integer.max
      ),
      class = .input_class(name),
      call. = FALSE
    )
  }
  as.integer(round(s))
}

#' Validate permanent random numbers
#'
#' Checks that prn is a valid vector of permanent random numbers.
#'
#' @param prn Vector to validate.
#' @param N Expected length (population size).
#'
#' @return Invisibly returns TRUE if valid, otherwise stops with error.
#'
#' @keywords internal
#' @noRd
.check_prn <- function(prn, N) {
  .check_numeric_vector(prn, "prn")
  if (length(prn) != N) {
    .abort(
      sprintf("'prn' must have length %d (same as population size)", N),
      call. = FALSE
    )
  }
  if (any(prn <= 0) || any(prn >= 1)) {
    .abort("'prn' values must be in the open interval (0, 1)", call. = FALSE)
  }
  invisible(TRUE)
}

#' Check whether a value is a non-empty scalar character string
#'
#' This predicate is intentionally non-throwing so dispatchers can distinguish
#' possible registered method names from built-in method choices.
#'
#' @keywords internal
#' @noRd
.is_method_name <- function(x) {
  is.character(x) &&
    length(x) == 1L &&
    !is.na(x) &&
    nzchar(x)
}

#' Validate a method registry name
#'
#' `arg` names the argument in the message. As `method`, the refusal is a
#' method that names no method, with class `sondage_error_unknown_method`.
#'
#' @keywords internal
#' @noRd
.check_method_name <- function(name, arg = "name") {
  if (!.is_method_name(name)) {
    if (identical(arg, "method")) {
      .abort(
        "'method' must be one method name, a non-empty character string",
        class = "sondage_error_unknown_method",
        data = list(method = name),
        call. = FALSE
      )
    }
    .abort(
      sprintf("'%s' must be a non-empty character string", arg),
      call. = FALSE
    )
  }
  name
}

#' Match a documented character choice without exposing match.arg internals
#'
#' An unambiguous abbreviation still selects its choice, for backward
#' compatibility, but warns with class `sondage_warning_partial_match`:
#' abbreviations are deprecated and will be refused in a future version.
#' A registered name that abbreviated a built-in one silently changed what
#' such a call selected, which register_method() now refuses.
#'
#' @keywords internal
#' @noRd
.match_choice <- function(x, choices, name) {
  if (is.null(x) || identical(x, choices)) {
    return(choices[[1L]])
  }
  if (is.character(x) && length(x) == 1L && !is.na(x)) {
    match <- pmatch(x, choices, nomatch = 0L)
    if (!is.na(match) && match > 0L) {
      if (!identical(x, choices[[match]])) {
        .warn(
          sprintf(
            paste0(
              "%s = \"%s\" selected \"%s\" as an abbreviation. ",
              "Abbreviations are deprecated and will be refused in a future ",
              "version. Write the full name."
            ),
            name,
            x,
            choices[[match]]
          ),
          class = "sondage_warning_partial_match",
          data = list(argument = name, value = x, match = choices[[match]]),
          call. = FALSE
        )
      }
      return(choices[[match]])
    }
  }

  quoted <- sprintf('"%s"', choices)
  alternatives <- if (length(quoted) == 1L) {
    quoted
  } else if (length(quoted) == 2L) {
    paste(quoted, collapse = " or ")
  } else {
    paste0(
      paste(quoted[-length(quoted)], collapse = ", "),
      ", or ",
      quoted[[length(quoted)]]
    )
  }
  unknown_method <- identical(name, "method")
  .abort(
    sprintf("'%s' must be one of %s", name, alternatives),
    class = if (unknown_method) "sondage_error_unknown_method" else character(),
    data = if (unknown_method) list(method = x) else list(),
    call. = FALSE
  )
}

#' Validate a scalar logical flag
#'
#' @keywords internal
#' @noRd
.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x) || !is.null(dim(x))) {
    .abort(sprintf("'%s' must be TRUE or FALSE", name), call. = FALSE)
  }
  x
}

#' Validate a finite scalar number
#'
#' @param x Value to validate.
#' @param name Parameter name for error messages.
#' @param integer If TRUE, require a value close to an integer and return an
#'   integer. Otherwise, return a double.
#' @param tol Tolerance used when `integer = TRUE`, relative to
#'   `max(1, abs(x))`.
#'
#' @keywords internal
#' @noRd
.check_number <- function(
  x,
  name,
  integer = FALSE,
  tol = sqrt(.Machine$double.eps)
) {
  if (length(x) != 1L || !is.null(dim(x))) {
    .abort(sprintf("'%s' must be a single numeric value", name), call. = FALSE)
  }
  if (is.na(x)) {
    .abort(sprintf("'%s' must not be NA", name), call. = FALSE)
  }
  if (!is.numeric(x)) {
    .abort(sprintf("'%s' must be a single numeric value", name), call. = FALSE)
  }
  if (!is.finite(x)) {
    .abort(sprintf("'%s' must be finite", name), call. = FALSE)
  }
  if (!integer) {
    return(as.double(x))
  }

  # Relative for large values, capped at 1e-5 so that it stays below 0.5
  r <- round(x)
  if (abs(x - r) > min(tol * max(1, abs(x)), 1e-5)) {
    .abort(
      sprintf(
        "%s (%.15g) is not close to an integer (%.2g from %.0f)",
        name,
        x,
        abs(x - r),
        r
      ),
      call. = FALSE
    )
  }
  # as.integer() would turn a larger value into NA, which then reaches C.
  if (abs(r) > .Machine$integer.max) {
    .abort(
      sprintf(
        "'%s' = %.6g exceeds the largest supported integer, %d",
        name,
        x,
        .Machine$integer.max
      ),
      call. = FALSE
    )
  }
  as.integer(r)
}

#' Validate the units of a design object before a sampled-only query
#'
#' The compiled submatrix code indexes the population by these values, so
#' an edited `$sample` with an index out of range, or with a duplicate,
#' would read outside the input or leave a pair uncomputed.
#'
#' @keywords internal
#' @noRd
.check_design_units <- function(idx, N) {
  ok <- is.numeric(idx) &&
    is.null(dim(idx)) &&
    !anyNA(idx) &&
    all(is.finite(idx)) &&
    all(idx == floor(idx)) &&
    all(idx >= 1 & idx <= N) &&
    !anyDuplicated(idx)
  if (!ok) {
    .abort(
      sprintf(
        "the design's $sample must hold distinct unit indices between 1 and N = %d",
        N
      ),
      call. = FALSE
    )
  }
  as.integer(idx)
}

#' Validate indices used for a sampled joint-probability submatrix
#'
#' @keywords internal
#' @noRd
.check_sample_idx <- function(sample_idx, N) {
  if (!is.numeric(sample_idx) || !is.null(dim(sample_idx))) {
    .abort("'sample_idx' must be an integer vector", call. = FALSE)
  }
  if (anyNA(sample_idx)) {
    .abort("'sample_idx' must not contain missing values", call. = FALSE)
  }
  if (any(!is.finite(sample_idx)) || any(sample_idx != floor(sample_idx))) {
    .abort("'sample_idx' must contain whole numbers", call. = FALSE)
  }
  if (any(sample_idx < 1 | sample_idx > N)) {
    .abort(
      sprintf("'sample_idx' values must be between 1 and length(pik) = %d", N),
      call. = FALSE
    )
  }
  if (anyDuplicated(sample_idx)) {
    .abort("'sample_idx' must not contain duplicate indices", call. = FALSE)
  }
  as.integer(sample_idx)
}

#' Reject arguments that a built-in method does not consume
#'
#' The caller supplies only dot metadata, so checking names never forces the
#' promises in `...`. Keep the empty-dots guard at the call site to avoid a
#' helper call on performance-sensitive paths.
#'
#' @param n Number of arguments in `...`.
#' @param names Names of the arguments in `...`.
#' @param allowed Names accepted by the selected built-in method.
#'
#' @keywords internal
#' @noRd
.check_dots <- function(n, names, allowed = character()) {
  if (is.null(names)) {
    names <- rep.int("", n)
  }

  bad <- is.na(names) | !nzchar(names) | !(names %in% allowed)
  if (!any(bad)) {
    return(invisible(TRUE))
  }

  labels <- ifelse(
    is.na(names[bad]) | !nzchar(names[bad]),
    "<unnamed>",
    sprintf("'%s'", names[bad])
  )
  labels <- unique(labels)
  .abort(
    sprintf(
      "unused argument%s in '...': %s",
      if (length(labels) == 1L) "" else "s",
      paste(labels, collapse = ", ")
    ),
    call. = FALSE
  )
}

#' Report that a method cannot use permanent random numbers
#'
#' @param method Selected method.
#' @param supported Built-in alternatives that support `prn`, when useful.
#'
#' @keywords internal
#' @noRd
.stop_unsupported_prn <- function(method, supported = character()) {
  message <- sprintf("method '%s' does not support 'prn'", method)
  if (length(supported) > 0L) {
    alternatives <- paste(sprintf("'%s'", supported), collapse = ", ")
    message <- paste0(
      message,
      "; permanent random numbers are supported by ",
      alternatives
    )
  }
  .abort(message, call. = FALSE)
}

#' Validate replicate count and permanent-random-number compatibility
#'
#' @keywords internal
#' @noRd
.check_nrep_prn <- function(
  nrep,
  prn = NULL,
  method = NULL,
  supports_prn = TRUE,
  supported = character()
) {
  nrep <- .check_number(nrep, "nrep", integer = TRUE)
  if (nrep < 1L) {
    .abort("'nrep' must be at least 1", call. = FALSE)
  }
  if (!is.null(prn) && !supports_prn) {
    .stop_unsupported_prn(method, supported)
  }
  if (!is.null(prn) && nrep > 1L) {
    .abort(
      "prn and nrep > 1 cannot be used together. ",
      "Permanent random numbers produce identical samples across replicates. ",
      "Use a loop with different prn vectors for coordinated repeated sampling.",
      call. = FALSE
    )
  }
  nrep
}

#' Reject the removed design-modifying 'eps' argument
#'
#' The sampling methods formerly excluded units with pik <= eps and
#' force-selected units with pik >= 1 - eps. That silently changed the
#' design (and could break the fixed-size contract), so it was removed:
#' only exact 0 and exact 1 receive special treatment now.
#'
#' @keywords internal
#' @noRd
.stop_eps_removed <- function() {
  .abort(
    "'eps' no longer modifies the design. Units are excluded or selected ",
    "with certainty only when pik is exactly 0 or exactly 1; all other ",
    "values are sampled as given.",
    call. = FALSE
  )
}

#' Validate numerical tolerance parameter
#'
#' @param eps Numeric tolerance value.
#' @param name Parameter name for error messages.
#'
#' @return The tolerance as a double.
#'
#' @keywords internal
#' @noRd
.check_eps <- function(eps, name = "eps") {
  eps <- .check_number(eps, name)
  if (eps <= 0 || eps >= 0.5) {
    .abort(
      sprintf("'%s' must be in the open interval (0, 0.5)", name),
      call. = FALSE
    )
  }
  as.double(eps)
}

#' Validate expected hits vector
#'
#' Checks that hits is a valid vector of expected hits for WR sampling and
#' that `sum(hits)`, the sample size, is a whole number of at least 1.
#'
#' @param hits Vector to validate.
#'
#' @return The sample size `n = round(sum(hits))`, as an integer.
#'
#' @keywords internal
#' @noRd
.check_hits <- function(hits) {
  .check_numeric_vector(hits, "hits")
  if (any(!is.finite(hits))) {
    .abort(
      "'hits' values must be finite (no Inf or NaN)",
      class = "sondage_error_invalid_hits",
      call. = FALSE
    )
  }
  if (any(hits < 0)) {
    .abort(
      "'hits' values must be non-negative",
      class = "sondage_error_invalid_hits",
      call. = FALSE
    )
  }
  if (sum(hits) == 0) {
    .abort(
      "sum of 'hits' must be positive",
      class = "sondage_error_invalid_hits",
      call. = FALSE
    )
  }
  .check_whole_sum(hits, "hits")
}

# Expected hits within rounding of a whole number of at least one are
# set to it, the rule the minimum-replacement draws apply to their input.
.snap_whole <- function(h) {
  r <- round(h)
  snap <- r >= 1 & abs(h - r) <= 64 * .Machine$double.eps * r
  h[snap] <- r[snap]
  h
}
