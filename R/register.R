# Custom method registry
#
# An environment-based registry that lets users plug in custom sampling
# methods (pure R) that flow through the existing dispatchers and generics.
.method_registry <- new.env(parent = emptyenv())

#' Register a Custom Sampling Method
#'
#' Register a user-defined sampling method so it can be used through
#' [unequal_prob_wor()], [unequal_prob_wr()], or [balanced_wor()] and
#' their associated generics.
#'
#' Registrations last for the current R session. Registering an existing
#' custom method name is an error. Call [unregister_method()] first when
#' deliberately replacing a method.
#'
#' @param name A unique method name (character string). Must not
#'   collide with a built-in method name.
#' @param type `"wor"` (without replacement), `"wr"` (with
#'   replacement), or `"balanced_wor"` (balanced without replacement,
#'   dispatched through [balanced_wor()]). `"balanced"`, the former name
#'   of `"balanced_wor"`, is still accepted and registers the same type.
#' @param sample_fn A function that draws a sample. See **Contracts**
#'   below.
#' @param joint_fn An optional function that computes joint inclusion
#'   probabilities (WOR) or joint expected hits (WR). If `NULL`,
#'   [joint_inclusion_prob()] / [joint_expected_hits()] will error for
#'   this method.
#' @param fixed_size Does this method always produce exactly `n` units?
#'   Must be `TRUE` for `type = "wr"`.
#' @param variance_family Optional declaration of the class of the
#'   design, which decides how design-based variance may be estimated
#'   for this method, for downstream packages that export designs for
#'   variance estimation. One of `"srs"`, `"pps_brewer"`, `"poisson"`,
#'   `"wr"`, `"systematic"`, `"balanced"`, `"spatial"`, `"pmr"`, or
#'   `"unsupported"`. See **Variance families** below. `NULL` (the
#'   default) means undeclared: consumers fall back on inferring a
#'   treatment from `type` and `fixed_size`.
#' @param supports_prn Does this method support permanent random
#'   numbers for sample coordination? `TRUE` or `FALSE`, for every
#'   method type. `NULL` (the default) resolves to `FALSE`.
#' @param supports_aux Does this method use auxiliary balancing
#'   variables? Set to `TRUE` or `FALSE` for `type = "balanced_wor"`.
#'   `NULL` (the default) resolves to `TRUE` for balanced methods and
#'   `FALSE` otherwise. Set it to `FALSE` for spread-only (spatially
#'   balanced) methods such as the local pivotal method, so that passing
#'   `aux` to [balanced_wor()] is an error instead of being silently
#'   ignored. Leave `NULL` for `"wor"` and `"wr"` methods.
#' @param supports_strata Does this method support stratified balanced
#'   sampling? Set to `TRUE` or `FALSE` for `type = "balanced_wor"`.
#'   `NULL` (the default) resolves to `FALSE`. When `FALSE`, passing
#'   `strata` to [balanced_wor()] with this method is an error, and
#'   `sample_fn` does not need a `strata` argument. Leave `NULL` for
#'   `"wor"` and `"wr"` methods.
#' @param supports_spread Does this method support spatial spreading
#'   (well-spread / spatially balanced sampling)? Set to `TRUE` or
#'   `FALSE` for `type = "balanced_wor"`. `NULL` (the default) resolves to
#'   `FALSE`. When `FALSE`, passing `spread` to [balanced_wor()] with
#'   this method is an error, and `sample_fn` does not need a `spread`
#'   argument. When `TRUE`, the method may use `spread` but is still called
#'   without it, so a `sample_fn` that cannot work without `spread` should
#'   check for it. Leave `NULL` for `"wor"` and `"wr"` methods.
#' @param probabilities Where the method sits in the first-order
#'   probability taxonomy, for downstream packages that weight or
#'   record per-unit selection probabilities:
#'   - `"exact"`: the true first-order inclusion probabilities
#'     (types `"wor"` and `"balanced_wor"`) or expected hits (type
#'     `"wr"`) equal the `pik` or `hits` vector passed to `sample_fn`,
#'     as for Sampford or the cube method.
#'   - `"approximate"`: `pik` or `hits` is the method's first-order target,
#'     achieved up to a documented approximation, as for Pareto or
#'     sequential Poisson order sampling. Design weights `1/pik`
#'     remain standard practice.
#'   - `"unknown"` (the default): `pik` or `hits` is an input weight or
#'     preference only, so the corresponding first-order quantities
#'     are not known. The toy WOR sampler in the examples is such a method:
#'     successive sampling with `prob = pik` does not yield inclusion
#'     probabilities equal to `pik`, so its design weights `1/pik`
#'     would be systematically biased, not merely noisy. (The same
#'     draw \emph{with} replacement does honor expected hits, so a
#'     multinomial-style `type = "wr"` method declares `"exact"`.)
#'
#'   The default is deliberately strict: if you have not established
#'   which tier your method is in, its selection probabilities are
#'   unknown, and downstream packages that weight estimation by
#'   `1/pik` may refuse to draw with it rather than produce biased
#'   weights. The declaration describes the method and never disables
#'   it. sondage checks one consequence of it on every draw. A unit with
#'   `pik` exactly 1 is in every sample of a design whose inclusion
#'   probabilities are `pik`, so a sample that leaves one out is refused
#'   for an `"exact"` method and draws the warning
#'   `sondage_warning_certainty_missed` for an `"approximate"` one. An
#'   `"unknown"` method reads `pik` as a weight only, makes no such
#'   promise, and is not checked. Beyond that, like
#'   `variance_family`, the declaration is an assertion by the method
#'   author that sondage cannot verify. The package vignette shows
#'   how to check a first-order contract by simulation.
#' @param joint_probabilities How `joint_fn` computes the joint inclusion
#'   probabilities (types `"wor"` and `"balanced_wor"`) or joint expected hits
#'   (type `"wr"`): `"exact"`, `"approximate"` (a documented approximation,
#'   such as the high-entropy one of [he_jip()]), or `"simulated"` (Monte
#'   Carlo, so the values carry simulation error). `"none"` declares that
#'   the method returns no joint quantities. Without `joint_fn`, only
#'   `NULL` or `"none"` is accepted, and [method_spec()] reports `"none"`.
#'   With `joint_fn`, `NULL` (the default) leaves it undeclared, and
#'   [method_spec()] reports `NULL`.
#' @param joint_zeros Whether a pair of distinct units can have a zero
#'   joint inclusion probability or zero joint expected hits, which rules
#'   out variance forms that divide by them. Only pairs whose marginals are
#'   strictly between 0 and 1 (for type `"wr"`, expected hits that are not
#'   whole) count, in a draw that keeps at least two places for them. A
#'   draw of size 1, or one place left after the certainty units, forces
#'   zeros in every design, and those are not counted. For type `"wr"` the
#'   declaration is about total hits, and makes no claim on the extra hits
#'   of a minimum-replacement design.
#'   - `"none"`: no such pair has a zero joint quantity, as for conditional
#'     Poisson sampling.
#'   - `"possible"`: some designs of the method have one, as systematic
#'     sampling does on many frames.
#'   - `"unknown"`: neither is established. `NULL` (the default) is
#'     reported as `"unknown"` by [method_spec()].
#'
#' @section Contracts:
#'
#' **`sample_fn(pik, n = NULL, prn = NULL, ...)`** (type `"wor"`)
#' \describe{
#'   \item{`pik`}{Inclusion probabilities, numeric vector of length N.}
#'   \item{`n`}{Sample size: `round(sum(pik))` for a fixed-size method,
#'     and the expected size `sum(pik)`, a double, for a method registered
#'     with `fixed_size = FALSE`.}
#'   \item{`prn`}{Permanent random numbers (numeric vector length N,
#'     values in (0,1)), or `NULL`. Supplying `prn` is an error when the
#'     method is registered with `supports_prn = FALSE`, and `sample_fn`
#'     is not called.}
#'   \item{Returns}{Integer vector of selected unit indices (1-based).
#'     Indices are distinct and have length `n` for fixed-size methods,
#'     or varying length for random-size methods. They never include a
#'     unit with `pik` exactly 0, and include every unit with `pik`
#'     exactly 1 (see `probabilities`). The dispatcher validates the
#'     type, range, size, and replacement rules before constructing the
#'     sample object.}
#' }
#'
#' **`sample_fn(hits, n = NULL, prn = NULL, ...)`** (type `"wr"`)
#' \describe{
#'   \item{`hits`}{Expected hits, numeric vector of length N.}
#'   \item{`n`}{Target sample size, equal to `round(sum(hits))`.}
#'   \item{`prn`}{Permanent random numbers (numeric vector length N,
#'     values in (0,1)), or `NULL`. Supplying `prn` is an error when the
#'     method is registered with `supports_prn = FALSE`, and `sample_fn`
#'     is not called.}
#'   \item{Returns}{Integer vector of `n` selected unit indices (1-based),
#'     with possible repeats and never a unit with `hits` exactly 0. The
#'     dispatcher validates the type, range, size, and replacement rules
#'     before constructing the sample object.}
#' }
#'
#' **`sample_fn(pik, n = NULL, aux = NULL, ...)`** (type `"balanced_wor"`)
#' \describe{
#'   \item{`pik`}{Inclusion probabilities, numeric vector of length N.}
#'   \item{`n`}{Target sample size (integer when `fixed_size`,
#'     otherwise `sum(pik)`).}
#'   \item{`aux`}{Auxiliary balancing matrix (N x p, double), or
#'     `NULL`. Passed through as supplied to [balanced_wor()] after
#'     validation. The sample-size constraint is \strong{not}
#'     prepended, so add it yourself if your algorithm needs it
#'     (e.g. `cbind(pik, aux)`). Methods registered with
#'     `supports_aux = FALSE` always receive `aux = NULL`.}
#'   \item{`strata`}{Only when registered with
#'     `supports_strata = TRUE` and the caller supplies `strata`:
#'     an integer vector (length N) of dense stratum labels `1:H`.
#'     Declare it as `strata = NULL` in your function signature. When
#'     the method is fixed-size and every stratum's `pik` sum to a whole
#'     number, it must select `round(sum(pik[strata == h]))` units in
#'     each stratum `h`, and [balanced_wor()] checks each stratum.}
#'   \item{`spread`}{Only when registered with
#'     `supports_spread = TRUE` and the caller supplies `spread`:
#'     a numeric matrix (N x d, double) of spatial coordinates (or
#'     other spreading variables). Declare it as `spread = NULL` in
#'     your function signature.}
#'   \item{`prn`}{Only when registered with `supports_prn = TRUE` and
#'     the caller supplies `prn`: permanent random numbers (numeric
#'     vector length N, values in (0,1)). Declare it as `prn = NULL` in
#'     your function signature.}
#'   \item{Returns}{Integer vector of distinct selected unit indices
#'     (1-based), never a unit with `pik` exactly 0, and every unit with
#'     `pik` exactly 1 (see `probabilities`). The dispatcher validates
#'     the returned indices.}
#' }
#'
#' **`joint_fn(pik, sample_idx = NULL, ...)`** (optional, types `"wor"`
#' and `"balanced_wor"`)
#' \describe{
#'   \item{`pik`}{Inclusion probabilities, numeric vector of length N.}
#'   \item{`eps`}{If the function explicitly declares an `eps` formal,
#'     it receives the value supplied to [joint_inclusion_prob()].}
#'   \item{`sample_idx`}{When non-NULL, an integer vector of sampled
#'     unit indices. Return only the submatrix for these units.}
#'   \item{Returns}{Symmetric matrix of joint inclusion probabilities
#'     (N x N when `sample_idx` is NULL, `length(sample_idx)` x
#'     `length(sample_idx)` otherwise). The dispatcher validates that
#'     the matrix has the required dimensions and contains finite,
#'     symmetric numeric values.}
#' }
#'
#' **`joint_fn(hits, sample_idx = NULL, ...)`** (optional, type `"wr"`)
#' \describe{
#'   \item{`hits`}{Expected hits, numeric vector of length N, renormalized
#'     to sum exactly to the integer sample size `n`.}
#'   \item{`nsim`}{If the function explicitly declares an `nsim` formal,
#'     it receives the value supplied to [joint_expected_hits()].}
#'   \item{`sample_idx`}{When non-NULL, an integer vector of distinct
#'     sampled unit indices. Return only the submatrix for these units.}
#'   \item{Returns}{Symmetric matrix of joint expected hits
#'     (N x N when `sample_idx` is NULL, `length(sample_idx)` x
#'     `length(sample_idx)` otherwise). The dispatcher validates that
#'     the matrix has the required dimensions and contains finite,
#'     symmetric numeric values.}
#' }
#'
#' @section Variance families:
#'
#' `variance_family` names the estimator treatment a variance consumer
#' (such as a survey-export package) should apply to samples drawn
#' with this method. Selection metadata alone cannot determine it: a
#' fixed-size WOR method may need Brewer's unequal-probability
#' approximation or an SRS-style variance, and for a random-size WOR
#' method no safe inference exists at all, because a Poisson-type
#' method (independent selections) and a correlated random-size
#' scheme need different estimators.
#'
#' \describe{
#'   \item{`"srs"`}{Equal-probability fixed-size WOR. SRS-style
#'     variance with a finite population correction. Requires
#'     `type = "wor"` and `fixed_size = TRUE`.}
#'   \item{`"pps_brewer"`}{Fixed-size unequal-probability WOR of high
#'     entropy. Brewer's approximation from the marginal inclusion
#'     probabilities. Requires `fixed_size = TRUE`.}
#'   \item{`"poisson"`}{Random-size WOR with \strong{independent}
#'     selections (Poisson-type). Exact Poisson linearization.
#'     Requires `type = "wor"` and `fixed_size = FALSE`.}
#'   \item{`"wr"`}{With-replacement selection by independent draws, as
#'     for `"multinomial"`. Hansen-Hurwitz variance, design-unbiased, no
#'     finite population correction. Requires `type = "wr"`.}
#'   \item{`"pmr"`}{Probability minimum replacement: each unit's hits
#'     are the floor or the ceiling of its expected hits, as for `"chromy"`
#'     and `"systematic_mr"`. The hits are dependent, so Hansen-Hurwitz is
#'     an approximation, often conservative. Requires `type = "wr"`.}
#'   \item{`"systematic"`}{One random start along an ordered list, with
#'     equal or unequal probabilities. The joint inclusion probabilities
#'     depend on the order and can be zero. Requires `type = "wor"` and
#'     `fixed_size = TRUE`.}
#'   \item{`"balanced"`}{Balanced on auxiliary totals, as for the cube
#'     method, so a residual variance form for balanced sampling applies.
#'     Requires `type = "balanced_wor"`, `fixed_size = TRUE`, and
#'     `supports_aux = TRUE`.}
#'   \item{`"spatial"`}{Spread over a space, as for the local pivotal
#'     method or spatially correlated Poisson sampling, so a local-mean
#'     variance form applies. Requires `type = "balanced_wor"` and
#'     `supports_spread = TRUE`.}
#'   \item{`"unsupported"`}{No linearization treatment is valid.
#'     Consumers should refuse to linearize and point to replicate
#'     methods instead. The correct declaration for correlated
#'     random-size schemes. Always allowed.}
#' }
#'
#' Each type allows only the families that can describe it. Type
#' `"wor"` allows `"srs"`, `"pps_brewer"`, `"poisson"`, `"systematic"`,
#' and `"unsupported"`. Type `"wr"` allows `"wr"`, `"pmr"`, and
#' `"unsupported"`. Type `"balanced_wor"` allows `"pps_brewer"`, `"balanced"`,
#' `"spatial"`, and `"unsupported"`, since balancing constraints couple
#' selections across units and `"poisson"` can never hold for them.
#'
#' The declaration is an assertion by the method author, not
#' something sondage can verify. `"poisson"` in particular asserts
#' that units are selected independently, and a wrong declaration
#' produces silently wrong variance estimates for every user of the
#' method. The package vignette
#' (`vignette("custom-methods", package = "sondage")`) shows how to
#' check a declared family by simulation.
#'
#' @return Invisible `NULL`, called for its side effect.
#'
#' @seealso [registered_methods()], [is_registered_method()],
#'   [unregister_method()], [method_spec()], [unequal_prob_wor()],
#'   [unequal_prob_wr()], [balanced_wor()]
#'
#' @examples
#' # Register a toy random sampler. Successive sampling with
#' # prob = pik does not give first-order inclusion probabilities
#' # equal to pik, so its probabilities stay "unknown" (the default).
#' my_sampler <- function(pik, n = NULL, prn = NULL, ...) {
#'   sample.int(length(pik), size = n, prob = pik)
#' }
#' register_method(
#'   "toy",
#'   type = "wor",
#'   sample_fn = my_sampler
#' )
#' s <- unequal_prob_wor(c(0.3, 0.3, 0.4), method = "toy")
#' s$method
#'
#' # Register a toy balanced sampler (ignores aux, keeps size fixed)
#' my_balanced <- function(pik, n = NULL, aux = NULL, ...) {
#'   sample.int(length(pik), size = n, prob = pik)
#' }
#' register_method("toy_bal", type = "balanced_wor", sample_fn = my_balanced)
#' s <- balanced_wor(c(0.3, 0.3, 0.4), method = "toy_bal")
#' s$method
#'
#' # Clean up
#' unregister_method("toy")
#' unregister_method("toy_bal")
#'
#' @export
register_method <- function(
  name,
  type = c("wor", "wr", "balanced_wor"),
  sample_fn,
  joint_fn = NULL,
  fixed_size = TRUE,
  variance_family = NULL,
  supports_prn = NULL,
  supports_aux = NULL,
  supports_strata = NULL,
  supports_spread = NULL,
  probabilities = c("unknown", "exact", "approximate"),
  joint_probabilities = NULL,
  joint_zeros = NULL
) {
  name <- .check_method_name(name)
  # "balanced" is the former name of "balanced_wor", still accepted
  if (identical(type, "balanced")) {
    type <- "balanced_wor"
  }
  type <- .match_choice(type, c("wor", "wr", "balanced_wor"), "type")
  if (!is.function(sample_fn)) {
    .abort("'sample_fn' must be a function", call. = FALSE)
  }
  if (!is.null(joint_fn) && !is.function(joint_fn)) {
    .abort("'joint_fn' must be a function or NULL", call. = FALSE)
  }
  if (!isTRUE(fixed_size) && !isFALSE(fixed_size)) {
    .abort("'fixed_size' must be TRUE or FALSE", call. = FALSE)
  }
  variance_family <- .check_declaration(
    variance_family,
    .variance_families,
    "variance_family"
  )
  if (!is.null(variance_family)) {
    if (
      variance_family %in%
        c("srs", "pps_brewer", "systematic", "balanced") &&
        !fixed_size
    ) {
      .abort(
        sprintf(
          "variance_family \"%s\" requires fixed_size = TRUE",
          variance_family
        ),
        call. = FALSE
      )
    }
    if (variance_family == "poisson" && (type != "wor" || fixed_size)) {
      .abort(
        "variance_family \"poisson\" requires type = \"wor\" and ",
        "fixed_size = FALSE: it asserts independent selections with ",
        "a random sample size",
        call. = FALSE
      )
    }
    if (variance_family == "wr" && type != "wr") {
      .abort("variance_family \"wr\" requires type = \"wr\"", call. = FALSE)
    }
    allowed <- .type_families[[type]]
    if (!(variance_family %in% allowed)) {
      .abort(
        sprintf(
          "type = \"%s\" methods only allow variance_family %s, not \"%s\"",
          type,
          .quote_choices(allowed),
          variance_family
        ),
        call. = FALSE
      )
    }
  }
  probabilities <- .match_choice(
    probabilities,
    c("unknown", "exact", "approximate"),
    "probabilities"
  )
  if (type == "wr" && !fixed_size) {
    .abort(
      "type = \"wr\" methods require fixed_size = TRUE",
      call. = FALSE
    )
  }
  if (type != "balanced_wor") {
    if (!is.null(supports_aux)) {
      .abort(
        "'supports_aux' only applies to type = \"balanced_wor\"",
        call. = FALSE
      )
    }
    if (!is.null(supports_strata)) {
      .abort(
        "'supports_strata' only applies to type = \"balanced_wor\"",
        call. = FALSE
      )
    }
    if (!is.null(supports_spread)) {
      .abort(
        "'supports_spread' only applies to type = \"balanced_wor\"",
        call. = FALSE
      )
    }
  }
  capability_flags <- list(
    supports_prn = supports_prn,
    supports_aux = supports_aux,
    supports_strata = supports_strata,
    supports_spread = supports_spread
  )
  for (flag in names(capability_flags)) {
    value <- capability_flags[[flag]]
    if (!is.null(value) && !isTRUE(value) && !isFALSE(value)) {
      .abort(
        sprintf("'%s' must be TRUE or FALSE when supplied", flag),
        call. = FALSE
      )
    }
  }
  if (is.null(supports_prn)) {
    supports_prn <- FALSE
  }
  if (is.null(supports_aux)) {
    supports_aux <- type == "balanced_wor"
  }
  if (is.null(supports_strata)) {
    supports_strata <- FALSE
  }
  if (is.null(supports_spread)) {
    supports_spread <- FALSE
  }
  # Read the resolved flags, so a balanced method declaring "balanced"
  # need not name supports_aux, which defaults to TRUE for its type
  if (identical(variance_family, "balanced") && !supports_aux) {
    .abort(
      "variance_family \"balanced\" requires supports_aux = TRUE: a method ",
      "that cannot receive 'aux' cannot be balanced on it",
      call. = FALSE
    )
  }
  if (identical(variance_family, "spatial") && !supports_spread) {
    .abort(
      "variance_family \"spatial\" requires supports_spread = TRUE: a method ",
      "that cannot receive 'spread' cannot be spread on it",
      call. = FALSE
    )
  }
  joint_probabilities <- .check_declaration(
    joint_probabilities,
    .joint_probabilities,
    "joint_probabilities"
  )
  if (is.null(joint_fn)) {
    if (!is.null(joint_probabilities) && joint_probabilities != "none") {
      .abort(
        sprintf(
          "joint_probabilities \"%s\" requires a 'joint_fn'",
          joint_probabilities
        ),
        call. = FALSE
      )
    }
    joint_probabilities <- "none"
  } else if (identical(joint_probabilities, "none")) {
    .abort(
      "joint_probabilities \"none\" declares no joint quantities, but a ",
      "'joint_fn' is supplied",
      call. = FALSE
    )
  }
  joint_zeros <- .check_declaration(joint_zeros, .joint_zeros, "joint_zeros")
  if (is.null(joint_zeros)) {
    joint_zeros <- "unknown"
  }

  # Reject collisions with built-in methods
  all_builtin <- unique(c(
    names(.wor_specs),
    names(.wr_specs),
    names(.ep_wor_specs),
    names(.ep_wr_specs),
    names(.balanced_specs),
    names(.balanced_wr_specs)
  ))
  if (name %in% all_builtin) {
    .abort(
      sprintf("'%s' is a built-in method and cannot be overridden", name),
      call. = FALSE
    )
  }
  # Registered names are looked up first, so none may start a built-in name
  prefixed <- all_builtin[startsWith(all_builtin, name)]
  if (length(prefixed)) {
    .abort(
      sprintf(
        paste0(
          "'%s' is the start of the built-in method name%s %s. Choose a ",
          "name that does not abbreviate a built-in one"
        ),
        name,
        if (length(prefixed) == 1L) "" else "s",
        paste(sprintf("'%s'", unique(prefixed)), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  if (is_registered_method(name)) {
    .abort(
      sprintf(
        "method '%s' is already registered; call unregister_method(\"%s\") ",
        name,
        name
      ),
      "before registering a replacement",
      call. = FALSE
    )
  }
  # The dispatchers pass these by name; the marginals need an argument
  # of their own
  marginals <- if (type == "wr") "expected hits" else "inclusion probabilities"
  sample_args <- if (type == "balanced_wor") {
    c(
      "n",
      "aux",
      if (supports_strata) "strata",
      if (supports_spread) "spread",
      if (supports_prn) "prn"
    )
  } else {
    c("n", "prn")
  }
  .check_fn_formals(
    sample_fn,
    "sample_fn",
    sample_args,
    c("n", "prn", "aux", "strata", "spread"),
    marginals
  )
  joint_slot <- NULL
  if (!is.null(joint_fn)) {
    joint_slot <- .check_fn_formals(
      joint_fn,
      "joint_fn",
      "sample_idx",
      c("sample_idx", "eps", "nsim"),
      marginals
    )
  }

  .method_registry[[name]] <- list(
    name = name,
    type = type,
    sample_fn = sample_fn,
    joint_fn = joint_fn,
    joint_slot = joint_slot,
    fixed_size = fixed_size,
    variance_family = variance_family,
    joint_probabilities = joint_probabilities,
    joint_zeros = joint_zeros,
    supports_prn = supports_prn,
    supports_aux = supports_aux,
    supports_strata = supports_strata,
    supports_spread = supports_spread,
    probabilities = probabilities
  )

  invisible(NULL)
}

# The variance families each registered type admits
.type_families <- list(
  wor = c("srs", "pps_brewer", "poisson", "systematic", "unsupported"),
  wr = c("wr", "pmr", "unsupported"),
  balanced_wor = c("pps_brewer", "balanced", "spatial", "unsupported")
)

# "a", "b" or "c"
.quote_choices <- function(choices) {
  quoted <- sprintf('"%s"', choices)
  if (length(quoted) == 1L) {
    return(quoted)
  }
  paste(
    paste(quoted[-length(quoted)], collapse = ", "),
    quoted[[length(quoted)]],
    sep = " or "
  )
}

# A declaration is NULL or exactly one of its values, with no partial
# matching, since it is read by other packages
.check_declaration <- function(x, choices, name) {
  if (is.null(x)) {
    return(NULL)
  }
  if (!is.character(x) || length(x) != 1L || is.na(x) || !(x %in% choices)) {
    .abort(
      sprintf("'%s' must be NULL or one of: ", name),
      paste0('"', choices, '"', collapse = ", "),
      call. = FALSE
    )
  }
  x
}

#' List Registered Custom Methods
#'
#' @return A character vector of registered method names (empty if none).
#'
#' @seealso [register_method()]
#'
#' @examples
#' registered_methods()
#'
#' @export
registered_methods <- function() {
  ls(.method_registry)
}

#' Check Whether a Method Is Registered
#'
#' @param name Method name (character string).
#' @return `TRUE` if the method has been registered via
#'   [register_method()], `FALSE` otherwise.
#'
#' @seealso [register_method()]
#'
#' @examples
#' is_registered_method("foo")
#'
#' @export
is_registered_method <- function(name) {
  name <- .check_method_name(name)
  exists(name, envir = .method_registry, inherits = FALSE)
}

#' Remove a Registered Method
#'
#' @param name Method name to unregister.
#' @return Invisible `TRUE` if the method was removed, `FALSE` if it
#'   was not registered.
#'
#' @seealso [register_method()]
#'
#' @examples
#' unregister_method("nonexistent")
#'
#' @export
unregister_method <- function(name) {
  if (is_registered_method(name)) {
    rm(list = name, envir = .method_registry)
    invisible(TRUE)
  } else {
    invisible(FALSE)
  }
}

#' Stop when a registered method is used through the wrong dispatcher.
#' @noRd
.check_registered_type <- function(reg, expected) {
  if (reg$type != expected) {
    entry_point <- switch(
      reg$type,
      wor = "unequal_prob_wor()",
      wr = "unequal_prob_wr()",
      balanced_wor = "balanced_wor()"
    )
    .abort(
      sprintf(
        "method '%s' is registered as type '%s'; use %s",
        reg$name,
        reg$type,
        entry_point
      ),
      call. = FALSE
    )
  }
}

#' Hint appended to a rejected sample that looks like an inclusion indicator.
#'
#' Called only once a sample has failed validation, so valid draws pay nothing.
#'
#' @noRd
.indicator_hint <- function(sample, N) {
  is_indicator <- (is.numeric(sample) || is.logical(sample)) &&
    length(sample) == N &&
    !anyNA(sample) &&
    all(sample == 0 | sample == 1)
  if (is_indicator) {
    " (sample_fn may have returned a 0/1 indicator, which() gives the indices)"
  } else {
    ""
  }
}

#' Validate the indices a registered sample_fn returned
#'
#' Every failure carries the class `sondage_error_invalid_sample` and the
#' field `method`. `chance`, when given, comes from `.chance_units()`, and
#' a selected unit whose chance is zero is refused, with the field `units`.
#' `takes`, when given, holds the stratum takes of a fixed-size stratified
#' draw as returned by `.stratum_takes()`, and the realized count of each
#' stratum is then checked against it. A failed stratum check also reports
#' `strata`, `expected` and `realized` for the strata that missed their
#' take.
#'
#' @noRd
.check_registered_sample <- function(
  sample,
  N,
  n,
  method,
  fixed_size,
  replace,
  chance = NULL,
  takes = NULL
) {
  prefix <- sprintf("registered method '%s' returned", method)
  fail <- function(..., data = list()) {
    .abort(
      prefix,
      ...,
      class = "sondage_error_invalid_sample",
      data = c(list(method = method), data),
      call. = FALSE
    )
  }
  if (!is.numeric(sample) || !is.null(dim(sample))) {
    fail(" a sample that is not a numeric vector", .indicator_hint(sample, N))
  }
  if (any(!is.finite(sample))) {
    fail(" non-finite sample indices")
  }
  if (any(sample != trunc(sample))) {
    fail(" non-integer sample indices")
  }
  if (any(sample < 1 | sample > N)) {
    fail(sprintf(" sample indices outside 1:%d", N), .indicator_hint(sample, N))
  }
  if (!replace && anyDuplicated(sample)) {
    fail(" duplicate sample indices")
  }
  if (fixed_size && length(sample) != n) {
    fail(sprintf(" %d sample indices; expected %d", length(sample), n))
  }
  sample <- as.integer(sample)
  if (!is.null(chance$zero)) {
    hit <- sort(unique(sample[chance$zero[sample]]))
    if (length(hit)) {
      fail(
        sprintf(
          " %d %s with %s (%s)",
          length(hit),
          if (length(hit) == 1L) "unit" else "units",
          chance$zero_label,
          .unit_list(hit)
        ),
        data = list(units = hit)
      )
    }
  }
  if (!is.null(takes)) {
    realized <- tabulate(takes$strata[sample], nbins = length(takes$take))
    off <- which(realized != takes$take)
    if (length(off)) {
      shown <- utils::head(off, 5L)
      detail <- sprintf(
        "stratum %s: %d, expected %d",
        takes$labels[shown],
        realized[shown],
        takes$take[shown]
      )
      more <- if (length(off) > 5L) {
        sprintf("; and %d more", length(off) - 5L)
      } else {
        ""
      }
      # The total was checked above, so the deviations sum to zero and at
      # least two strata miss their take.
      fail(
        sprintf(
          " the wrong number of units in %d strata (%s%s)",
          length(off),
          paste(detail, collapse = "; "),
          more
        ),
        data = list(
          strata = takes$labels[off],
          expected = takes$take[off],
          realized = realized[off]
        )
      )
    }
  }
  sample
}

#' Stratum takes of a fixed-size stratified draw
#'
#' `strata` are the dense codes from `.check_strata()` and `labels` the
#' caller's labels in code order. The take of stratum h is
#' `round(sum(pik[strata == h]))`, the size a fixed-size design must select
#' there once `.check_stratum_sizes()` has found every stratum sum whole.
#'
#' @noRd
.stratum_takes <- function(pik, strata, labels) {
  list(
    strata = strata,
    take = as.integer(round(as.numeric(rowsum(pik, strata, reorder = TRUE)))),
    labels = labels
  )
}

#' Units a registered method must leave out or must select
#'
#' A unit with `pik` or `hits` exactly 0 can never be in a sample, under
#' any type. A WOR or balanced unit with `pik` exactly 1 is in every
#' sample of a design whose inclusion probabilities are `pik`. Exact 0 and
#' exact 1 are the only values sondage treats as resolved, as elsewhere in
#' the package. WR methods get no certainty rule, since expected hits of 1
#' do not force a hit, so the WR dispatcher never calls
#' `.check_certainty()`. Nor do methods declared `"unknown"`, whose `pik`
#' is a weight only: for a sampler such as `sample.int(prob = pik)`, a
#' unit at 1 is routinely left out, and saying so would add nothing to the
#' declaration.
#'
#' @param chance `pik` or `hits`.
#' @param wr Is the method with replacement? Only the message wording
#'   depends on it.
#' @param probabilities The method's `probabilities` declaration.
#'
#' @return `NULL` when no unit is resolved, otherwise a list with `zero`
#'   (logical, or `NULL` when no unit is at 0), `zero_label`, `certain`
#'   (indices of units at 1) and `exact` (whether a missed certainty unit
#'   is an error rather than a warning).
#' @noRd
.chance_units <- function(chance, wr, probabilities) {
  zero <- chance == 0
  certain <- if (identical(probabilities, "unknown")) {
    integer(0)
  } else {
    which(chance == 1)
  }
  if (!any(zero) && !length(certain)) {
    return(NULL)
  }
  list(
    zero = if (any(zero)) zero,
    zero_label = if (wr) {
      "zero expected hits"
    } else {
      "zero inclusion probability"
    },
    certain = certain,
    exact = identical(probabilities, "exact")
  )
}

#' Certainty units a registered sample left out
#'
#' Refuses the sample when the method declares exact first-order
#' probabilities, which such a sample contradicts. Otherwise returns the
#' missed units, for `.warn_certainty_missed()` once all replicates are
#' drawn.
#'
#' @noRd
.check_certainty <- function(sample, chance, method) {
  if (is.null(chance) || !length(chance$certain)) {
    return(integer(0))
  }
  missed <- chance$certain[!(chance$certain %in% sample)]
  if (length(missed) && chance$exact) {
    .abort(
      sprintf(
        paste0(
          "registered method '%s' returned a sample without %d %s whose ",
          "inclusion probability is 1 (%s); a method registered with ",
          "probabilities = \"exact\" selects every such unit"
        ),
        method,
        length(missed),
        if (length(missed) == 1L) "unit" else "units",
        .unit_list(missed)
      ),
      class = "sondage_error_invalid_sample",
      data = list(method = method, units = missed),
      call. = FALSE
    )
  }
  missed
}

#' Warn once for certainty units missed across replicates
#'
#' @param missed List with one vector of missed units per replicate.
#' @noRd
.warn_certainty_missed <- function(missed, method, nrep) {
  reps <- sum(lengths(missed) > 0L)
  if (reps == 0L) {
    return(invisible(NULL))
  }
  units <- sort(unique(unlist(missed)))
  .warn(
    sprintf(
      "registered method '%s' left out %d %s whose inclusion probability is 1 (%s)",
      method,
      length(units),
      if (length(units) == 1L) "unit" else "units",
      .unit_list(units)
    ),
    if (nrep > 1L) sprintf(" in %d of %d replicates", reps, nrep),
    class = "sondage_warning_certainty_missed",
    data = list(method = method, units = units, replicates = reps, nrep = nrep),
    call. = FALSE
  )
}

#' "unit 3" or "units 2, 7 and 4 more", for messages
#' @noRd
.unit_list <- function(units) {
  if (length(units) == 1L) {
    return(sprintf("unit %d", units))
  }
  shown <- paste(utils::head(units, 5L), collapse = ", ")
  if (length(units) > 5L) {
    shown <- sprintf("%s and %d more", shown, length(units) - 5L)
  }
  paste("units", shown)
}

# The registered dispatchers and .registered_joint_or_stop() receive the
# caller's `...` as the list `dots`. With `...` as a formal, a name such as `m`
# or `q` would match one of their own arguments and shift the positional ones.

#' @noRd
.dispatch_registered_wor <- function(pik, method, nrep, prn, dots = list()) {
  reg <- .method_registry[[method]]
  .check_registered_type(reg, "wor")
  nrep <- .check_nrep_prn(
    nrep,
    prn,
    method,
    supports_prn = reg$supports_prn
  )

  .check_pik(pik, fixed_size = reg$fixed_size)
  N <- length(pik)
  if (!is.null(prn)) {
    .check_prn(prn, N)
  }
  n <- if (reg$fixed_size) as.integer(round(sum(pik))) else sum(pik)
  sample_args <- c(list(pik, n = n, prn = prn), dots)
  chance <- .chance_units(pik, wr = FALSE, reg$probabilities)
  missed <- vector("list", nrep)
  rep_i <- 0L

  draw <- function() {
    idx <- .check_registered_sample(
      do.call(reg$sample_fn, sample_args),
      N,
      n,
      method,
      reg$fixed_size,
      replace = FALSE,
      chance = chance
    )
    rep_i <<- rep_i + 1L
    missed[rep_i] <<- list(.check_certainty(idx, chance, method))
    idx
  }

  if (nrep == 1L) {
    idx <- draw()
    out <- .new_wor_sample(
      idx,
      pik,
      n,
      N,
      method,
      reg$fixed_size,
      "unequal_prob"
    )
  } else if (reg$fixed_size) {
    n_int <- as.integer(round(sum(pik)))
    mat <- matrix(0L, n_int, nrep)
    for (i in seq_len(nrep)) {
      mat[, i] <- draw()
    }
    out <- .new_wor_sample(mat, pik, n_int, N, method, TRUE, "unequal_prob")
  } else {
    samples <- lapply(seq_len(nrep), function(i) draw())
    out <- .new_wor_sample(samples, pik, n, N, method, FALSE, "unequal_prob")
  }
  .warn_certainty_missed(missed, method, nrep)
  out
}

#' @noRd
.dispatch_registered_wr <- function(hits, method, nrep, prn, dots = list()) {
  reg <- .method_registry[[method]]
  .check_registered_type(reg, "wr")
  nrep <- .check_nrep_prn(
    nrep,
    prn,
    method,
    supports_prn = reg$supports_prn
  )

  n <- .check_hits(hits)
  N <- length(hits)
  if (!is.null(prn)) {
    .check_prn(prn, N)
  }
  prob <- hits / sum(hits)
  sample_args <- c(list(hits, n = n, prn = prn), dots)
  chance <- .chance_units(hits, wr = TRUE, reg$probabilities)

  draw <- function() {
    .check_registered_sample(
      do.call(reg$sample_fn, sample_args),
      N,
      n,
      method,
      reg$fixed_size,
      replace = TRUE,
      chance = chance
    )
  }

  if (nrep == 1L) {
    idx <- draw()
    realized_hits <- tabulate(idx, nbins = N)
    .new_wr_sample(
      idx,
      prob,
      realized_hits,
      n,
      N,
      method,
      reg$fixed_size,
      "unequal_prob"
    )
  } else {
    sample_mat <- matrix(0L, n, nrep)
    hits_mat <- matrix(0L, N, nrep)
    for (i in seq_len(nrep)) {
      idx <- draw()
      sample_mat[, i] <- idx
      hits_mat[, i] <- tabulate(idx, nbins = N)
    }
    .new_wr_sample(
      sample_mat,
      prob,
      hits_mat,
      n,
      N,
      method,
      reg$fixed_size,
      "unequal_prob"
    )
  }
}

#' @noRd
.dispatch_registered_balanced <- function(
  pik,
  aux,
  strata,
  spread,
  method,
  nrep,
  prn = NULL,
  dots = list()
) {
  reg <- .method_registry[[method]]
  .check_registered_type(reg, "balanced_wor")
  nrep <- .check_nrep_prn(
    nrep,
    prn,
    method,
    supports_prn = reg$supports_prn
  )

  .check_pik(pik, fixed_size = reg$fixed_size)
  N <- length(pik)
  if (!is.null(prn)) {
    .check_prn(prn, N)
  }

  if (!is.null(aux)) {
    if (!reg$supports_aux) {
      .abort(
        sprintf(
          paste0(
            "method '%s' does not use auxiliary balancing variables ",
            "(registered with supports_aux = FALSE)"
          ),
          method
        ),
        call. = FALSE
      )
    }
    aux <- .check_cube_aux(aux, N)
  }

  strata_int <- NULL
  fixed_size <- reg$fixed_size
  if (!is.null(strata)) {
    if (!reg$supports_strata) {
      .abort(
        sprintf(
          paste0(
            "method '%s' does not support stratified balanced sampling ",
            "(registered with supports_strata = FALSE)"
          ),
          method
        ),
        call. = FALSE
      )
    }
    strata_int <- .check_strata(strata, N)
    fixed_size <- fixed_size && all(.check_stratum_sizes(pik, strata))
  }

  if (!is.null(spread)) {
    if (!reg$supports_spread) {
      .abort(
        sprintf(
          paste0(
            "method '%s' does not support spatial spreading ",
            "(registered with supports_spread = FALSE)"
          ),
          method
        ),
        call. = FALSE
      )
    }
    spread <- .check_cube_aux(spread, N, what = "spread")
    if (ncol(spread) == 0L) {
      .abort("'spread' must have at least one column", call. = FALSE)
    }
  }

  # Keyed on the registration, and rounded: sum(pik) may carry a residue
  n <- if (reg$fixed_size) as.integer(round(sum(pik))) else sum(pik)

  # Optional design inputs are passed only when supplied, so minimal
  # sample_fn signatures (pik, n, aux, ...) keep working.
  sample_args <- list(pik, n = n, aux = aux)
  if (!is.null(strata_int)) {
    sample_args$strata <- strata_int
  }
  if (!is.null(spread)) {
    sample_args$spread <- spread
  }
  if (!is.null(prn)) {
    sample_args$prn <- prn
  }
  sample_args <- c(sample_args, dots)

  # A fixed-size method given strata must select each stratum's take. The
  # total alone lets a method that ignores strata pass.
  takes <- NULL
  if (!is.null(strata_int) && fixed_size) {
    takes <- .stratum_takes(pik, strata_int, .strata_labels(strata))
  }

  chance <- .chance_units(pik, wr = FALSE, reg$probabilities)
  missed <- vector("list", nrep)
  rep_i <- 0L

  draw <- function() {
    idx <- .check_registered_sample(
      do.call(reg$sample_fn, sample_args),
      N,
      n,
      method,
      fixed_size,
      replace = FALSE,
      chance = chance,
      takes = takes
    )
    rep_i <<- rep_i + 1L
    missed[rep_i] <<- list(.check_certainty(idx, chance, method))
    idx
  }

  if (nrep == 1L) {
    sample_data <- draw()
  } else if (fixed_size) {
    sample_data <- matrix(0L, n, nrep)
    for (i in seq_len(nrep)) {
      sample_data[, i] <- draw()
    }
  } else {
    sample_data <- lapply(seq_len(nrep), function(i) draw())
  }
  .warn_certainty_missed(missed, method, nrep)

  # A design that the strata demoted to a random size records sum(pik),
  # a double, as the built-in cube does; sample_fn still got the integer
  .new_wor_sample(
    sample = sample_data,
    pik = pik,
    n = if (fixed_size) n else sum(pik),
    N = N,
    method = method,
    fixed_size = fixed_size,
    prob_class = "unequal_prob",
    extra_class = "balanced"
  )
}

#' @noRd
.registered_joint_or_stop <- function(
  method,
  marginals,
  sample_idx,
  quantity,
  generic_args,
  dots = list(),
  design_type = NULL
) {
  builtin <- any(vapply(
    .dispatcher_specs,
    function(spec) method %in% names(spec),
    logical(1)
  ))
  if (builtin) {
    .stop_no_joint(method, quantity)
  }
  if (!is_registered_method(method)) {
    # A design keeps its method by name only
    .abort(
      sprintf(
        paste0(
          "method '%s' of this design is neither built in nor registered; ",
          "a method that was unregistered must be registered again to ",
          "compute %s()"
        ),
        method,
        quantity
      ),
      class = "sondage_error_unknown_method",
      data = list(method = method),
      call. = FALSE
    )
  }
  reg <- .method_registry[[method]]
  # The design's own type decides when the name was registered again
  wanted <- if (!is.null(design_type)) {
    design_type
  } else if (identical(quantity, "joint_expected_hits")) {
    "wr"
  } else {
    c("wor", "balanced_wor")
  }
  if (!reg$type %in% wanted) {
    .abort(
      sprintf(
        paste0(
          "method '%s' is now registered as type '%s', which does not ",
          "match this design; register it again as the type the design ",
          "was drawn with"
        ),
        method,
        reg$type
      ),
      class = "sondage_error_unknown_method",
      data = list(method = method),
      call. = FALSE
    )
  }
  if (is.null(reg$joint_fn)) {
    .stop_no_joint(method, quantity)
  }
  if ("sample_idx" %in% names(dots)) {
    .abort(
      "'sample_idx' cannot be passed in '...'; use sampled_only = TRUE instead",
      call. = FALSE
    )
  }
  declared <- names(formals(reg$joint_fn))
  # The marginals go to the argument of joint_fn found at registration;
  # a dots argument of that name is refused
  slot <- reg$joint_slot
  if (!is.null(slot) && slot %in% names(dots)) {
    .abort(sprintf("unused argument in '...': '%s'", slot), call. = FALSE)
  }
  generic_args <- generic_args[names(generic_args) %in% declared]
  joint <- do.call(
    reg$joint_fn,
    c(list(marginals, sample_idx = sample_idx), dots, generic_args)
  )
  expected <- if (is.null(sample_idx)) length(marginals) else length(sample_idx)
  prefix <- sprintf("registered method '%s' returned", method)
  labels <- switch(
    quantity,
    joint_inclusion_prob = list(
      result = "a joint-inclusion-probability result",
      values = "joint inclusion probabilities",
      matrix = "joint-inclusion-probability matrix"
    ),
    joint_expected_hits = list(
      result = "a joint-expected-hits result",
      values = "joint expected hits",
      matrix = "joint-expected-hits matrix"
    )
  )
  if (!is.matrix(joint) || !is.numeric(joint) || is.complex(joint)) {
    .abort(
      prefix,
      " ",
      labels$result,
      " that is not a numeric matrix",
      call. = FALSE
    )
  }
  if (!identical(dim(joint), c(expected, expected))) {
    .abort(
      prefix,
      sprintf(
        " a %d x %d %s; expected %d x %d",
        nrow(joint),
        ncol(joint),
        labels$matrix,
        expected,
        expected
      ),
      call. = FALSE
    )
  }
  if (any(!is.finite(joint))) {
    .abort(
      prefix,
      " ",
      labels$values,
      " containing non-finite values",
      call. = FALSE
    )
  }
  if (
    !isTRUE(all.equal(
      joint,
      t(joint),
      tolerance = sqrt(.Machine$double.eps),
      check.attributes = FALSE
    ))
  ) {
    .abort(prefix, " a non-symmetric ", labels$matrix, call. = FALSE)
  }
  # The usual mistake of a hand-written joint_fn: a diagonal of products
  m <- if (is.null(sample_idx)) marginals else marginals[sample_idx]
  d <- diag(joint)
  tol <- sqrt(.Machine$double.eps) * max(1, abs(m))
  if (identical(quantity, "joint_inclusion_prob")) {
    gap <- max(abs(d - m), 0)
    if (gap > tol) {
      .abort(
        prefix,
        sprintf(
          paste0(
            " joint inclusion probabilities whose diagonal is not pik ",
            "(largest gap %.3g); the diagonal holds each unit's pik"
          ),
          gap
        ),
        call. = FALSE
      )
    }
  } else if (any(d < m - tol)) {
    .abort(
      prefix,
      " joint expected hits whose diagonal is below the expected hits; ",
      "the diagonal holds E(n_k^2), which is at least E(n_k)",
      call. = FALSE
    )
  }
  joint
}

#' Check that a registered function accepts what the dispatcher passes
#'
#' The marginals are passed without a name, so R gives them to the first
#' argument that no named argument takes. `function(n, prn)` has every
#' name the dispatcher needs and still failed at draw time with "unused
#' argument", since nothing was left for the marginals.
#'
#' @param fn The function.
#' @param what Its argument name, for the message.
#' @param needed Names the dispatcher always passes; '...' accepts them
#'   all.
#' @param named Every name the dispatcher or the generic can pass.
#' @param marginals "inclusion probabilities" or "expected hits".
#' @return The name of the argument that receives the marginals, or
#'   `NULL` when they go to '...', invisibly.
#' @noRd
.check_fn_formals <- function(
  fn,
  what,
  needed,
  named = needed,
  marginals = "marginals"
) {
  f <- names(formals(fn))
  free <- setdiff(f, c(named, "..."))
  slot <- if (length(free)) free[[1L]] else NULL
  if (is.null(slot) && !"..." %in% f) {
    .abort(
      sprintf(
        paste0(
          "'%s' has no argument for the %s, which are passed first and ",
          "without a name; add one before %s, or '...'"
        ),
        what,
        marginals,
        if (length(f)) {
          paste(sprintf("'%s'", f), collapse = ", ")
        } else {
          "its body"
        }
      ),
      call. = FALSE
    )
  }
  if ("..." %in% f) {
    return(invisible(slot))
  }
  missing_args <- setdiff(needed, f)
  if (length(missing_args)) {
    .abort(
      sprintf(
        "'%s' must accept the argument%s %s, or '...'",
        what,
        if (length(missing_args) == 1L) "" else "s",
        paste(sprintf("'%s'", missing_args), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  invisible(slot)
}
