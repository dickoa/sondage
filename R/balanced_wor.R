#' Balanced Sampling Without Replacement
#'
#' Draws a balanced sample using the cube method (Deville & \enc{Tillé}{Tille}, 2004),
#' or a spatially balanced (well-spread) sample using the local pivotal
#' method (\enc{Grafström}{Grafstrom}, \enc{Lundström}{Lundstrom} & Schelin,
#' 2012) or spatially correlated Poisson sampling
#' (\enc{Grafström}{Grafstrom}, 2012).
#' A balanced sample satisfies (approximately) the balancing equations
#' \eqn{\sum_{k \in S} x_k / \pi_k \approx \sum_{k \in U} x_k}{sum_S x_k / pi_k ~ sum_U x_k} for each
#' auxiliary variable \eqn{x}. A well-spread sample selects units that
#' are far apart in the space spanned by the spreading variables.
#'
#' @param pik A numeric vector of inclusion probabilities (length N).
#'   `sum(pik)` must be an integer to floating-point accuracy. See
#'   [unequal_prob_wor()] for the exact-0/1 handling of boundary
#'   values. The target sample size, `sum(pik)`, must be at least 1.
#' @param aux An optional numeric matrix or data frame (N x p) of
#'   auxiliary balancing variables. Each column defines a balancing constraint. The sample
#'   size constraint is always included automatically and `aux` specifies
#'   additional variables to balance on.
#'   When `NULL`, only the sample size is balanced (equivalent to an
#'   unbalanced fixed-size design).
#' @param strata An optional vector (length N) of stratum indicators:
#'   positive integers, a character vector or a factor, without missing
#'   values. Unused factor levels are dropped. Uses the stratified cube
#'   method
#'   (Chauvet & \enc{Tillé}{Tille}, 2006; Chauvet, 2009) to preserve within-stratum
#'   sample sizes while balancing on `aux`. Requires `sum(pik)` within
#'   each stratum to be close to an integer for exact sizes. If not, a
#'   warning is issued and `fixed_size` is set to `FALSE`.
#' @param spread An optional numeric matrix or data frame (N x d) of spatial
#'   coordinates (or other spreading variables) for well-spread,
#'   spatially balanced sampling. Required by the built-in `"lpm2"`
#'   and `"scps"` methods, and supported by methods registered via
#'   [register_method()] with `supports_spread = TRUE`. The built-in
#'   `"cube"` method does not use it and will error. A non-matrix
#'   vector is treated as a single spreading variable.
#' @param bounds An optional list with elements `B`, `lower`, and
#'   `upper` describing linear inequality constraints on the realized
#'   sample (Tripet & \enc{Tillé}{Tille}, 2026): `B` is a numeric
#'   matrix (N x q) whose columns are constraint variables, and the
#'   sample `s` is drawn so that
#'   \eqn{lower_j \le \sum_{k \in s} B_{kj} \le upper_j}{lower_j <= sum_s B_kj <= upper_j} for every
#'   constraint `j`. `-Inf` / `Inf` entries make a constraint
#'   one-sided, and `lower[j] == upper[j]` enforces an exact equality.
#'   The starting probabilities must be feasible:
#'   `lower <= colSums(B * pik) <= upper`. Only supported by the
#'   built-in `"cube"` method. See **Inequality constraints** below.
#' @param method The sampling method. `"cube"` (the default) balances
#'   on `aux`. `"lpm2"` (local pivotal method 2) and `"scps"`
#'   (spatially correlated Poisson sampling) spread on `spread`. The
#'   name of a balanced method added via [register_method()] is also
#'   accepted.
#' @param nrep Number of replicate samples (default 1). When `nrep > 1`,
#'   `$sample` holds a matrix (n x nrep) for fixed-size designs, or a
#'   list of integer vectors when within-stratum sizes are not exact.
#' @param prn Optional vector of permanent random numbers (length N,
#'   values in the open interval (0, 1)) for sample coordination.
#'   Supported by `"scps"` and by methods registered with
#'   `supports_prn = TRUE`. With `"scps"`, the sample is then a function
#'   of `pik`, `spread`, `prn` and the row order alone. See **Sample
#'   coordination** below. Cannot be combined with `nrep > 1`.
#' @param ... Additional arguments passed to methods:
#'   \describe{
#'     \item{`eps`}{Boundary tolerance (default `1e-10`, at most
#'       `1e-6`): decides when
#'       an updated \emph{working} probability has numerically reached
#'       0 or 1 (during the cube flight phase, or during the pivotal
#'       steps of `"lpm2"` or `"scps"`). It never reclassifies the input.
#'       Supplied `pik` inside `(0, eps]` or `[1 - eps, 1)` are rejected. Only
#'       `pik` of exactly 0 or exactly 1 enter the algorithm as
#'       already-resolved units. A value within `eps` of 0 or 1 is set to
#'       it, which moves the unit's inclusion probability by up to `eps`.
#'       A draw whose size or stratum takes this moved is refused with
#'       `sondage_error_invalid_sample`.}
#'     \item{`condition_aux`}{Logical. If `TRUE`, pre-conditions `aux` to
#'       improve numerical stability with ill-conditioned or collinear
#'       auxiliary variables (default `FALSE`). Each column is centered and
#'       scaled in the space the cube balances, `aux / pik`, so that the
#'       balancing equations are unchanged, and columns that depend on
#'       earlier ones or on the sample size constraint are dropped. The
#'       other columns keep their order.}
#'     \item{`qr_tol`}{Tolerance for QR rank detection when
#'       `condition_aux = TRUE`. It must be one finite, non-negative
#'       number (default `sqrt(.Machine$double.eps)`).}
#'   }
#'
#' @details
#' The cube method proceeds in two phases:
#' \describe{
#'   \item{Flight phase}{Probabilities are moved toward 0 or 1 while
#'     maintaining all balancing constraints. Each step resolves at
#'     least one unit. Terminates when fewer than p+1 undecided units
#'     remain.}
#'   \item{Landing phase}{Remaining undecided units are resolved by
#'     progressively relaxing balancing constraints, starting from the
#'     \strong{last} column of `aux`. Users should order auxiliary
#'     variables by importance (most important first).}
#' }
#'
#' The sample size constraint is always placed first (never relaxed
#' during landing). For stratified designs, within-stratum size
#' constraints are also placed first.
#'
#' With `strata`, units left after the flight within each stratum go to a
#' flight across strata, with one size constraint per stratum that still
#' has them. A stratum with fewer than `ncol(aux) + 2` undecided units
#' cannot fly on its own, so many small strata make that flight large:
#' each step works on a window of about one unit per such stratum, and the
#' cost grows faster than the square of the number of strata. Merging
#' small strata keeps such designs fast.
#'
#' Joint inclusion probabilities are approximated via the high-entropy
#' approximation (Brewer & Donadio, 2003). It uses only `pik`, so it ignores
#' `aux`, `strata`, and `bounds`, and it returns the same matrix as for an
#' unconstrained design. It can give a positive probability to a pair the
#' design excludes. For example, with strata of two units and one selection
#' in each, two units of the same stratum never occur together. The
#' marginal-defect warning of [joint_inclusion_prob()] does not detect this.
#' For a stratified or strongly constrained design, prefer Monte Carlo
#' estimates of the joint probabilities or a variance method suited to
#' balanced sampling. With strata whose `pik` do not sum to whole numbers
#' the sample size is random, which the approximation cannot represent,
#' so [joint_inclusion_prob()] and [sampling_cov()] stop with an error of
#' class `sondage_error_no_joint`.
#'
#' @section Inequality constraints:
#'
#' `bounds` implements the cube method with inequality constraints of
#' Tripet & \enc{Tillé}{Tille} (2026). During the flight phase, steps
#' are capped so every constraint stays feasible, and a constraint
#' whose slack reaches zero becomes an equality from then on. The
#' inclusion probabilities are respected exactly (`E(s) = pik`),
#' unlike rejective procedures.
#'
#' `B` applies to the realized sample directly (counts or raw sums),
#' so it is \strong{not} divided by `pik`. To bound a Horvitz-Thompson
#' estimator, pass `x / pik` as the constraint column.
#'
#' One application is controlled selection with bounding
#' category counts to the integers adjacent to their expectation.
#' With indicator columns `B` and `S <- colSums(B * pik)`, use `lower = floor(S)`,
#' `upper = ceiling(S)`. Categories may overlap (e.g. row and column
#' margins of a two-way control table, as in NAEP-style designs).
#'
#' Integer-valued bound systems on partitions or two-way margins are
#' satisfied exactly. For structures with no exact integer solution,
#' some three-way controlled rounding problems, or continuous-valued
#' constraints that end the flight phase tight against a boundary,
#' bounds that provably block the landing phase are relaxed one at a
#' time, with a warning of class `sondage_warning_bounds_relaxed` (see
#' [sondage_conditions]), and `E(s) = pik` still holds. In other words,
#' the bounds are guaranteed whenever no relaxation warning is
#' raised.
#'
#' The high-entropy approximation used by [joint_inclusion_prob()] is
#' less accurate under tight bounds, which distort the design away
#' from maximum entropy. Tripet & \enc{Tillé}{Tille} (2026) recommend
#' Monte Carlo estimation of joint inclusion probabilities in that
#' case.
#'
#' @section Spatially balanced sampling (`lpm2` and `scps`):
#'
#' `method = "lpm2"` implements the local pivotal method 2 of
#' \enc{Grafström}{Grafstrom}, \enc{Lundström}{Lundstrom} & Schelin
#' (2012). Repeatedly, a randomly chosen undecided unit and its
#' nearest undecided neighbor in the `spread` space compete in a
#' pivotal step (Deville & \enc{Tillé}{Tille}, 1998) that resolves at
#' least one of them to 0 or 1 while preserving the inclusion
#' probabilities exactly (`E(s) = pik`). Nearby units thereby tend to
#' exclude each other, spreading the sample over the population.
#' Nearest-neighbor distance ties (common on gridded coordinates)
#' are broken uniformly at random.
#'
#' Spreading variables should be on comparable scales, since
#' nearness is plain Euclidean distance in the `spread` columns.
#' Rescale them (e.g. with [scale()]) when they are not. A frame whose
#' coordinate differences span more than about 300 orders of magnitude
#' is refused. `"lpm2"` and
#' `"scps"` use `spread` only, and do not accept `aux`, `strata`, or
#' `bounds`. To exactly balance covariate totals \emph{and} spread
#' spatially, register a method that supports both `aux` and `spread`
#' (for example, a local-cube implementation). Running `"cube"` with
#' coordinates in `aux` balances their totals but does not itself enforce
#' spatial spread.
#'
#' `method = "scps"` implements spatially correlated Poisson sampling
#' with the maximal-weight strategy of \enc{Grafström}{Grafstrom} (2012).
#' At each step, a randomly chosen undecided unit is accepted or rejected
#' using its current conditional probability. Its probability displacement
#' is then distributed to the nearest undecided units, subject to feasibility
#' bounds that keep every working probability in \eqn{[0, 1]}.
#' Equal-distance
#' units share weight as evenly as their bounds allow. Random selection of
#' the step unit avoids dependence on input row order. With `prn`, units
#' are visited in row order instead (see **Sample coordination** below).
#'
#' Both spatial methods deliberately drive joint inclusion probabilities of
#' nearby units toward zero, so the design is \emph{not} high
#' entropy and no joint-probability approximation is provided:
#' [joint_inclusion_prob()] errors for these designs. Variance for
#' well-spread samples is usually estimated with local-neighborhood
#' estimators (e.g. \enc{Grafström}{Grafstrom} & Schelin, 2014), whose
#' neighborhoods [spread_neighbors()] returns.
#'
#' Both methods are \emph{spread-only}: neither exactly balances the totals
#' of `aux`. They are dispatched by `balanced_wor()` because "spatially
#' balanced sampling" is the standard name for well-spread fixed-size
#' designs, and because the same interface accommodates local-cube methods
#' that combine exact balancing with spread. Capability metadata keeps the
#' distinction explicit: both report `supports_aux = FALSE` and
#' `supports_spread = TRUE` through [method_spec()].
#'
#' LPM2 finds nearest neighbors with a k-d tree (Friedman et al., 1977) when `spread` has at most
#' eight columns, so a draw costs about O(N log N) time. Many units at
#' the same distance, as with duplicated points, make the tree visit all of
#' them, and a draw then approaches O(N^2). With more columns
#' a tree prunes too little and LPM2 scans the undecided units instead, at
#' O(N^2 * d) per draw. SCPS gives weight only to the undecided units up
#' to the distance at which its maximal weights sum to one, so each step
#' visits the undecided units in increasing distance through the same
#' k-d tree and stops there. With continuous spreading variables a step
#' then touches a few units more than the number needed to absorb the
#' weight, about (1 - p) / p of them when every unit has inclusion
#' probability p. When many units tie at the cutoff
#' distance, as with a 0/1 spreading variable, all of them receive weight,
#' and a step scans the undecided units instead, with weighted quickselect
#' for the cutoff, at O(N * d). Both routes find the same weights, so a
#' sample drawn with `prn` does not depend on which one a step takes. Both
#' implementations use O(N) workspace and store no distance matrix. Units
#' at the cutoff distance share their weight equally, up to their
#' feasibility bounds, and SCPS sorts that group only when one of its units
#' cannot take an equal share.
#'
#' @section Sample coordination:
#'
#' With `prn`, `method = "scps"` is the list-sequential correlated Poisson
#' scheme of Bondesson & Thorburn (2008) with
#' \enc{Grafström}{Grafstrom}'s maximal weights, coordinated through
#' permanent random numbers as in \enc{Grafström}{Grafstrom} & Matei
#' (2018). Units are visited in row order. Unit \eqn{k} is selected when
#' \eqn{u_k < \pi_k^{(k-1)}}{u_k < pi_k^(k-1)}, its current conditional
#' probability, and its
#' probability displacement goes only to undecided units later in the
#' list. The inclusion probabilities are still `pik` exactly. As with the
#' `"poisson"`, `"sps"` and `"pareto"` methods of [unequal_prob_wor()] and
#' the `"srs"` and `"bernoulli"` methods of [equal_prob_wor()], a small
#' permanent random number makes selection more likely.
#'
#' Drawing two samples with the same `prn` coordinates them positively
#' (large overlap), and drawing the second with `1 - prn` coordinates them
#' negatively (small overlap). The sample depends on the row order, so
#' coordinated draws must use the same ordering of the frame, for example
#' sorted by a permanent unit identifier.
#'
#' Matei, Smith, Smeets & Klingwort (2023) replace the coordinates in
#' `spread` by a measure of response burden, such as an indicator of
#' highly burdened units or the inclusion probabilities, and draw the
#' surveys with `prn` and `1 - prn`. Spreading on the burden measure keeps
#' burdened units out of the same sample, and negative coordination keeps
#' them out of both samples. This adapted SCP sampling is
#' `balanced_wor(pik, spread = burden, method = "scps", prn = u)`.
#'
#' @return An object of class
#'   `c("balanced", "unequal_prob", "wor", "sondage_sample")`.
#'   When `nrep = 1`, `$sample` is an integer vector of selected unit
#'   indices. When `nrep > 1`, `$sample` is a matrix (n x nrep) for
#'   fixed-size designs, or a list of integer vectors when `fixed_size`
#'   is `FALSE` (e.g., stratified with non-integer per-stratum sizes).
#'
#'   A `"cube"` design also has `$balance`, a record of what the algorithm
#'   did, which the sample alone does not show:
#'   \describe{
#'     \item{`aux_used`}{The columns of `aux` the flight phase balanced
#'       on, as indices into `aux`. All columns unless `condition_aux =
#'       TRUE` dropped some. Empty when `aux` is `NULL`.}
#'     \item{`relaxed`}{A logical matrix with one row per balancing
#'       constraint, `"size"` (the sample size, or the stratum sizes with
#'       `strata`) and then the columns in `aux_used` (named by the column
#'       names of `aux`, or `V1`, `V2`, and so on), and one column per
#'       replicate. An entry is `TRUE` when the landing phase moved without
#'       enforcing that constraint, in at least one stratum with `strata`.
#'       A constraint marked `FALSE` holds exactly, up to rounding, over
#'       the units that can be selected: the estimate equals the total of
#'       the units with positive `pik` (positive `hits` in
#'       [balanced_wr()]). A unit at 0 is never selected, so when a
#'       column is nonzero there the frame total is out of reach, and
#'       [sample_balance()], which compares with the frame total, shows
#'       the gap. A constraint marked `TRUE` may still hold, and
#'       [sample_balance()] measures how far it is from its total. Bounds
#'       relaxed during landing are reported by their own warning, not
#'       here.}
#'     \item{`landing_units`}{An integer vector with, for each replicate,
#'       the number of units still undecided when the landing phase
#'       began.}
#'   }
#'
#'   The other components are those of every design. See [sondage_sample].
#'
#' @references
#' Bondesson, L. and Thorburn, D. (2008). A list sequential sampling
#'   method suitable for real-time sampling. \emph{Scandinavian Journal of
#'   Statistics}, 35(3), 466-483.
#'   \doi{10.1111/j.1467-9469.2008.00596.x}
#'
#' Deville, J.-C. and \enc{Tillé}{Tille}, Y. (1998). Unequal probability
#'   sampling without replacement through a splitting method.
#'   \emph{Biometrika}, 85(1), 89-101.
#'
#' Deville, J.-C. and \enc{Tillé}{Tille}, Y. (2004). Efficient balanced sampling: the
#'   cube method. \emph{Biometrika}, 91(4), 893-912.
#'
#' Chauvet, G. and \enc{Tillé}{Tille}, Y. (2006). A fast algorithm for balanced sampling.
#'   \emph{Computational Statistics}, 21(1), 53-62.
#'
#' Chauvet, G. (2009). Stratified balanced sampling. \emph{Survey
#'   Methodology}, 35, 115-119.
#'
#' Friedman, J.H., Bentley, J.L. and Finkel, R.A. (1977). An algorithm for
#'   finding best matches in logarithmic expected time. \emph{ACM
#'   Transactions on Mathematical Software}, 3(3), 209-226.
#'   \doi{10.1145/355744.355745}
#'
#' \enc{Grafström}{Grafstrom}, A., \enc{Lundström}{Lundstrom}, N.L.P.
#'   and Schelin, L. (2012). Spatially balanced sampling through the
#'   pivotal method. \emph{Biometrics}, 68(2), 514-520.
#'   \doi{10.1111/j.1541-0420.2011.01699.x}
#'
#' \enc{Grafström}{Grafstrom}, A. (2012). Spatially correlated Poisson
#'   sampling. \emph{Journal of Statistical Planning and Inference},
#'   142(1), 139-147. \doi{10.1016/j.jspi.2011.07.003}
#'
#' \enc{Grafström}{Grafstrom}, A. and Matei, A. (2018). Coordination of
#'   spatially balanced samples. \emph{Survey Methodology}, 44(2),
#'   215-238.
#'
#' \enc{Grafström}{Grafstrom}, A. and Schelin, L. (2014). How to select
#'   representative samples. \emph{Scandinavian Journal of Statistics},
#'   41(2), 277-290. \doi{10.1111/sjos.12016}
#'
#' Matei, A., Smith, P.A., Smeets, M.J.E. and Klingwort, J. (2023).
#'   Targetted double control of burden in multiple surveys.
#'   \emph{Survey Methodology}, 49(2), 363-384.
#'
#' Tripet, A. and \enc{Tillé}{Tille}, Y. (2026). Balanced sampling with
#'   inequalities: application to category bounding, matrix rounding,
#'   and spread sampling. \emph{Journal of the American Statistical
#'   Association}, 121(553), 796-806.
#'   \doi{10.1080/01621459.2025.2550667}
#'
#' @seealso [unequal_prob_wor()] for unbalanced designs, [balanced_wr()]
#'   for balanced sampling with replacement, [inclusion_prob()] to compute
#'   inclusion probabilities from size measures.
#'
#' @examples
#' # Unequal probability balanced sample
#' pik <- c(0.3, 0.6, 0.2, 0.4, 0.5)
#' x <- matrix(c(10, 20, 15, 25, 30))
#' set.seed(1)
#' s <- balanced_wor(pik, aux = x)
#' s$sample
#'
#' # Check balancing: HT estimate of aux totals vs population totals
#' colSums(x[s$sample, , drop = FALSE] / pik[s$sample]) - colSums(x)
#'
#' # Stratified balanced sample
#' N <- 20
#' pik <- rep(0.4, N)
#' x <- matrix(as.double(1:N), ncol = 1)
#' strata <- rep(1:4, each = 5)
#' set.seed(1)
#' s <- balanced_wor(pik, aux = x, strata = strata)
#' s$sample
#'
#' # Controlled selection: bound category counts to the integers
#' # adjacent to their expectation (floor/ceil)
#' pik <- rep(0.5, 12)  # n = 6
#' groups <- rep(c("a", "b", "c"), each = 4)
#' B <- sapply(unique(groups), function(g) as.double(groups == g))
#' S <- colSums(B * pik)  # 2, 2, 2 per category
#' set.seed(1)
#' s <- balanced_wor(
#'   pik,
#'   bounds = list(B = B, lower = floor(S), upper = ceiling(S))
#' )
#' table(groups[s$sample])  # exactly 2 per category
#'
#' # Spatially balanced (well-spread) sample: local pivotal method 2
#' N <- 100
#' coords <- cbind(runif(N), runif(N))
#' pik <- rep(0.1, N)
#' set.seed(1)
#' s <- balanced_wor(pik, spread = coords, method = "lpm2")
#' s$sample
#'
#' # Spatially correlated Poisson sampling uses the same spread contract
#' set.seed(1)
#' s_scps <- balanced_wor(pik, spread = coords, method = "scps")
#' s_scps$sample
#'
#' # Two surveys negatively coordinated with permanent random numbers,
#' # spread on an indicator of highly burdened units (adapted SCP sampling)
#' burdened <- as.double(seq_len(N) %in% c(4, 12, 21, 22, 32, 44))
#' pik1 <- inclusion_prob(runif(N, 1, 5), 10)
#' pik2 <- inclusion_prob(runif(N, 1, 5), 6)
#' u <- runif(N)
#' s1 <- balanced_wor(pik1, spread = burdened, method = "scps", prn = u)
#' s2 <- balanced_wor(pik2, spread = burdened, method = "scps", prn = 1 - u)
#' intersect(s1$sample, s2$sample)
#'
#' @export
balanced_wor <- function(
  pik,
  aux = NULL,
  strata = NULL,
  spread = NULL,
  bounds = NULL,
  method = c("cube", "lpm2", "scps"),
  nrep = 1L,
  prn = NULL,
  ...
) {
  .stop_if_n_arg(sys.call(), "balanced_wor", "sum(pik)")
  if (.is_method_name(method) && is_registered_method(method)) {
    if (!is.null(bounds)) {
      .abort(
        "registered balanced methods do not support 'bounds'",
        call. = FALSE
      )
    }
    return(
      .dispatch_registered_balanced(
        pik,
        aux,
        strata,
        spread,
        method,
        nrep,
        prn,
        list(...)
      )
    )
  }
  method <- .match_choice(method, c("cube", "lpm2", "scps"), "method")
  if (...length()) {
    allowed_dots <- switch(
      method,
      cube = c("eps", "condition_aux", "qr_tol"),
      lpm2 = ,
      scps = "eps"
    )
    .check_dots(...length(), ...names(), allowed = allowed_dots)
  }
  nrep <- .check_nrep_prn(
    nrep,
    prn,
    method,
    supports_prn = .method_supports_prn(method, "balanced"),
    supported = "scps"
  )

  if (method %in% c("lpm2", "scps")) {
    if (!is.null(aux)) {
      .abort(
        sprintf(
          "method '%s' does not use auxiliary balancing variables; ",
          method
        ),
        "use method = \"cube\" to balance on 'aux'",
        call. = FALSE
      )
    }
    if (!is.null(strata)) {
      .abort(
        sprintf("method '%s' does not support 'strata'", method),
        call. = FALSE
      )
    }
    if (!is.null(bounds)) {
      .abort(
        "'bounds' is only supported by the built-in \"cube\" method",
        call. = FALSE
      )
    }
    if (is.null(spread)) {
      .abort(
        sprintf("method '%s' requires 'spread' ", method),
        "(a matrix of spatial coordinates or other spreading variables)",
        call. = FALSE
      )
    }
    .check_pik(pik)
    n <- .check_whole_sum(pik, "pik")
    return(.spatial_wor(pik, n, spread, method, nrep = nrep, prn = prn, ...))
  }

  if (!is.null(spread)) {
    .abort(
      "method 'cube' does not support spatial spreading; ",
      "use method = \"lpm2\", method = \"scps\", or a method registered with ",
      "supports_spread = TRUE",
      call. = FALSE
    )
  }
  if (!is.null(bounds) && !is.null(strata)) {
    .abort(
      "'bounds' cannot be combined with 'strata'; ",
      "express within-stratum size constraints through 'bounds' ",
      "(with lower = upper) instead",
      call. = FALSE
    )
  }

  .check_pik(pik)
  n <- .check_whole_sum(pik, "pik")

  if (nrep == 1L) {
    .cube_sample(pik, n, aux = aux, strata = strata, bounds = bounds, ...)
  } else {
    .batch_balanced_wor(pik, n, aux, strata, bounds, nrep, ...)
  }
}

#' Draw a spatial fixed-size WOR sample and wrap the design object.
#'
#' @noRd
.spatial_draw_fns <- list(
  lpm2 = list(
    single = function(pik, spread, eps) {
      .Call(C_lpm2, pik, spread, eps)
    },
    batch = function(pik, spread, eps, nrep, n) {
      .Call(C_lpm2_batch, pik, spread, eps, nrep, n)
    }
  ),
  scps = list(
    single = function(pik, spread, eps, prn = NULL) {
      .Call(C_scps, pik, spread, eps, prn)
    },
    batch = function(pik, spread, eps, nrep, n) {
      .Call(C_scps_batch, pik, spread, eps, nrep, n)
    }
  )
)

#' @noRd
.spatial_wor <- function(
  pik,
  n,
  spread,
  method,
  nrep = 1L,
  prn = NULL,
  eps = 1e-10,
  ...
) {
  N <- length(pik)
  eps <- .check_walk_eps(eps)
  .check_cube_eps_classification(pik, eps)
  spread <- .check_cube_aux(spread, N, what = "spread")
  if (ncol(spread) == 0L) {
    .abort("'spread' must have at least one column", call. = FALSE)
  }
  spread <- .scale_spread(spread)
  attr(spread, "exp2") <- NULL
  draw <- .spatial_draw_fns[[method]][[
    if (nrep == 1L) "single" else "batch"
  ]]
  draw_args <- list(as.double(pik), spread, as.double(eps))
  if (nrep > 1L) {
    draw_args$nrep <- as.integer(nrep)
    draw_args$n <- n
  }
  # prn reaches only methods whose spec allows it (checked upstream), and
  # never a batch draw (prn with nrep > 1 is rejected upstream).
  if (!is.null(prn)) {
    .check_prn(prn, N)
    draw_args$prn <- as.double(prn)
  }
  sample_data <- do.call(draw, draw_args)
  # A large eps can move the size; a batch reports its first wrong one
  bad <- attr(sample_data, "bad_size", exact = TRUE)
  attr(sample_data, "bad_size") <- NULL
  if (is.null(bad) && !is.matrix(sample_data) && length(sample_data) != n) {
    bad <- c(NA_integer_, length(sample_data))
  }
  if (!is.null(bad)) {
    .abort(
      sprintf(
        paste0(
          "the %s draw%s gave %d units, expected %d. The boundary ",
          "tolerance eps = %.2g sets a value within eps of 0 or 1 to that ",
          "number, which moves the size by up to eps per unit. Use a ",
          "smaller eps (default 1e-10)."
        ),
        method,
        if (is.na(bad[1L])) "" else sprintf(" of replicate %d", bad[1L]),
        bad[2L],
        n,
        eps
      ),
      class = "sondage_error_invalid_sample",
      data = list(
        method = method,
        replicate = bad[1L],
        expected = n,
        realized = bad[2L]
      ),
      call. = FALSE
    )
  }

  .new_wor_sample(
    sample = sample_data,
    pik = pik,
    n = n,
    N = N,
    method = method,
    fixed_size = TRUE,
    prob_class = "unequal_prob",
    extra_class = "balanced"
  )
}

#' @noRd
.cube_sample <- function(
  pik,
  n,
  aux = NULL,
  strata = NULL,
  bounds = NULL,
  eps = 1e-10,
  ...
) {
  N <- length(pik)
  dots <- list(...)
  options <- .check_cube_options(
    pik,
    eps,
    dots[["condition_aux"]],
    dots[["qr_tol"]]
  )
  eps <- options$eps
  condition_aux <- options$condition_aux
  qr_tol <- options$qr_tol

  strata_fixed <- TRUE
  whole <- TRUE
  if (is.null(strata)) {
    X <- .build_cube_aux(
      pik,
      aux,
      N,
      prepend_pik = TRUE,
      condition_aux = condition_aux,
      qr_tol = qr_tol
    )
    ineq <- .check_cube_bounds(bounds, pik, N)
    idx <- .Call(
      C_cube,
      as.double(pik),
      X,
      ineq$B,
      ineq$r,
      as.double(eps)
    )
    idx <- .warn_relaxed_bounds(idx)
  } else {
    strata_int <- .check_strata(strata, N)
    whole <- .check_stratum_sizes(pik, strata)
    strata_fixed <- all(whole)
    X <- .build_cube_aux(
      pik,
      aux,
      N,
      prepend_pik = FALSE,
      condition_aux = condition_aux,
      qr_tol = qr_tol,
      strata = strata_int
    )
    idx <- .Call(
      C_cube_stratified,
      as.double(pik),
      X,
      strata_int,
      as.double(eps)
    )
  }
  .check_cube_takes(
    idx,
    pik,
    if (!is.null(strata)) strata_int,
    if (!is.null(strata)) .strata_labels(strata),
    whole,
    eps,
    wr = FALSE,
    n = n
  )
  drawn <- .cube_balance(idx, X)

  out <- .new_wor_sample(
    sample = drawn$sample,
    pik = pik,
    n = if (strata_fixed) n else sum(pik),
    N = N,
    method = "cube",
    fixed_size = strata_fixed,
    prob_class = "unequal_prob",
    extra_class = "balanced"
  )
  if (!is.null(bounds)) {
    out$bounds <- bounds
  }
  out$balance <- drawn$balance
  out
}

#' Realized takes of a built-in cube draw
#'
#' The walk sets a value within `eps` of a whole number to that number,
#' which moves every balancing total by up to `eps` per unit, the size
#' included. Under the bound of `.check_walk_eps()` the drift is far
#' below one unit on ordinary frames, but it adds up over N, so every
#' replicate is checked before the design object is built, and `$sample`
#' and `$hits` always agree with the declared size.
#'
#' A stratum whose sum is whole must get exactly that take, whatever the
#' other strata are, and a stratum whose sum is not whole must get its
#' floor or its ceiling. The latter is a property of the stratified cube,
#' which keeps each stratum's size constraint through the flight: over
#' 24,120 draws of 600 designs (up to 12 strata and 10 auxiliary columns,
#' WOR and WR) no fractional stratum got another take. The total is
#' checked when every stratum is whole.
#'
#' No N x nrep table is formed for a WOR draw, which made a sparse batch
#' dense: the sizes come from `length()`, `lengths()` or `nrow()`, and
#' the stratum takes from the codes of the drawn units.
#'
#' @param drawn The C result before `.cube_balance()`: unit indices for
#'   WOR (a vector, an n x nrep matrix or a list of vectors), hit counts
#'   for WR (a vector or an N x nrep matrix). A WOR batch reports a
#'   replicate of the wrong size in attribute `bad_size`, since it cannot
#'   fill its column.
#' @param chance `pik` or `hits`.
#' @param strata_int Dense stratum codes, or `NULL`.
#' @param labels The caller's stratum labels in code order.
#' @param whole `TRUE` without strata, else the per-stratum result of
#'   `.check_stratum_sizes()`.
#' @param n The whole-pool size returned by input validation.
#' @noRd
.check_cube_takes <- function(
  drawn,
  chance,
  strata_int,
  labels,
  whole,
  eps,
  wr,
  n
) {
  noun <- if (wr) "hits" else "units"
  fail <- function(replicate, detail, data) {
    .abort(
      sprintf(
        paste0(
          "the cube draw%s gave %s. The boundary tolerance eps = %.2g sets ",
          "a value within eps of a whole number to that number, which ",
          "moves the balancing totals, the size included. Use a smaller ",
          "eps (default 1e-10)."
        ),
        if (is.na(replicate)) "" else sprintf(" of replicate %d", replicate),
        detail,
        eps
      ),
      class = "sondage_error_invalid_sample",
      data = c(list(method = "cube", replicate = replicate), data),
      call. = FALSE
    )
  }
  bad <- attr(drawn, "bad_size", exact = TRUE)
  if (!is.null(bad)) {
    fail(
      bad[1L],
      sprintf("%d %s, expected %d", bad[2L], noun, n),
      list(expected = n, realized = bad[2L])
    )
  }
  one <- !is.list(drawn) && !is.matrix(drawn)
  nrep <- if (is.list(drawn)) {
    length(drawn)
  } else if (one) {
    1L
  } else {
    ncol(drawn)
  }

  if (wr) {
    counts <- matrix(drawn, ncol = nrep)
    totals <- colSums(counts)
  } else {
    totals <- if (is.list(drawn)) {
      lengths(drawn)
    } else if (one) {
      length(drawn)
    } else {
      rep.int(nrow(drawn), nrep)
    }
  }

  if (all(whole)) {
    off <- which(totals != n)
    if (length(off)) {
      j <- off[1L]
      fail(
        if (one) NA_integer_ else j,
        sprintf("%d %s, expected %d", totals[j], noun, n),
        list(expected = n, realized = as.integer(totals[j]))
      )
    }
  }
  if (is.null(strata_int)) {
    return(invisible(drawn))
  }
  H <- length(labels)
  sums <- .stratum_sums(chance, strata_int, H)
  lo <- ifelse(whole, round(sums), floor(sums))
  hi <- ifelse(whole, round(sums), ceiling(sums))
  # Takes of the replicates `first`, `first + 1`, ..., one column each
  check <- function(per, first) {
    wrong <- per < lo | per > hi
    cols <- which(colSums(wrong) > 0L)
    if (!length(cols)) {
      return(invisible(NULL))
    }
    j <- cols[1L]
    miss <- which(wrong[, j])
    shown <- utils::head(miss, 5L)
    allowed <- ifelse(
      lo == hi,
      sprintf("%d", as.integer(lo)),
      sprintf("%d or %d", as.integer(lo), as.integer(hi))
    )
    fail(
      if (one) NA_integer_ else first + j - 1L,
      sprintf(
        "the wrong number of %s in %d strata (%s%s)",
        noun,
        length(miss),
        paste(
          sprintf(
            "stratum %s: %d, expected %s",
            labels[shown],
            as.integer(per[shown, j]),
            allowed[shown]
          ),
          collapse = "; "
        ),
        if (length(miss) > 5L) {
          sprintf("; and %d more", length(miss) - 5L)
        } else {
          ""
        }
      ),
      list(
        strata = labels[miss],
        expected = as.integer(lo[miss]),
        expected_max = as.integer(hi[miss]),
        realized = as.integer(per[miss, j])
      )
    )
  }
  if (wr) {
    check(rowsum(counts, strata_int, reorder = TRUE), 1L)
    return(invisible(drawn))
  }
  # Tabulated by blocks, since one table for all replicates can overflow
  block <- max(1L, .take_block %/% H)
  for (a in seq.int(1L, nrep, by = block)) {
    b <- min(nrep, a + block - 1L)
    units <- if (is.list(drawn)) {
      unlist(drawn[a:b], use.names = FALSE)
    } else if (one) {
      drawn
    } else {
      drawn[, a:b]
    }
    reps <- rep.int(seq_len(b - a + 1L), totals[a:b])
    per <- matrix(
      tabulate(strata_int[units] + H * (reps - 1L), nbins = H * (b - a + 1L)),
      nrow = H
    )
    check(per, a)
  }
  invisible(drawn)
}

#' Cells of the stratum-by-replicate table `.check_cube_takes()` holds
#' at a time (16 MB of integers)
#'
#' @noRd
.take_block <- 4194304L

#' Largest boundary tolerance of the balanced walks
#'
#' The cube, `lpm2` and `scps` set a working value within `eps` of 0 or 1
#' to that value. The step before it is a martingale move and the snap is
#' not, so each snap moves the unit's inclusion probability or expected
#' hit by up to `eps`. The bound keeps that below 1e-6 per unit.
#'
#' @noRd
.walk_eps_max <- 1e-6

#' @noRd
.check_walk_eps <- function(eps) {
  eps <- .check_eps(eps)
  if (eps > .walk_eps_max) {
    .abort(
      sprintf(
        paste0(
          "'eps' must be at most %g for a balanced draw, got %.3g. The walk ",
          "sets a value within eps of 0 or 1 to that value, which moves a ",
          "unit's inclusion probability or expected hit by up to eps. The ",
          "default is 1e-10."
        ),
        .walk_eps_max,
        eps
      ),
      call. = FALSE
    )
  }
  eps
}

#' Reject pik values that the flight-phase tolerance would reclassify.
#'
#' `eps` is the cube flight-phase boundary tolerance: it decides when an
#' updated *working* probability has numerically reached 0 or 1. It must
#' not reinterpret the *input* design. A supplied pik inside (0, eps] or
#' [1 - eps, 1) would be treated as already resolved, silently changing
#' the design and breaking the fixed-size contract, so it is rejected.
#'
#' @noRd
.check_cube_eps_classification <- function(pik, eps, what = "pik") {
  bad <- (pik > 0 & pik <= eps) | (pik >= 1 - eps & pik < 1)
  if (any(bad) && what == "hits") {
    # balanced_wr() passes the fractional parts of the expected hits
    .abort(
      sprintf(
        paste0(
          "%d value(s) of 'hits' have a fractional part within eps = %.2g ",
          "of 0 or 1 without being a whole number. 'eps' is the boundary ",
          "tolerance of the walk, not a rounding rule. Round those values ",
          "yourself or use a smaller eps."
        ),
        sum(bad),
        eps
      ),
      class = "sondage_error_invalid_hits",
      call. = FALSE
    )
  }
  if (any(bad)) {
    .abort(
      sprintf(
        paste0(
          "%d 'pik' value(s) lie within eps = %.2g of 0 or 1 without being ",
          "exactly 0 or exactly 1. 'eps' is the flight-phase boundary ",
          "tolerance, not a trimming rule: units are excluded or selected ",
          "with certainty only when pik is exactly 0 or exactly 1. ",
          "Round those values yourself or use a smaller eps."
        ),
        sum(bad),
        eps
      ),
      class = "sondage_error_invalid_pik",
      call. = FALSE
    )
  }
  invisible(TRUE)
}

#' Validate options shared by single and batch cube draws.
#'
#' @noRd
.check_cube_options <- function(
  pik,
  eps = NULL,
  condition_aux = NULL,
  qr_tol = NULL,
  what = "pik"
) {
  if (is.null(eps)) {
    eps <- 1e-10
  }
  eps <- .check_walk_eps(eps)
  .check_cube_eps_classification(pik, eps, what = what)
  condition_aux <- if (is.null(condition_aux)) {
    FALSE
  } else {
    .check_flag(condition_aux, "condition_aux")
  }
  if (is.null(qr_tol)) {
    qr_tol <- sqrt(.Machine$double.eps)
  } else {
    qr_tol <- .check_number(qr_tol, "qr_tol")
    if (qr_tol < 0) {
      .abort("'qr_tol' must be non-negative", call. = FALSE)
    }
  }
  list(eps = eps, condition_aux = condition_aux, qr_tol = qr_tol)
}

#' Build the balancing matrix for the cube C code.
#'
#' For non-stratified: prepends pik as column 1 (sample size constraint).
#' For stratified: the C code auto-adds within-stratum size constraints,
#' so pik is not prepended; returns a 0-column matrix when aux is NULL.
#'
#' @noRd
.build_cube_aux <- function(
  pik,
  aux,
  N,
  prepend_pik,
  condition_aux = FALSE,
  qr_tol = sqrt(.Machine$double.eps),
  strata = NULL,
  active = NULL,
  ref = "pik"
) {
  pik_d <- as.double(pik)
  # "aux_used" and "aux_labels" feed $balance; the C code ignores them
  labeled <- function(X, used, labels) {
    structure(X, aux_used = as.integer(used), aux_labels = labels)
  }

  if (is.null(aux)) {
    X <- if (prepend_pik) {
      matrix(pik_d, ncol = 1)
    } else {
      matrix(0, nrow = N, ncol = 0)
    }
    return(labeled(X, integer(0), character(0)))
  }

  aux <- .check_cube_aux(aux, N, ref = ref)
  labels <- colnames(aux)
  if (is.null(labels)) {
    labels <- paste0("V", seq_len(ncol(aux)))
  }
  used <- seq_len(ncol(aux))
  aux <- .scale_cube_aux(aux, pik_d, active)

  if (isTRUE(condition_aux) && ncol(aux) > 0L) {
    aux <- .condition_cube_aux(
      aux,
      pik_d,
      qr_tol = qr_tol,
      strata = strata,
      active = active
    )
    used <- attr(aux, "kept", exact = TRUE)
    attr(aux, "kept") <- NULL
  }

  X <- if (prepend_pik) {
    cbind(pik_d, aux, deparse.level = 0)
  } else {
    aux
  }
  labeled(unname(X), used, labels)
}

#' Bring spreading variables to a scale on which distances can be squared
#'
#' Distances on `spread` are squared Euclidean distances, summed in C. One
#' power of 2 for all columns keeps the metric and scales every squared
#' distance exactly, so neighbors and ties are unchanged.
#'
#' A `spread` whose nonzero absolute values all lie in `[2^-200, 2^200]`
#' is returned as given. Otherwise a column that is constant on the rows
#' read is set to 0, and the exponent `e` is chosen so that the smallest
#' gap between two values of a column scales to at least 2^-500 and the
#' largest span of a column to at most `2^500 / sqrt(d)`, with `d` the
#' number of varying columns. `e = 0` is kept when it fits. The frame is
#' refused when no exponent fits. A column whose values remain above 2^501
#' is shifted by its minimum, which is exact there.
#'
#' The result is `spread * 2^-e`, up to those shifts, with `e` in attribute
#' `"exp2"`, so a distance on the result times `2^e` is the distance on
#' `spread`.
#'
#' @param rows The rows the caller reads, or `NULL` for all. A unit
#'   outside them may leave the range.
#' @noRd
.scale_spread <- function(spread, rows = NULL) {
  read <- if (is.null(rows)) spread else spread[rows, , drop = FALSE]
  a <- abs(read)
  m <- max(a)
  e <- 0
  if (
    !(m > 0 && is.finite(m)) ||
      (m <= 2^200 && min(a[a > 0]) >= 2^-200)
  ) {
    attr(spread, "exp2") <- e
    return(spread)
  }

  lo <- apply(read, 2L, min)
  hi <- apply(read, 2L, max)
  vary <- hi > lo
  spread[, !vary] <- 0
  if (!any(vary)) {
    attr(spread, "exp2") <- e
    return(spread)
  }

  # log2 of a difference b - a >= 0 that may itself overflow
  log2_diff <- function(a, b) {
    if (max(abs(a), abs(b)) < 2^1000) log2(b - a) else log2(b / 2 - a / 2) + 1
  }
  l_span <- -Inf
  l_gap <- Inf
  for (j in which(vary)) {
    v <- sort(unique(read[, j]))
    l_span <- max(l_span, log2_diff(v[1L], v[length(v)]))
    g <- if (max(abs(v)) < 2^1000) diff(v) else diff(v / 2) * 2
    l_gap <- min(l_gap, log2_diff(0, min(g)))
  }
  e_lo <- ceiling(l_span - 500 + log2(sum(vary)) / 2)
  e_hi <- floor(l_gap + 500)
  if (e_lo > e_hi) {
    .abort(
      sprintf(
        paste0(
          "distances on 'spread' cannot be computed on one scale: the ",
          "smallest difference between two values of a column is near ",
          "2^%.0f and the largest near 2^%.0f, more than 2^1000 apart"
        ),
        l_gap,
        l_span
      ),
      call. = FALSE
    )
  }
  e <- if (e_lo <= 0 && e_hi >= 0) {
    0
  } else {
    min(max(floor(log2(m)), e_lo), e_hi)
  }
  if (e != 0) {
    spread <- .pow2(spread, -e)
  }
  for (j in which(vary)) {
    if (log2(max(abs(lo[[j]]), abs(hi[[j]]))) - e > 501) {
      shifted <- spread[, j] - .pow2(lo[[j]], -e)
      kept <- if (is.null(rows)) shifted else shifted[rows]
      if (length(unique(kept)) == length(unique(read[, j]))) {
        spread[, j] <- shifted
      }
    }
  }
  attr(spread, "exp2") <- e
  spread
}

#' `x * 2^e`, with the power applied in two halves
#'
#' `2^e` alone overflows or underflows for `e` beyond the exponent range
#' of a double (about -1074 to 1023), although `x * 2^e` may be in range.
#' Each half is a representable power of 2 for any `|e|` up to about 2046,
#' and multiplying by a power of 2 is exact unless the result leaves the
#' normal range.
#'
#' @noRd
.pow2 <- function(x, e) {
  h <- e %/% 2
  x * 2^h * 2^(e - h)
}

#' Bring each balancing column to a unit scale by a power of 2
#'
#' The cube works on `A = aux / pik` and treats a pivot below an absolute
#' tolerance (1e-12) as zero, so a column on a very small scale would be
#' taken as satisfied. A balancing equation is
#' unchanged when its column is multiplied by a constant, and a power of 2
#' scales `aux / pik` exactly, so the draw keeps the same constraints.
#' Only a column whose largest `|aux / pik|` over the units the walk moves
#' lies outside `[2^-20, 2^20]` is rescaled, to bring it into `[1, 2)`.
#'
#' The scale is taken over the moving units only (`active`, by default
#' `0 < pik < 1`), whose entries the walk reads. The
#' largest ratio is formed on the log scale, so a subnormal `pik` cannot
#' overflow it. An entry of a unit the walk does not move that the factor
#' takes out of range is set to 0. The walk and the conditioning never
#' read it.
#'
#' @noRd
.scale_cube_aux <- function(aux, pik, active = NULL) {
  if (is.null(active)) {
    active <- pik > 0 & pik < 1
  }
  if (!any(active)) {
    return(aux)
  }
  pa <- pik[active]
  for (j in seq_len(ncol(aux))) {
    a <- aux[active, j]
    nz <- a != 0
    if (!any(nz)) {
      next
    }
    l <- max(log2(abs(a[nz])) - log2(pa[nz]))
    if (is.finite(l) && (l < -20 || l > 20)) {
      # 2^l * 2^-e lies in [1, 2); .pow2() applies the factor in two
      # halves so that neither overflows when e is near the exponent limits
      e <- floor(l)
      aux[, j] <- .pow2(aux[, j], -e)
      aux[!active & !is.finite(aux[, j]), j] <- 0
    }
  }
  aux
}

#' Build the $balance element of a cube design and strip the C attributes.
#'
#' `sample_data` is the result of a cube entry point: an index vector or an
#' n x nrep matrix carrying "landing_units" and "landing_relaxed", or a
#' list of index vectors carrying them one replicate each. `X` is the
#' matrix from `.build_cube_aux()`. Returns list(sample, balance).
#'
#' @noRd
.cube_balance <- function(sample_data, X) {
  used <- attr(X, "aux_used", exact = TRUE)
  labels <- attr(X, "aux_labels", exact = TRUE)
  parts <- if (is.list(sample_data)) sample_data else list(sample_data)
  units <- unlist(lapply(parts, attr, "landing_units", exact = TRUE))
  flags <- do.call(cbind, lapply(parts, attr, "landing_relaxed", exact = TRUE))
  strip <- function(x) {
    attr(x, "landing_units") <- NULL
    attr(x, "landing_relaxed") <- NULL
    x
  }
  sample_data <- if (is.list(sample_data)) {
    lapply(sample_data, strip)
  } else {
    strip(sample_data)
  }
  relaxed <- matrix(
    flags != 0L,
    nrow = nrow(flags),
    dimnames = list(c("size", labels[used]), NULL)
  )
  list(
    sample = sample_data,
    balance = list(
      aux_used = used,
      relaxed = relaxed,
      landing_units = as.integer(units)
    )
  )
}

#' Validate an auxiliary design matrix (balancing or spreading).
#'
#' Coerces to a double matrix and checks dimensions and finiteness.
#' Shared by the built-in cube path and registered balanced methods;
#' `what` names the argument in error messages ("aux" or "spread"), and
#' `ref` the vector whose length is N ("pik", or "hits" for balanced_wr()).
#'
#' @noRd
.check_cube_aux <- function(aux, N, what = "aux", ref = "pik") {
  if (!is.matrix(aux)) {
    aux <- as.matrix(aux)
  }
  if (!is.numeric(aux)) {
    .abort(
      sprintf("'%s' must be a numeric vector or matrix", what),
      call. = FALSE
    )
  }
  if (anyNA(aux) || any(!is.finite(aux))) {
    .abort(
      sprintf("%s must not contain NA, NaN, or Inf values", what),
      call. = FALSE
    )
  }
  if (nrow(aux) != N) {
    .abort(
      sprintf(
        "nrow(%s) = %d does not match length(%s) = %d",
        what,
        nrow(aux),
        ref,
        N
      ),
      call. = FALSE
    )
  }
  storage.mode(aux) <- "double"
  aux
}

#' Validate inequality bounds and convert to the one-sided form B's <= r
#' used by the C code (Tripet & Tillé 2026).
#'
#' Each two-sided constraint `lower_j <= t(B[, j]) s <= upper_j` becomes
#' up to two one-sided rows: `(+B[, j], upper_j)` and `(-B[, j], -lower_j)`,
#' skipping infinite sides. Always returns a valid (possibly 0-column)
#' system so the C call site does not need to branch.
#'
#' @return `list(B = N x q' double matrix, r = double vector length q')`.
#' @noRd
.check_cube_bounds <- function(bounds, pik, N) {
  if (is.null(bounds)) {
    return(list(B = matrix(numeric(0), nrow = N, ncol = 0), r = double(0)))
  }
  if (!is.list(bounds)) {
    .abort(
      "'bounds' must be a list with elements 'B', 'lower', and 'upper'",
      call. = FALSE
    )
  }
  required <- c("B", "lower", "upper")
  missing_el <- setdiff(required, names(bounds))
  if (length(missing_el) > 0L) {
    .abort(
      "'bounds' is missing element(s): ",
      paste(missing_el, collapse = ", "),
      call. = FALSE
    )
  }
  extra <- setdiff(names(bounds), required)
  if (length(extra) > 0L) {
    .abort(
      "unknown element(s) in 'bounds': ",
      paste(extra, collapse = ", "),
      call. = FALSE
    )
  }

  B <- .check_cube_aux(bounds$B, N, what = "bounds$B")
  q <- ncol(B)
  if (q == 0L) {
    .abort("'bounds$B' must have at least one column", call. = FALSE)
  }

  lower <- bounds$lower
  upper <- bounds$upper
  for (side in c("lower", "upper")) {
    v <- if (side == "lower") lower else upper
    if (!is.numeric(v) || !is.null(dim(v)) || length(v) != q) {
      .abort(
        sprintf(
          "'bounds$%s' must be a numeric vector of length ncol(bounds$B) = %d",
          side,
          q
        ),
        call. = FALSE
      )
    }
    if (anyNA(v)) {
      .abort(
        sprintf("there are missing values in 'bounds$%s'", side),
        call. = FALSE
      )
    }
  }
  if (any(lower > upper)) {
    .abort("'bounds$lower' must be <= 'bounds$upper'", call. = FALSE)
  }
  no_side <- !is.finite(lower) & !is.finite(upper)
  if (any(no_side)) {
    .abort(
      "constraint(s) ",
      paste(which(no_side), collapse = ", "),
      " in 'bounds' have no finite bound",
      call. = FALSE
    )
  }

  # Feasibility: the walk starts at pik and must start inside the polytope
  v <- as.numeric(crossprod(B, as.double(pik)))
  infeasible <- (is.finite(upper) & v > upper + 1e-8 * (1 + abs(upper))) |
    (is.finite(lower) & v < lower - 1e-8 * (1 + abs(lower)))
  if (any(infeasible)) {
    .abort(
      "initial inclusion probabilities violate 'bounds' for constraint(s) ",
      paste(which(infeasible), collapse = ", "),
      "; 'lower <= colSums(B * pik) <= upper' is required",
      call. = FALSE
    )
  }

  up <- which(is.finite(upper))
  lo <- which(is.finite(lower))
  list(
    B = cbind(B[, up, drop = FALSE], -B[, lo, drop = FALSE]),
    r = as.double(c(upper[up], -lower[lo]))
  )
}

#' Warn when the C code had to relax bounds during landing, and strip
#' the signaling attributes from the result.
#' @noRd
.warn_relaxed_bounds <- function(x, nrep = 1L) {
  relaxed <- attr(x, "relaxed", exact = TRUE)
  if (!is.null(relaxed)) {
    .warn(
      relaxed,
      " bound(s) could not be met exactly and were relaxed during landing",
      class = "sondage_warning_bounds_relaxed",
      data = list(relaxed = relaxed),
      call. = FALSE
    )
    attr(x, "relaxed") <- NULL
  }
  relaxed_reps <- attr(x, "relaxed_reps", exact = TRUE)
  if (!is.null(relaxed_reps)) {
    .warn(
      "bounds were relaxed during landing in ",
      relaxed_reps,
      " of ",
      nrep,
      " replicate(s)",
      class = "sondage_warning_bounds_relaxed",
      data = list(replicates = relaxed_reps, nrep = nrep),
      call. = FALSE
    )
    attr(x, "relaxed_reps") <- NULL
  }
  x
}

#' Condition auxiliary matrix for numerical stability in cube updates.
#'
#' The cube balances `aux / pik`, with `pik / pik = 1` as the size
#' constraint, or the stratum indicators with `strata`. Subtracting `c * pik`
#' from a raw column, within one stratum, subtracts `c` from its `aux / pik`
#' there, a multiple of a size constraint, so the balancing equations are
#' unchanged. The columns are centered that way, within each stratum when
#' `strata` is given, so a column constant within strata in `aux / pik`
#' (such as a region dummy under equal `pik`) is recognized as redundant.
#' They are then scaled and pruned of dependent columns in
#' `aux / pik` space on the units the flight moves (`0 < pik < 1`). The
#' kept columns stay in their original order, which the landing phase
#' relaxes from last to first. A column is dropped as constant when its
#' spread is at most `qr_tol` times its size in that space, so the result
#' does not depend on the scale of a column.
#'
#' Centering the raw columns instead added `-mu / pik` to each constraint,
#' which is outside the size constraint when `pik` varies, and dropped a
#' constant raw column that is not constant after division by `pik`.
#'
#' @param aux Numeric matrix (N x p).
#' @param pik Numeric vector of inclusion probabilities (length N).
#' @param qr_tol Tolerance for QR rank detection.
#' @param strata Dense integer stratum labels, or `NULL`.
#' @return Conditioned matrix, possibly with fewer columns.
#' @noRd
.condition_cube_aux <- function(
  aux,
  pik,
  qr_tol = sqrt(.Machine$double.eps),
  strata = NULL,
  active = NULL
) {
  N <- nrow(aux)
  # The kept columns are returned as the attribute "kept", their indices
  # in `aux`, for the $balance element of the design.
  keep <- function(x, kept) structure(x, kept = as.integer(kept))
  if (N == 0L || ncol(aux) == 0L) {
    return(keep(aux, seq_len(ncol(aux))))
  }
  # The units the flight moves: 0 < pik < 1, or a fractional expected hit
  if (is.null(active)) {
    active <- pik > 0 & pik < 1
  }
  if (!any(active)) {
    return(keep(matrix(0, nrow = N, ncol = 0), integer(0)))
  }

  # The constant comes from the units the flight moves, so a column that
  # is constant there has no spread left after centering.
  flight <- function(x) x[active, , drop = FALSE] / pik[active]
  w <- pik[active] / sum(pik[active])
  rms <- sqrt(colSums(w * flight(aux)^2))
  if (is.null(strata)) {
    aux_c <- aux -
      outer(
        pik,
        colSums(aux[active, , drop = FALSE]) /
          sum(pik[active])
      )
  } else {
    # One multiple of pik per stratum, from its moving units. A stratum
    # with none keeps its values, which the flight never reads.
    g <- factor(strata)
    num <- rowsum(aux[active, , drop = FALSE], g[active])
    den <- as.numeric(rowsum(pik[active], g[active]))
    ratio <- matrix(0, nlevels(g), ncol(aux))
    ratio[match(rownames(num), levels(g)), ] <- num / den
    aux_c <- aux - pik * ratio[as.integer(g), , drop = FALSE]
  }
  sdw <- sqrt(pmax(colSums(w * flight(aux_c)^2), 0))
  # Relative to the column's own size, so rescaling cannot drop a column
  keep_scale <- sdw > qr_tol * rms
  if (!any(keep_scale)) {
    return(keep(matrix(0, nrow = N, ncol = 0), integer(0)))
  }
  aux_c <- sweep(
    aux_c[, keep_scale, drop = FALSE],
    2,
    sdw[keep_scale],
    "/",
    check.margin = FALSE
  )

  scaled <- which(keep_scale)
  if (ncol(aux_c) <= 1L) {
    return(keep(aux_c, scaled))
  }
  # LINPACK honors `tol` and reveals the rank; LAPACK ignores `tol`
  q <- qr(flight(aux_c), tol = qr_tol)
  r <- q$rank
  if (r <= 0L) {
    return(keep(matrix(0, nrow = N, ncol = 0), integer(0)))
  }
  cols <- sort(q$pivot[seq_len(r)])
  keep(aux_c[, cols, drop = FALSE], scaled[cols])
}

#' Validate `strata` and return its dense codes
#'
#' `strata` is a vector of positive whole numbers, a character vector or a
#' factor. The codes run from 1 to the number of strata, so the C code
#' allocates nothing for labels that are not used.
#'
#' @noRd
.check_strata <- function(strata, N) {
  labelled <- is.factor(strata) || is.character(strata)
  if ((!labelled && !is.numeric(strata)) || !is.null(dim(strata))) {
    .abort(
      "'strata' must be a vector of positive integers, a character vector ",
      "or a factor",
      call. = FALSE
    )
  }
  if (length(strata) != N) {
    .abort(
      sprintf("length(strata) = %d does not match N = %d", length(strata), N),
      call. = FALSE
    )
  }
  if (anyNA(strata)) {
    .abort("there are missing values in 'strata'", call. = FALSE)
  }
  if (
    !labelled &&
      (any(!is.finite(strata)) ||
        any(strata < 1) ||
        any(strata != floor(strata)) ||
        any(strata > .Machine$integer.max))
  ) {
    .abort("'strata' values must be positive integers", call. = FALSE)
  }
  .strata_codes(strata)$codes
}

#' Dense codes and labels of a validated `strata`
#'
#' Numbers are coded in increasing order and a factor in the order of its
#' levels, unused levels dropped. Character labels are coded in the order
#' of a radix sort, which does not depend on the locale, so a seeded draw
#' is the same on every platform.
#'
#' @return A list with `codes` (integer, 1 to the number of strata) and
#'   `labels` (character, in code order, as the caller wrote them).
#' @noRd
.strata_codes <- function(strata) {
  if (is.factor(strata)) {
    f <- droplevels(strata)
    return(list(codes = as.integer(f), labels = levels(f)))
  }
  values <- if (is.character(strata)) strata else as.integer(strata)
  u <- sort(unique(values), method = "radix")
  list(codes = match(values, u), labels = as.character(u))
}

#' Compensated sum of `x` within each stratum
#'
#' The sums do not depend on the platform's `sum()`, which adds in 64-bit
#' doubles on some platforms. `x` may be integer.
#'
#' @param codes Dense stratum codes, 1 to `H`.
#' @return A double vector of length `H`, in code order.
#' @noRd
.stratum_sums <- function(x, codes, H) {
  .Call(C_stratum_sums, as.double(x), as.integer(codes), as.integer(H))
}

#' Labels of the dense stratum codes, in code order
#' @noRd
.strata_labels <- function(strata) {
  .strata_codes(strata)$labels
}

#' Check per-stratum sums. Warns when one is not a whole number.
#'
#' `strata` is the caller's vector after `.check_strata()`, not the dense
#' codes, so the warning names the strata as the caller wrote them.
#'
#' A stratum sum counts as whole within the tolerance `.check_whole_sum()`
#' applies to the whole of `pik`, scaled by the stratum's own count and
#' sum. The sums are compensated, as there.
#'
#' @param what `"pik"` or `"hits"`, the name the warning uses.
#' @return A logical vector, one entry per stratum in code order (the
#'   order of `.strata_labels()`), `TRUE` where the sum is whole. The
#'   design has a fixed size when all are `TRUE`. The takes of the whole
#'   strata are fixed whatever the others are.
#' @noRd
.check_stratum_sizes <- function(pik, strata, tol = NULL, what = "pik") {
  coded <- .strata_codes(strata)
  H <- length(coded$labels)
  stratum_sums <- .stratum_sums(pik, coded$codes, H)
  if (is.null(tol)) {
    counts <- tabulate(coded$codes, nbins = H)
    tol <- pmax(1e-10, 64 * .Machine$double.eps * (counts + abs(stratum_sums)))
  }
  not_int <- abs(stratum_sums - round(stratum_sums)) > tol
  if (any(not_int)) {
    bad <- coded$labels[not_int]
    .warn(
      sprintf(
        "per-stratum sum(%s) is not close to an integer for stratum ",
        what
      ),
      paste(bad, collapse = ", "),
      if (what == "hits") {
        "; the numbers of hits in those strata will not be fixed"
      } else {
        "; within-stratum sample sizes will not be exact"
      },
      class = "sondage_warning_stratum_size_not_integer",
      data = list(strata = bad),
      call. = FALSE
    )
  }
  as.vector(!not_int)
}

#' @noRd
.batch_balanced_wor <- function(pik, n, aux, strata, bounds, nrep, ...) {
  N <- length(pik)
  dots <- list(...)
  options <- .check_cube_options(
    pik,
    dots[["eps"]],
    dots[["condition_aux"]],
    dots[["qr_tol"]]
  )
  eps <- options$eps
  condition_aux <- options$condition_aux
  qr_tol <- options$qr_tol
  pik_d <- as.double(pik)

  if (is.null(strata)) {
    X <- .build_cube_aux(
      pik,
      aux,
      N,
      prepend_pik = TRUE,
      condition_aux = condition_aux,
      qr_tol = qr_tol
    )
    ineq <- .check_cube_bounds(bounds, pik, N)
    sample_data <- .Call(
      C_cube_batch,
      pik_d,
      X,
      ineq$B,
      ineq$r,
      as.double(eps),
      as.integer(nrep),
      n
    )
    sample_data <- .warn_relaxed_bounds(sample_data, nrep = nrep)
    whole <- TRUE
    fixed_size <- TRUE
  } else {
    strata_int <- .check_strata(strata, N)
    whole <- .check_stratum_sizes(pik, strata)
    fixed_size <- all(whole)
    X <- .build_cube_aux(
      pik,
      aux,
      N,
      prepend_pik = FALSE,
      condition_aux = condition_aux,
      qr_tol = qr_tol,
      strata = strata_int
    )

    if (fixed_size) {
      sample_data <- .Call(
        C_cube_stratified_batch,
        pik_d,
        X,
        strata_int,
        as.double(eps),
        as.integer(nrep),
        n
      )
    } else {
      sample_data <- vector("list", nrep)
      for (i in seq_len(nrep)) {
        sample_data[[i]] <- .Call(
          C_cube_stratified,
          pik_d,
          X,
          strata_int,
          as.double(eps)
        )
      }
    }
  }

  .check_cube_takes(
    sample_data,
    pik,
    if (!is.null(strata)) strata_int,
    if (!is.null(strata)) .strata_labels(strata),
    whole,
    eps,
    wr = FALSE,
    n = n
  )
  drawn <- .cube_balance(sample_data, X)

  out <- .new_wor_sample(
    sample = drawn$sample,
    pik = pik,
    n = if (fixed_size) n else sum(pik),
    N = N,
    method = "cube",
    fixed_size = fixed_size,
    prob_class = "unequal_prob",
    extra_class = "balanced"
  )
  if (!is.null(bounds)) {
    out$bounds <- bounds
  }
  out$balance <- drawn$balance
  out
}
