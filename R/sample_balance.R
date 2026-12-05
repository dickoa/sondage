#' Measure the Balance of a Sample
#'
#' Measure how closely a realized sample reproduces known population
#' quantities. With `aux`, it compares the design-weighted estimate of each
#' auxiliary total with the true total. With `spread`, it computes a spatial
#' balance measure, the local balance measure of Prentius and
#' \enc{Grafström}{Grafstrom} (2024) or the Voronoi measure of Stevens and
#' Olsen (2004). Smaller values mean better balance.
#'
#' @param x A design object returned by one of the sampling functions, or,
#'   for the default method, a numeric vector of inclusion probabilities.
#' @param sample For the default method only, the sample: a vector of
#'   distinct unit indices, an `n x nrep` matrix with one replicate per
#'   column, or a list of index vectors.
#' @param aux A numeric matrix, data frame or vector with one row per
#'   population unit, or `NULL`. Each column is compared with its total.
#'   The columns need not be the variables the sampler balanced on. At
#'   least one of `aux` and `spread` is required.
#' @param spread A numeric matrix, data frame or vector with one row per
#'   population unit, giving the coordinates (or other spreading
#'   variables) in which spatial balance is measured, or `NULL`. The
#'   columns need not be those the sampler used. Not supported for
#'   with-replacement designs.
#' @param measure The spatial measures to compute when `spread` is given:
#'   `"local"` (the default), `"voronoi"`, or both as
#'   `c("local", "voronoi")`.
#' @param ... Not used. The `sample_balance()` methods refuse unknown
#'   arguments, and `print()` ignores them.
#'
#' @details
#' `aux` and `spread` must be in the row order of the vector given to the
#' sampler, since the sample indices refer to those rows. The weights always
#' come from the design: `pik` for a without-replacement design, and the
#' expected hits `n * prob` for a with-replacement design.
#'
#' For an auxiliary variable \eqn{x}, the estimate is the Horvitz-Thompson
#' estimator \eqn{\sum_{k \in s} x_k / \pi_k}{sum_s x_k / pi_k} for a
#' without-replacement design, and the Hansen-Hurwitz estimator
#' \eqn{\sum_k w_k x_k / \mu_k}{sum_k w_k x_k / mu_k} for a
#' with-replacement design with hits \eqn{w_k} and expected hits
#' \eqn{\mu_k}{mu_k}. The column `relative` divides the difference by
#' \eqn{\sum_U |x_k|}{sum_U |x_k|} rather than by the total, so it stays
#' defined for a variable whose total is 0.
#'
#' The spatial measures share one construction. Each population unit
#' belongs to the cell of its nearest sample unit, in squared Euclidean
#' distance on the `spread` columns as given. A unit at the same distance
#' from several sample units is shared equally among them, so that it
#' carries a share \eqn{a_{ij}}{a_ij} in the cell of sample unit \eqn{i}.
#' This is the distance and the tie rule of the `"lpm2"` method of
#' [balanced_wor()]. With \eqn{I_j} the inclusion indicator and
#' \eqn{T = \sum_U \pi_j}{T = sum_U pi_j}, the Voronoi measure (Stevens and
#' Olsen, 2004) is
#' \deqn{B_{VO} = |s| \sum_{i \in s} \left( \frac{1}{T} \sum_j a_{ij}
#'   (I_j - \pi_j) \right)^2,}{B_VO = |s| sum_{i in s} ( sum_j a_ij (I_j - pi_j) / T )^2,}
#' which compares the number of sample units in each cell with the
#' inclusion probabilities it holds. With a fixed size, \eqn{|s| = T} and
#' \eqn{B_{VO}}{B_VO} is the mean over the cells of \eqn{(v_i - 1)^2}{(v_i - 1)^2},
#' with \eqn{v_i = \sum_j a_{ij} \pi_j}{v_i = sum_j a_ij pi_j}. The local balance measure (Prentius and
#' \enc{Grafström}{Grafstrom}, 2024, eq. 6) is
#' \deqn{B_{LB} = \sqrt{\frac{1}{N} \sum_{i \in s} d_i^\top Q^{-1} d_i},
#'   \quad d_i = \sum_j a_{ij} X_j \left( \frac{I_j}{\pi_j} - 1 \right),}{B_LB = sqrt( (1 / N) sum_{i in s} d_i' Q^(-1) d_i ),  d_i = sum_j a_ij X_j (I_j / pi_j - 1),}
#' where \eqn{X_j}{X_j} is the row of unit \eqn{j} in
#' \eqn{X = [1, \textrm{spread}]}{X = [1, spread]} and
#' \eqn{Q = X^\top X}{Q = X'X}. Prentius and \enc{Grafström}{Grafstrom}
#' center the `spread` columns first, which does not change the value
#' because \eqn{X} holds the constant column. It measures, cell by cell, how well each
#' sample unit reproduces the size and the coordinates of its neighborhood.
#' A unit with \eqn{\pi_j = 0} has \eqn{I_j / \pi_j = 0}{I_j / pi_j = 0}.
#'
#' The cells, and so both spatial measures, depend on the scale of the
#' `spread` columns, which sondage does not standardize. To measure the
#' balance a spatially balanced sampler aimed for, pass the matrix given to
#' it. Multiplying all columns by one constant, or translating them, leaves
#' both measures unchanged. Rescaling one column alone does not.
#'
#' Neither measure has a fixed scale. A value is read against the value of
#' another design on the same frame and the same `spread`, such as simple
#' random sampling, and a design is compared through the mean over many
#' replicates, which a design drawn with `nrep` gives directly.
#'
#' Units with \eqn{\pi_k = 0} are part of every total and of the cells, but
#' no sample contains them, so a variable they carry shows a discrepancy no
#' sample can remove.
#'
#' The local measure needs `spread` columns that are neither constant nor
#' linear combinations of one another, and refuses others. An empty sample,
#' which a random-size design can return, has no cells, and its spatial
#' values are `NA`.
#'
#' @return An object of class `"sondage_balance"`, a list with
#' \describe{
#'   \item{`aux`}{A data frame with one row per replicate and auxiliary
#'     variable, and the columns `replicate`, `variable`, `estimate`,
#'     `total`, `difference` (`estimate - total`) and `relative`
#'     (`difference / sum(abs(x))`, `NA` for a column that is 0
#'     everywhere). It has zero rows when `aux` is not given. Variables are
#'     named by the column names of `aux`, or `V1`, `V2`, and so on.}
#'   \item{`spatial`}{A data frame with one row per replicate and measure,
#'     and the columns `replicate`, `measure` and `value`. It has zero rows
#'     when `spread` is not given.}
#'   \item{`N`}{The population size.}
#'   \item{`nrep`}{The number of replicates.}
#'   \item{`method`}{The sampling method, or `NA` for the default method.}
#' }
#'
#' @references
#' \enc{Grafström}{Grafstrom}, A. and Schelin, L. (2014). How to select
#'   representative samples. \emph{Scandinavian Journal of Statistics},
#'   41(2), 277-290. \doi{10.1111/sjos.12016}
#'
#' Prentius, W. and \enc{Grafström}{Grafstrom}, A. (2024). How to find the
#'   best sampling design: A new measure of spatial balance.
#'   \emph{Environmetrics}, 35(7), e2878. \doi{10.1002/env.2878}
#'
#' Stevens, D. L., Jr. and Olsen, A. R. (2004). Spatially balanced sampling
#'   of natural resources. \emph{Journal of the American Statistical
#'   Association}, 99(465), 262-278. \doi{10.1198/016214504000000250}
#'
#' @seealso [balanced_wor()] for balanced and spatially balanced sampling.
#'
#' @examples
#' set.seed(1)
#' N <- 400
#' coords <- cbind(runif(N), runif(N))
#' size <- rgamma(N, 2)
#' pik <- inclusion_prob(size, n = 40)
#'
#' # Balance of one cube sample on the variable it balanced on
#' s <- balanced_wor(pik, aux = cbind(size))
#' sample_balance(s, aux = cbind(size))
#'
#' # The same sample, on its spatial spread
#' sample_balance(s, spread = coords)
#'
#' # Compare designs by their mean spatial balance over replicates,
#' # here the local pivotal method against simple random sampling
#' lpm <- balanced_wor(rep(40 / N, N), spread = coords, method = "lpm2",
#'                     nrep = 200)
#' srs <- equal_prob_wor(N, 40, nrep = 200)
#' mean(sample_balance(lpm, spread = coords)$spatial$value)
#' mean(sample_balance(srs, spread = coords)$spatial$value)
#'
#' # A sample given as indices, with both spatial measures
#' sample_balance(pik, sample = s$sample, spread = coords,
#'                measure = c("local", "voronoi"))
#'
#' @export
sample_balance <- function(x, ...) {
  UseMethod("sample_balance")
}

#' @rdname sample_balance
#' @export
sample_balance.wor <- function(
  x,
  aux = NULL,
  spread = NULL,
  measure = "local",
  ...
) {
  if (...length()) {
    .check_dots(...length(), ...names())
  }
  pik <- .balance_design_field(x, "pik")
  .check_pik(pik)
  draws <- .balance_draws_wor(x$sample, pik)
  .sample_balance(pik, draws, aux, spread, measure, .balance_method(x))
}

#' @rdname sample_balance
#' @export
sample_balance.wr <- function(
  x,
  aux = NULL,
  spread = NULL,
  measure = "local",
  ...
) {
  if (...length()) {
    .check_dots(...length(), ...names())
  }
  if (!is.null(spread)) {
    .abort(
      "'spread' is not supported for with-replacement designs; ",
      "the spatial balance measures are defined for samples without ",
      "replacement",
      call. = FALSE
    )
  }
  prob <- .balance_design_field(x, "prob")
  n <- .balance_design_field(x, "n")
  hits <- .balance_design_field(x, "hits")
  # The design is checked as sample_balance.wor() checks pik
  if (
    !is.numeric(prob) ||
      !is.null(dim(prob)) ||
      anyNA(prob) ||
      any(!is.finite(prob)) ||
      any(prob < 0)
  ) {
    .abort(
      "the design's '$prob' must hold finite, non-negative draw ",
      "probabilities",
      call. = FALSE
    )
  }
  if (!is.numeric(n) || length(n) != 1L || !is.finite(n) || n <= 0) {
    .abort("the design's '$n' must be a single positive number", call. = FALSE)
  }
  draws <- .balance_draws_wr(hits, length(prob))
  for (d in draws) {
    if (any(prob[d$idx] <= 0)) {
      .abort("the sample contains a unit with expected hits = 0", call. = FALSE)
    }
  }
  .sample_balance(n * prob, draws, aux, NULL, measure, .balance_method(x))
}

#' @rdname sample_balance
#' @export
sample_balance.default <- function(
  x,
  sample,
  aux = NULL,
  spread = NULL,
  measure = "local",
  ...
) {
  if (!is.numeric(x) || !is.null(dim(x))) {
    .abort(
      "'x' must be a design object or a numeric vector of inclusion ",
      "probabilities",
      call. = FALSE
    )
  }
  if (...length()) {
    .check_dots(...length(), ...names())
  }
  if (missing(sample)) {
    .abort("'sample' is required when 'x' is a numeric vector", call. = FALSE)
  }
  .check_pik(x)
  # NULL is not an empty sample
  if (is.null(sample)) {
    .abort(
      "'sample' must hold the sampled units; use integer(0) for an empty ",
      "sample",
      call. = FALSE
    )
  }
  draws <- .balance_draws_wor(sample, x)
  .sample_balance(x, draws, aux, spread, measure, NA_character_)
}

#' @rdname sample_balance
#' @param digits Number of significant digits to print.
#' @export
print.sondage_balance <- function(x, digits = 4, ...) {
  cat(sprintf(
    "Sample balance (N=%d, %d replicate%s%s)\n",
    x$N,
    x$nrep,
    if (x$nrep == 1L) "" else "s",
    if (is.na(x$method)) "" else sprintf(", method %s", x$method)
  ))
  if (nrow(x$aux) > 0L) {
    cat("\nAuxiliary totals:\n")
    tab <- if (x$nrep == 1L) {
      x$aux[, c("variable", "estimate", "total", "difference", "relative")]
    } else {
      .balance_aux_summary(x$aux)
    }
    print(tab, digits = digits, row.names = FALSE)
  }
  if (nrow(x$spatial) > 0L) {
    cat("\nSpatial balance:\n")
    tab <- if (x$nrep == 1L) {
      x$spatial[, c("measure", "value")]
    } else {
      .balance_spatial_summary(x$spatial)
    }
    print(tab, digits = digits, row.names = FALSE)
  }
  invisible(x)
}

## Internal helpers

#' Read a required field of a design object.
#' @noRd
.balance_design_field <- function(x, name) {
  value <- x[[name]]
  if (is.null(value)) {
    .abort(
      sprintf("the design object has no '$%s' element", name),
      call. = FALSE
    )
  }
  value
}

#' @noRd
.balance_method <- function(x) {
  m <- x$method
  if (is.character(m) && length(m) == 1L && !is.na(m)) m else NA_character_
}

#' Normalize a without-replacement sample to a list of index vectors.
#'
#' Accepts an index vector, an `n x nrep` matrix (one replicate per
#' column) or a list of index vectors, and checks every replicate: whole
#' numbers in 1..N, no repeats, no unit with pik = 0.
#'
#' @noRd
.balance_draws_wor <- function(sample, pik) {
  N <- length(pik)
  reps <- if (is.list(sample)) {
    sample
  } else if (is.matrix(sample)) {
    lapply(seq_len(ncol(sample)), function(j) sample[, j])
  } else {
    list(sample)
  }
  if (length(reps) == 0L) {
    .abort("'sample' must contain at least one replicate", call. = FALSE)
  }
  lapply(reps, function(s) {
    # Checked as doubles, before as.integer() could turn them into NA
    if (
      length(s) && (!is.numeric(s) || any(!is.finite(s)) || any(s != round(s)))
    ) {
      .abort("sample indices must be whole numbers", call. = FALSE)
    }
    if (any(s < 1 | s > N)) {
      .abort(
        sprintf("sample indices must lie between 1 and N = %d", N),
        call. = FALSE
      )
    }
    s <- as.integer(s)
    if (anyDuplicated(s)) {
      .abort(
        "a without-replacement sample must not repeat a unit",
        call. = FALSE
      )
    }
    if (any(pik[s] <= 0)) {
      .abort("the sample contains a unit with pik = 0", call. = FALSE)
    }
    list(idx = s, count = rep.int(1, length(s)))
  })
}

#' Normalize with-replacement hits to a list of (units, counts).
#' @noRd
.balance_draws_wr <- function(hits, N) {
  hits <- if (is.matrix(hits)) hits else matrix(hits, ncol = 1L)
  if (nrow(hits) != N || !is.numeric(hits) || anyNA(hits) || any(hits < 0)) {
    .abort(
      sprintf("the design's '$hits' must hold N = %d counts per replicate", N),
      call. = FALSE
    )
  }
  lapply(seq_len(ncol(hits)), function(j) {
    h <- hits[, j]
    idx <- which(h > 0)
    list(idx = idx, count = as.double(h[idx]))
  })
}

#' Validate `measure`: one or more of the choices, without repeats.
#' @noRd
.match_choices <- function(x, choices, name) {
  if (
    !is.character(x) ||
      length(x) == 0L ||
      anyNA(x) ||
      !all(x %in% choices) ||
      anyDuplicated(x)
  ) {
    .abort(
      sprintf(
        "'%s' must be one or more of %s, without repeats",
        name,
        paste(sprintf('"%s"', choices), collapse = ", ")
      ),
      call. = FALSE
    )
  }
  x
}

#' Shared core of the methods.
#'
#' `mu` holds the weights' denominators (pik, or expected hits for WR),
#' `draws` a list of list(idx, count).
#'
#' @noRd
.sample_balance <- function(mu, draws, aux, spread, measure, method) {
  N <- length(mu)
  measure <- .match_choices(measure, c("local", "voronoi"), "measure")
  if (is.null(aux) && is.null(spread)) {
    .abort("supply 'aux', 'spread', or both", call. = FALSE)
  }
  aux_df <- .balance_aux(mu, draws, aux, N)
  spatial_df <- .balance_spatial(mu, draws, spread, measure, N)
  structure(
    list(
      aux = aux_df,
      spatial = spatial_df,
      N = as.integer(N),
      nrep = length(draws),
      method = method
    ),
    class = "sondage_balance"
  )
}

#' @noRd
.balance_aux <- function(mu, draws, aux, N) {
  empty <- data.frame(
    replicate = integer(),
    variable = character(),
    estimate = numeric(),
    total = numeric(),
    difference = numeric(),
    relative = numeric(),
    stringsAsFactors = FALSE
  )
  if (is.null(aux)) {
    return(empty)
  }
  aux <- .check_cube_aux(aux, N)
  p <- ncol(aux)
  if (p == 0L) {
    .abort("'aux' must have at least one column", call. = FALSE)
  }
  vars <- colnames(aux)
  if (is.null(vars)) {
    vars <- paste0("V", seq_len(p))
  }
  R <- length(draws)
  parts <- if (.balance_aux_in_range(aux, mu)) {
    .balance_aux_direct(mu, draws, aux)
  } else {
    .balance_aux_scaled(mu, draws, aux)
  }
  data.frame(
    replicate = rep(seq_len(R), each = p),
    variable = rep(vars, times = R),
    estimate = as.vector(parts$est),
    total = rep(parts$total, times = R),
    difference = as.vector(parts$difference),
    relative = as.vector(parts$relative),
    stringsAsFactors = FALSE
  )
}

#' Whether the direct sums of .balance_aux() stay in range
#'
#' With every nonzero `|aux|` and every positive `mu` in
#' `[2^-400, 2^400]`, each term `aux * count / mu` and each sum is far
#' from overflow and underflow, so the direct formula is used and
#' ordinary data give the same numbers as before.
#'
#' @noRd
.balance_aux_in_range <- function(aux, mu) {
  a <- abs(aux[aux != 0])
  m <- mu[mu > 0]
  lo <- 2^-400
  hi <- 2^400
  (length(a) == 0L || (min(a) >= lo && max(a) <= hi)) &&
    (length(m) == 0L || (min(m) >= lo && max(m) <= hi))
}

#' @noRd
.balance_aux_direct <- function(mu, draws, aux) {
  p <- ncol(aux)
  total <- colSums(aux)
  scale <- colSums(abs(aux))
  est <- vapply(
    draws,
    function(dr) {
      # aux * count / mu, divided last: count / mu overflows for a
      # subnormal mu that aux would cancel
      colSums((aux[dr$idx, , drop = FALSE] * dr$count) / mu[dr$idx])
    },
    numeric(p)
  )
  est <- matrix(est, nrow = p)
  difference <- est - total
  list(
    est = est,
    total = total,
    difference = difference,
    relative = ifelse(
      rep(scale, times = ncol(est)) > 0,
      as.vector(difference) / scale,
      NA_real_
    )
  )
}

#' Estimates of .balance_aux() for values near the limits of a double
#'
#' Each term `x_k * count_k / mu_k` is split into a mantissa, from `x_k`
#' and `mu_k` brought to `[1, 2)` by powers of 2, and the exponent
#' `e_k = ex_k - em_k`. A sum is then the mantissas weighted by
#' `2^(e_k - E)`, `E = max(e_k)`, times `2^E`, so no term overflows. The total and the scale of each column use the
#' column's own exponent `a`, and the difference and the relative gap are
#' formed in units of `2^max(E, a)` before being scaled back, so they are
#' exact when the estimate and the total are close to the largest double,
#' and finite when one is far above the other.
#' A term below `2^-1074` of the largest is lost, as in any sum.
#'
#' @noRd
.balance_aux_scaled <- function(mu, draws, aux) {
  p <- ncol(aux)
  N <- nrow(aux)
  em <- rep(0, N)
  fm <- mu
  pos <- mu > 0
  em[pos] <- floor(log2(mu[pos]))
  fm[pos] <- .pow2(mu[pos], -em[pos])
  R <- length(draws)
  est <- matrix(0, p, R)
  total <- numeric(p)
  difference <- matrix(0, p, R)
  relative <- matrix(NA_real_, p, R)
  for (j in seq_len(p)) {
    x <- aux[, j]
    nz <- x != 0
    ex <- rep(0, N)
    ex[nz] <- floor(log2(abs(x[nz])))
    fx <- x
    fx[nz] <- .pow2(x[nz], -ex[nz])
    if (!any(nz)) {
      next
    }
    a <- max(ex[nz])
    t_s <- sum(.pow2(fx[nz], ex[nz] - a))
    sc_s <- sum(.pow2(abs(fx[nz]), ex[nz] - a))
    total[j] <- .pow2(t_s, a)
    for (r in seq_len(R)) {
      idx <- draws[[r]]$idx
      keep <- nz[idx]
      idx <- idx[keep]
      if (length(idx) == 0L) {
        e_s <- 0
        E <- a
      } else {
        d <- ex[idx] - em[idx]
        E <- max(d)
        e_s <- sum(.pow2(fx[idx] * draws[[r]]$count[keep] / fm[idx], d - E))
      }
      est[j, r] <- .pow2(e_s, E)
      # Subtract in units of the larger exponent, which cannot overflow
      S <- max(E, a)
      diff_s <- .pow2(e_s, E - S) - .pow2(t_s, a - S)
      difference[j, r] <- .pow2(diff_s, S)
      relative[j, r] <- diff_s / .pow2(sc_s, a - S)
    }
  }
  list(est = est, total = total, difference = difference, relative = relative)
}

#' @noRd
.balance_spatial <- function(mu, draws, spread, measure, N) {
  empty <- data.frame(
    replicate = integer(),
    measure = character(),
    value = numeric(),
    stringsAsFactors = FALSE
  )
  if (is.null(spread)) {
    return(empty)
  }
  spread <- .check_cube_aux(spread, N, what = "spread")
  if (ncol(spread) == 0L) {
    .abort("'spread' must have at least one column", call. = FALSE)
  }
  # Both measures are unchanged by one factor on every column; the
  # rescaling only keeps squared distances finite and nonzero
  spread <- .scale_spread(spread)
  attr(spread, "exp2") <- NULL
  local <- "local" %in% measure
  # Centering keeps Q well conditioned and does not change the measure
  X <- if (local) {
    cbind(1, sweep(spread, 2L, colMeans(spread)))
  } else {
    matrix(0, N, 0L)
  }
  R_lb <- NULL
  if (local) {
    qx <- qr(X)
    if (qx$rank < ncol(X)) {
      bad <- sort(qx$pivot[(qx$rank + 1L):ncol(X)]) - 1L
      labels <- colnames(spread)
      labels <- if (is.null(labels)) {
        as.character(bad[bad > 0L])
      } else {
        sprintf("'%s'", labels[bad[bad > 0L]])
      }
      .abort(
        "the local balance measure needs 'spread' columns that are not ",
        "constant and not linear combinations of one another (column ",
        paste(labels, collapse = ", "),
        "); use measure = \"voronoi\" or drop them",
        class = "sondage_error_singular_spread",
        data = list(columns = labels),
        call. = FALSE
      )
    }
    R_lb <- qr.R(qx)
    piv <- qx$pivot
  }
  T_size <- sum(mu)
  R <- length(draws)
  values <- matrix(NA_real_, length(measure), R)
  for (r in seq_len(R)) {
    idx <- draws[[r]]$idx
    if (length(idx) == 0L) {
      next
    }
    cells <- .Call(C_balance_cells, spread, as.double(mu), idx, X)
    for (k in seq_along(measure)) {
      values[k, r] <- if (measure[[k]] == "voronoi") {
        length(idx) * sum((cells[, 1L] / T_size)^2)
      } else {
        D <- cells[, -1L, drop = FALSE]
        # d' Q^-1 d through the QR of X: Q = P R'R P', so the quadratic form
        # is the squared norm of R'^-1 P' d.
        w <- backsolve(R_lb, t(D[, piv, drop = FALSE]), transpose = TRUE)
        sqrt(sum(w^2) / N)
      }
    }
  }
  data.frame(
    replicate = rep(seq_len(R), each = length(measure)),
    measure = rep(measure, times = R),
    value = as.vector(values),
    stringsAsFactors = FALSE
  )
}

#' @noRd
.balance_aux_summary <- function(aux) {
  vars <- unique(aux$variable)
  rows <- lapply(vars, function(v) {
    a <- aux[aux$variable == v, ]
    data.frame(
      variable = v,
      total = a$total[[1L]],
      mean_difference = mean(a$difference),
      max_abs_relative = if (all(is.na(a$relative))) {
        NA_real_
      } else {
        max(abs(a$relative), na.rm = TRUE)
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

#' @noRd
.balance_spatial_summary <- function(spatial) {
  ms <- unique(spatial$measure)
  rows <- lapply(ms, function(m) {
    v <- spatial$value[spatial$measure == m]
    v <- v[!is.na(v)]
    data.frame(
      measure = m,
      mean = if (length(v)) mean(v) else NA_real_,
      sd = if (length(v) > 1L) {
        sqrt(sum((v - mean(v))^2) / (length(v) - 1L))
      } else {
        NA_real_
      },
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}
