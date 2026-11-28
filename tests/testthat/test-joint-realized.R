## Exact joints carry the marginals their design realizes
##
## A draw cannot always honor pik: the sum of pik is whole only to a
## tolerance, and CPS meets its targets to a calibration tolerance. The
## pairs of an exact method are those of the law that is drawn, so the
## diagonal must hold the marginals of that law too. With pik there, the
## rows of the matrix missed (n - 1) pik, and the covariance was 2e-12
## for rep(1 - 2e-12, 2), a design that always draws both units.
##
## Oracles, rung 2: each law enumerated from the definition of the draw,
## over all samples or over the random start. None calls the joint code.

## Law of the calibrated CPS design, from the stored odds
law_cps <- function(pik) {
  N <- length(pik)
  val <- which(pik > 0 & pik < 1)
  cert <- which(pik >= 1)
  d <- suppressWarnings(.Call(sondage:::C_cps_design, pik))
  J <- matrix(0, N, N)
  if (d$n_work == 0L) {
    s <- c(cert, if (d$use_complement == 1L) val)
    J[s, s] <- 1
    return(J)
  }
  S <- utils::combn(length(val), d$n_work)
  lp <- colSums(matrix(log(d$w)[S], nrow = nrow(S)))
  pr <- exp(lp - max(lp))
  pr <- pr / sum(pr)
  for (k in seq_len(ncol(S))) {
    s <- val[S[, k]]
    if (d$use_complement == 1L) {
      s <- setdiff(val, s)
    }
    s <- c(cert, s)
    J[s, s] <- J[s, s] + pr[k]
  }
  J
}

## Law of Sampford's draw: a first unit in proportion to p, then m - 1
## with replacement in proportion to p / (1 - p), kept when all differ,
## so a sample weighs prod(p / (1 - p)) (m - sum(p)). Equal p are drawn
## as SRS, a single draw in proportion to p, and a design of more than
## half of the units through its complement.
law_sampford <- function(pik) {
  N <- length(pik)
  val <- which(pik > 0 & pik < 1)
  cert <- which(pik >= 1)
  J <- matrix(0, N, N)
  add <- function(s, w) {
    s <- c(cert, s)
    J[s, s] <<- J[s, s] + w
  }
  po <- pik[val]
  K <- length(val)
  n <- floor(sum(po) + 0.5)
  if (K == 0L || n < 1) {
    add(integer(0), 1)
    return(J)
  }
  if (K == 1L) {
    add(val, 1)
    return(J)
  }
  comp <- n > K - n
  m <- if (comp) K - n else n
  p <- if (comp) 1 - po else po
  if (max(abs(p - p[1])) <= 32 * .Machine$double.eps) {
    S <- utils::combn(K, m)
    wt <- rep(1 / ncol(S), ncol(S))
  } else if (m == 1) {
    S <- matrix(seq_len(K), nrow = 1)
    wt <- p / sum(p)
  } else {
    S <- utils::combn(K, m)
    o <- p / (1 - p)
    wt <- apply(S, 2, function(s) prod(o[s]) * (m - sum(p[s])))
    wt <- wt / sum(wt)
  }
  for (k in seq_len(ncol(S))) {
    s <- val[S[, k]]
    add(if (comp) setdiff(val, s) else s, wt[k])
  }
  J
}

## Law of Brewer's two draws (Brewer, 1975, eq. 5 and 6), with the
## sampler's floor of 1e-15 on the first divisor
law_brewer_two <- function(pik) {
  N <- length(pik)
  val <- which(pik > 0 & pik < 1)
  J <- matrix(0, N, N)
  p <- pik[val]
  n <- sum(p)
  first <- p * (n - p) / pmax(n - 2 * p, 1e-15)
  first <- first / sum(first)
  for (a in seq_along(val)) {
    for (b in seq_along(val)) {
      if (a != b) {
        second <- p[b] / (sum(p) - p[a])
        J[val[a], val[b]] <- J[val[a], val[b]] + first[a] * second
        J[val[b], val[a]] <- J[val[b], val[a]] + first[a] * second
      }
    }
  }
  diag(J) <- rowSums(J)
  cert <- which(pik >= 1)
  for (k in cert) {
    J[k, ] <- diag(J)
    J[, k] <- diag(J)
    J[k, k] <- 1
  }
  J
}

## Law of the systematic walk: pik below 1 scaled to a whole sum, a unit
## pushed to 1 set aside and the rest scaled again, then one start on
## the circle. Overlaps in double, so the comparison allows rounding.
law_systematic <- function(pik) {
  N <- length(pik)
  J <- matrix(0, N, N)
  r <- as.numeric(pik >= 1)
  val <- which(pik > 0 & pik < 1)
  v <- pik[val]
  n <- round(sum(v))
  repeat {
    if (n == 0 || !length(v)) {
      break
    }
    v <- v * (n / sum(v))
    up <- v >= 1
    if (!any(up)) {
      break
    }
    r[val[up]] <- 1
    val <- val[!up]
    v <- v[!up]
    n <- n - sum(up)
  }
  if (n > 0 && length(v)) {
    hi <- cumsum(v)
    hi[length(v)] <- n
    lo <- c(0, hi[-length(v)])
    r[val] <- hi - lo
    piece <- function(a, b, c, d) {
      tot <- 0
      for (k in -1:1) {
        tot <- tot + max(0, min(b, d + k) - max(a, c + k))
      }
      tot
    }
    for (i in seq_along(val)) {
      for (j in seq_along(val)) {
        if (i < j) {
          a <- lo[i] %% 1
          c <- lo[j] %% 1
          o <- piece(a, a + (hi[i] - lo[i]), c, c + (hi[j] - lo[j]))
          J[val[i], val[j]] <- J[val[j], val[i]] <- o
        }
      }
    }
  }
  fixed <- which(r == 1 | r == 0)
  for (k in fixed) {
    J[k, ] <- r[k] * r
    J[, k] <- r[k] * r
  }
  diag(J) <- r
  J
}

realized_frames <- function() {
  list(
    ordinary = c(0.2, 0.4, 0.6, 0.8, 0.3, 0.7),
    complement = c(0.9, 0.8, 0.7, 0.6, 0.55, 0.45),
    residue = c(0.2, 0.4, 0.6, 0.8 - 4e-11, 0.3, 0.7),
    residue_comp = c(0.9, 0.8, 0.7, 0.6 + 6e-11, 0.55, 0.45),
    two_draws = c(0.3, 0.5, 0.7, 0.5 - 5e-11),
    always_both = rep(1 - 2e-12, 2),
    near_one = c(1 - 1e-12, 1 - 1e-11, 2e-12),
    certain = c(1, 0.5, 0.3, 0.2 - 2e-11, 0.6, 0.4, 0),
    one_draw = c(0.2, 0.3, 0.5 - 3e-11, 1),
    all_but_one = c(0.8, 0.7, 0.5 + 2e-11, 0),
    equal = rep(0.4, 5),
    ## the calibration stops 5.16e-8 short on unit 6 and warns
    stopped = c(
      1.0937509177606842e-09,
      8.9756129408465309e-12,
      2.1200565606305265e-07,
      7.5466562578880303e-06,
      0.94855261815558167,
      0.31196171338578804,
      0.73947790869398966,
      7.4761229176772733e-17
    )
  )
}

realized_laws <- list(
  cps = law_cps,
  sampford = law_sampford,
  systematic = law_systematic,
  brewer = law_brewer_two
)

quiet_cps <- function(expr) {
  suppressWarnings(expr, classes = "sondage_warning_cps_calibration")
}

test_that("the oracles are right on closed-form cases", {
  # Three units of 2 / 3 with two draws: every pair has probability 1 / 3
  p <- rep(2 / 3, 3)
  for (m in names(realized_laws)) {
    L <- realized_laws[[m]](p)
    expect_equal(L[1, 2], 1 / 3, tolerance = 1e-12, label = m)
    expect_equal(diag(L), p, tolerance = 1e-12, label = m)
  }
  # A whole sum: the designs meet pik (CPS to its calibration tolerance)
  p <- c(0.25, 0.5, 0.75, 0.5)
  expect_equal(diag(law_sampford(p)), p, tolerance = 1e-14)
  expect_equal(diag(law_brewer_two(p)), p, tolerance = 1e-14)
  expect_equal(diag(law_systematic(p)), p, tolerance = 1e-14)
  expect_equal(diag(law_cps(p)), p, tolerance = 1e-9)
})

test_that("an exact joint is the law of its draw, diagonal included", {
  frames <- realized_frames()
  seen <- character()
  for (m in names(realized_laws)) {
    for (fn in names(frames)) {
      p <- frames[[fn]]
      # Brewer's joint is exact with two draws among the units below 1
      if (m == "brewer" && round(sum(p[p < 1])) != 2) {
        next
      }
      L <- realized_laws[[m]](p)
      key <- paste(m, fn)
      J <- quiet_cps(joint_inclusion_prob(p, method = m))
      d <- unname(diag(J))
      ref <- diag(L)
      expect_lt(max(abs(d - ref)), 1e-12, label = paste(key, "diagonal"))
      if (m == "cps") {
        # CPS holds a pik of 1e-17 to its digits. The systematic walk
        # does not: its last arc takes up the rounding of the whole sum.
        rel <- ifelse(ref > 0, abs(d - ref) / ref, abs(d))
        expect_lt(max(rel), 1e-12, label = paste(key, "relative"))
      }
      expect_lt(max(abs(unname(J) - L)), 1e-12, label = paste(key, "pairs"))
      # The reordered subset reads the same entries
      idx <- rev(seq_along(p))[seq_len(min(4L, length(p)))]
      Js <- quiet_cps(joint_inclusion_prob(p, method = m, sample = idx))
      expect_equal(
        unname(Js),
        unname(J[idx, idx]),
        tolerance = 1e-14,
        label = paste(key, "subset")
      )
      # The design route gives the numeric route's matrix
      set.seed(5)
      s <- quiet_cps(unequal_prob_wor(p, method = m))
      expect_identical(
        quiet_cps(joint_inclusion_prob(s)),
        J,
        label = paste(key, "design")
      )
      expect_identical(
        unname(quiet_cps(joint_inclusion_prob(s, sampled_only = TRUE))),
        unname(quiet_cps(joint_inclusion_prob(
          p,
          method = m,
          sample = s$sample
        ))),
        label = paste(key, "sampled_only")
      )
      seen <- c(seen, key)
    }
  }
  two <- vapply(frames, function(p) round(sum(p[p < 1])) == 2, logical(1))
  expect_setequal(
    seen,
    c(
      as.vector(outer(
        c("cps", "sampford", "systematic"),
        names(frames),
        paste
      )),
      paste("brewer", names(frames)[two])
    )
  )
  expect_gte(sum(two), 3L)
})

test_that("rows sum to n times the diagonal, and the covariance to 0", {
  frames <- realized_frames()
  seen <- character()
  for (m in names(realized_laws)) {
    for (fn in names(frames)) {
      p <- frames[[fn]]
      if (m == "brewer" && round(sum(p[p < 1])) != 2) {
        next
      }
      key <- paste(m, fn)
      n <- round(sum(p))
      set.seed(5)
      s <- quiet_cps(unequal_prob_wor(p, method = m))
      J <- quiet_cps(joint_inclusion_prob(s))
      d <- diag(J)
      expect_lt(max(abs(rowSums(J) - n * d)), 1e-13, label = key)
      # Frechet bounds of the diagonal
      od <- row(J) != col(J)
      expect_true(all(J[od] <= outer(d, d, pmin)[od] + 1e-15), label = key)
      expect_true(
        all(J[od] >= pmax(outer(d, d, "+") - 1, 0)[od] - 1e-15),
        label = key
      )
      # pik within the residue of the sum, or the calibration tolerance
      # (5.16e-8 on the frame where the calibration warns)
      expect_lt(
        max(abs(d - p)),
        if (fn == "stopped") 1e-7 else 1e-9,
        label = key
      )
      C <- suppressWarnings(
        sampling_cov(s),
        classes = c(
          "sondage_warning_cps_calibration",
          "sondage_warning_zero_joint"
        )
      )
      expect_identical(unname(C), unname(J - outer(d, d)), label = key)
      expect_lt(max(abs(rowSums(C))), 1e-14, label = key)
      expect_gt(
        min(eigen(C, symmetric = TRUE, only.values = TRUE)$values),
        -1e-14,
        label = key
      )
      # The sampled-only covariance is the same matrix, subset
      Cs <- suppressWarnings(
        sampling_cov(s, sampled_only = TRUE),
        classes = c(
          "sondage_warning_cps_calibration",
          "sondage_warning_zero_joint"
        )
      )
      expect_equal(
        unname(Cs),
        unname(C[s$sample, s$sample]),
        tolerance = 1e-14,
        label = key
      )
      # The weighted form uses the same marginals
      W <- suppressWarnings(sampling_cov(s, weighted = TRUE))
      expect_identical(
        unname(diag(W)),
        ifelse(d == 0, NA_real_, 1 - unname(d)),
        label = key
      )
      seen <- c(seen, key)
    }
  }
  expect_length(
    seen,
    3L *
      length(frames) +
      sum(vapply(frames, function(p) round(sum(p[p < 1])) == 2, logical(1)))
  )
})

test_that("a design that always draws its units has a covariance of 0", {
  # Both units are in every sample. With pik on the diagonal the
  # covariance was 2e-12 for brewer, sampford and systematic, and CPS
  # held 1 - 4e-12 for a pair that is always drawn.
  p <- rep(1 - 2e-12, 2)
  for (m in names(realized_laws)) {
    set.seed(1)
    s <- unequal_prob_wor(p, method = m)
    expect_identical(s$sample, 1:2, label = m)
    expect_identical(
      unname(joint_inclusion_prob(s)),
      matrix(1, 2, 2),
      label = m
    )
    expect_identical(unname(sampling_cov(s)), matrix(0, 2, 2), label = m)
  }
  # The stored targets are unchanged
  expect_identical(inclusion_prob(s), p)
  expect_identical(s$pik, p)
})

test_that("the covariance rows of the frame where CPS warns sum to 0", {
  # They missed 0 by 5.16e-8, the calibration error the warning reports
  p <- realized_frames()$stopped
  w <- expect_warning(
    s <- unequal_prob_wor(p, method = "cps"),
    class = "sondage_warning_cps_calibration"
  )
  C <- quiet_cps(sampling_cov(s))
  expect_lt(max(abs(rowSums(C))), 1e-15)
  J <- quiet_cps(joint_inclusion_prob(s))
  expect_equal(max(abs(diag(J) - p)), w$max_error, tolerance = 1e-6)
  expect_identical(which.max(abs(diag(J) - p)), w$max_unit)
})

test_that("approximate and independent joints keep pik on the diagonal", {
  # The other half of the contract: no realized law is known for the
  # high-entropy approximation, and Poisson and SRS meet pik exactly
  frames <- list(
    c(0.2, 0.4, 0.6, 0.8 - 4e-11, 0.3, 0.7),
    c(0.5, 0.6, 0.9, 0.7, 0.3 - 3e-11),
    inclusion_prob(1:60, 20)
  )
  seen <- character()
  for (p in frames) {
    for (m in c("sps", "pareto", "brewer", "poisson")) {
      # Brewer's joint is exact on the two small frames
      if (m == "brewer" && sondage:::.brewer_exact_route(p) != "none") {
        next
      }
      J <- suppressWarnings(joint_inclusion_prob(p, method = m))
      expect_identical(unname(diag(J)), p, label = m)
      set.seed(2)
      s <- unequal_prob_wor(p, method = m)
      C <- suppressWarnings(sampling_cov(s))
      expect_identical(unname(diag(C)), p - p^2, label = m)
      seen <- c(seen, m)
    }
  }
  expect_setequal(seen, c("sps", "pareto", "brewer", "poisson"))
  s <- equal_prob_wor(7, 3)
  expect_identical(unname(diag(joint_inclusion_prob(s))), rep(3 / 7, 7))
  cube <- balanced_wor(c(0.5, 0.5, 0.25, 0.75), aux = 1:4)
  expect_identical(
    unname(diag(suppressWarnings(joint_inclusion_prob(cube)))),
    cube$pik
  )
})

test_that("a registered joint_fn is still centered on the design's pik", {
  on.exit(if (is_registered_method("held")) unregister_method("held"))
  register_method(
    "held",
    "wor",
    function(pik, n, ...) seq_len(n),
    joint_fn = function(pik, sample_idx = NULL, ...) {
      J <- outer(pik, pik) * 0.9
      diag(J) <- pik * (1 + 1e-12) # within the diagonal tolerance
      if (!is.null(sample_idx)) {
        J <- J[sample_idx, sample_idx, drop = FALSE]
      }
      J
    }
  )
  p <- c(0.5, 0.5, 0.25, 0.75)
  s <- unequal_prob_wor(p, method = "held")
  J <- joint_inclusion_prob(s)
  expect_identical(unname(sampling_cov(s)), unname(J - outer(p, p)))
})

test_that("Sampford's marginals come out of every route of the recurrence", {
  # Units above 1 / 2 are where the forward deletion of a unit stops and
  # the degree-N polynomial, or the recurrence over the other units,
  # takes over. Each row must still sum to n times its diagonal.
  for (case in list(c(60, 20), c(60, 40), c(150, 30), c(150, 110))) {
    N <- case[1]
    big <- c(0.55, 0.6, 0.7, 0.8, 0.9, 0.95)
    a <- (case[2] - sum(big)) / (N - 6)
    p <- c(a + rep(c(-1, 1), (N - 6) / 2) * min(a, 1 - a) / 3, big)
    expect_lt(abs(sum(p) - case[2]), 1e-12)
    p[1] <- p[1] + 3e-11
    n <- round(sum(p))
    J <- joint_inclusion_prob(p, method = "sampford")
    d <- diag(J)
    info <- paste(case, collapse = " of ")
    expect_lt(max(abs(rowSums(J) - n * d)), 1e-10, label = info)
    expect_lt(abs(sum(d) - n), 1e-11, label = info)
    expect_lt(max(abs(d - p)), 1e-9, label = info)
    idx <- c(N, 1L, N - 3L, 7L)
    Js <- joint_inclusion_prob(p, method = "sampford", sample = idx)
    expect_equal(
      unname(Js),
      unname(J[idx, idx]),
      tolerance = 1e-12,
      label = info
    )
  }
})
