# Tille Example 10 (page 86), known exact values
tille_pik <- c(0.07, 0.17, 0.41, 0.61, 0.83, 0.91)

test_that("he_jip returns correct dimensions", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- he_jip(pik)

  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
})

test_that("he_jip is symmetric", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- he_jip(pik)

  expect_equal(pikl, t(pikl))
})

test_that("he_jip has correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- he_jip(pik)

  expect_equal(diag(pikl), pik)
})

test_that("he_jip produces valid probabilities", {
  pik <- tille_pik
  pikl <- he_jip(pik)

  expect_true(all(pikl >= 0))
  expect_true(all(pikl <= 1))
  upper <- outer(pik, pik, pmin)
  expect_true(all(pikl <= upper + 1e-10))
})

test_that("he_jip matches internal dispatch for brewer", {
  # A frame past the size where Brewer's joint is enumerated exactly
  pik <- inclusion_prob(1:60, 20)
  s <- unequal_prob_wor(pik, method = "brewer")
  from_dispatch <- joint_inclusion_prob(s)
  from_he <- he_jip(pik)

  expect_equal(from_he, from_dispatch)
})

test_that("he_jip approximates CPS reasonably", {
  pik <- tille_pik
  exact <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  approx <- he_jip(pik)

  off_exact <- exact[row(exact) != col(exact)]
  off_approx <- approx[row(approx) != col(approx)]
  expect_true(cor(off_exact, off_approx) > 0.99)
  expect_true(mean(abs(exact - approx)) < 0.03)
})

test_that("he_jip sample_idx returns submatrix matching full[s,s]", {
  pik <- tille_pik
  full <- he_jip(pik)
  idx <- c(1L, 3L, 5L)
  sub <- he_jip(pik, sample_idx = idx)

  expect_equal(dim(sub), c(3, 3))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("he_jip handles certainty units", {
  pik <- c(1, 0.5, 0.5, 1)
  pikl <- he_jip(pik)
  cert <- c(1, 4)

  # Certainty-certainty = 1
  expect_equal(pikl[1, 4], 1)
  # Certainty-other = pik[other]
  expect_equal(pikl[1, 2], pik[2])
  expect_equal(pikl[1, 3], pik[3])
  expect_equal(pikl[4, 2], pik[2])
  expect_equal(pikl[4, 3], pik[3])
})

test_that("he_jip handles n <= 1", {
  pik <- c(0.3, 0.3, 0.4)
  pikl <- he_jip(pik)

  expect_equal(diag(pikl), pik)
  off_diag <- pikl
  diag(off_diag) <- 0
  expect_equal(sum(off_diag), 0, tolerance = 1e-9)
})

test_that("he_jip validates inputs", {
  expect_error(he_jip(c(-0.1, 0.5)), "between 0 and 1")
  expect_error(he_jip(c(0.5, NA)), "missing values")
  expect_error(he_jip("abc"), "numeric")
  expect_error(he_jip(c(0.2, 0.3), eps = -1), "open interval")
})

test_that("he_jip works as joint_fn in register_method", {
  sampford_sample <- function(pik, n = NULL, prn = NULL, ...) {
    N <- length(pik)
    if (n == 1L) {
      return(sample.int(N, 1L, prob = pik))
    }
    q <- pik / (1 - pik)
    repeat {
      first <- sample.int(N, 1L, prob = pik)
      rest <- sample.int(N, n - 1L, replace = TRUE, prob = q)
      s <- c(first, rest)
      if (anyDuplicated(s) == 0L) return(sort(s))
    }
  }

  register_method(
    "test_he_sampford",
    type = "wor",
    sample_fn = sampford_sample,
    joint_fn = he_jip,
    fixed_size = TRUE
  )
  on.exit(unregister_method("test_he_sampford"))

  pik <- inclusion_prob(c(2, 3, 4, 5, 6, 7, 8, 9), n = 4)
  s <- unequal_prob_wor(pik, method = "test_he_sampford")

  pikl <- joint_inclusion_prob(s)
  expect_equal(dim(pikl), c(8, 8))
  expect_equal(pikl, t(pikl))
  expect_equal(diag(pikl), pik)

  # sampled_only also works
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)
  idx <- s$sample
  expect_equal(unname(sub), pikl[idx, idx, drop = FALSE])

  # sampling_cov chain works
  cov_mat <- sampling_cov(s)
  expect_equal(dim(cov_mat), c(8, 8))
})

test_that("he_jip with larger population", {
  set.seed(1)
  N <- 100
  n <- 15
  pik <- inclusion_prob(runif(N), n = n)
  pikl <- he_jip(pik)

  expect_equal(dim(pikl), c(N, N))
  expect_equal(pikl, t(pikl))
  expect_equal(diag(pikl), pik)
  expect_true(all(pikl >= -1e-10))
  expect_true(all(pikl <= outer(pik, pik, pmin) + 1e-10))
})

test_that("he_jip with sample_idx and certainty units", {
  pik <- c(1, 0.2, 0.3, 0.5, 1)
  full <- he_jip(pik)
  idx <- c(1L, 2L, 4L, 5L)
  sub <- he_jip(pik, sample_idx = idx)

  expect_equal(dim(sub), c(4, 4))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that(".he_jip_sampled handles sample with no valid units", {
  # all certainty units => valid_s has length 0, hits the early return branch
  pik <- c(1, 1, 1, 0.5, 0.5)
  set.seed(1)
  s <- unequal_prob_wor(pik, method = "brewer")
  J <- joint_inclusion_prob(s, sampled_only = TRUE)
  expect_equal(dim(J), c(sum(pik), sum(pik)))
  # certainty rows are filled with pik of sampled units
  expect_true(all(is.finite(J)))
})

test_that("hajek_jip returns correct dimensions", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- hajek_jip(pik)

  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
})

test_that("hajek_jip is symmetric", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- hajek_jip(pik)

  expect_equal(pikl, t(pikl))
})

test_that("hajek_jip has correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- hajek_jip(pik)

  expect_equal(diag(pikl), pik)
})

test_that("hajek_jip produces valid probabilities", {
  pik <- tille_pik
  pikl <- hajek_jip(pik)

  expect_true(all(pikl >= 0))
  expect_true(all(pikl <= 1))
  upper <- outer(pik, pik, pmin)
  expect_true(all(pikl <= upper + 1e-10))
})

test_that("hajek_jip approximates CPS reasonably", {
  pik <- tille_pik
  exact <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  approx <- hajek_jip(pik)

  off_exact <- exact[row(exact) != col(exact)]
  off_approx <- approx[row(approx) != col(approx)]
  expect_true(cor(off_exact, off_approx) > 0.99)
  expect_true(mean(abs(exact - approx)) < 0.05)
})

test_that("hajek_jip is close to he_jip", {
  set.seed(1)
  N <- 50
  n <- 10
  pik <- inclusion_prob(runif(N), n = n)
  he <- he_jip(pik)
  hj <- hajek_jip(pik)

  off_he <- he[row(he) != col(he)]
  off_hj <- hj[row(hj) != col(hj)]
  expect_true(cor(off_he, off_hj) > 0.999)
  expect_true(max(abs(he - hj)) < 0.01)
})

test_that("hajek_jip sample_idx returns submatrix matching full[s,s]", {
  pik <- tille_pik
  full <- hajek_jip(pik)
  idx <- c(1L, 3L, 5L)
  sub <- hajek_jip(pik, sample_idx = idx)

  expect_equal(dim(sub), c(3, 3))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("hajek_jip handles certainty units", {
  pik <- c(1, 0.5, 0.5, 1)
  pikl <- hajek_jip(pik)

  # Certainty-certainty = 1
  expect_equal(pikl[1, 4], 1)
  # Certainty-other = pik[other]
  expect_equal(pikl[1, 2], pik[2])
  expect_equal(pikl[1, 3], pik[3])
  expect_equal(pikl[4, 2], pik[2])
  expect_equal(pikl[4, 3], pik[3])
})

test_that("hajek_jip handles n <= 1", {
  pik <- c(0.3, 0.3, 0.4)
  pikl <- hajek_jip(pik)

  expect_equal(diag(pikl), pik)
  off_diag <- pikl
  diag(off_diag) <- 0
  expect_equal(sum(off_diag), 0, tolerance = 1e-9)
})

test_that("hajek_jip stays inside the Frechet bounds", {
  # Oracle: the formula from its definition, set to 0 below 0 and raised
  # to pi_i + pi_j - 1 below that bound. It falls below the bound when
  # D = sum(pik (1 - pik)) < pi_i pi_j: c(0.9, 0.9, 0.1, 0.1) gave 0.7875
  # for the pair (1, 2), below 0.8.
  oracle <- function(p, eps = 1e-6) {
    v <- p > eps & p < 1 - eps
    D <- sum(p[v] * (1 - p[v]))
    q <- 1 - p
    J <- pmax(outer(p, p) * (1 - outer(q, q) / D), 0)
    J <- pmax(J, outer(p, p, "+") - 1)
    diag(J) <- p
    J
  }
  set.seed(4)
  skewed <- list()
  while (length(skewed) < 15) {
    N <- sample(5:60, 1)
    p <- inclusion_prob(rlnorm(N, 0, 2), sample(2:5, 1))
    v <- p[p > 1e-6 & p < 1 - 1e-6]
    if (
      all(p < 1 & p > 1e-6) &&
        max(outer(v, v)[upper.tri(diag(length(v)))]) > sum(v * (1 - v))
    ) {
      skewed[[length(skewed) + 1L]] <- p
    }
  }
  frames <- c(list(c(0.9, 0.9, 0.1, 0.1), c(0.9, 0.8, 0.7, 0.6)), skewed)
  for (i in seq_along(frames)) {
    p <- frames[[i]]
    J <- hajek_jip(p)
    expect_equal(J, oracle(p), tolerance = 1e-14, info = paste(i))
    od <- row(J) != col(J)
    expect_true(
      all(J[od] >= pmax(0, outer(p, p, "+") - 1)[od]),
      info = paste(i)
    )
    expect_true(all(J[od] <= outer(p, p, pmin)[od]), info = paste(i))
    s <- sample(length(p), min(length(p), 4))
    expect_identical(
      unname(hajek_jip(p, sample_idx = s)),
      J[s, s],
      info = paste(i)
    )
  }
  expect_equal(hajek_jip(c(0.9, 0.9, 0.1, 0.1))[1, 2], 0.8)
  # The early return for a valid sum of at most 1 + eps leaves no
  # formula value and raises its pairs too. Ratios, since expect_equal()
  # compares values this small in absolute terms.
  p <- c(1 - 1e-13, 1 - 1e-13, 0.5, 0.5 + 2e-13)
  expect_lt(abs(hajek_jip(p)[3, 4] / (p[3] + p[4] - 1) - 1), 1e-12)
  p <- c(1, 0.6, 0.4 + 1e-9)
  expect_lt(abs(hajek_jip(p)[2, 3] / (p[2] + p[3] - 1) - 1), 1e-12)
  expect_lt(
    abs(
      hajek_jip(p, sample_idx = 3:2)[1, 2] /
        (p[2] + p[3] - 1) -
        1
    ),
    1e-12
  )
})

test_that("hajek_jip validates inputs", {
  expect_error(hajek_jip(c(-0.1, 0.5)), "between 0 and 1")
  expect_error(hajek_jip(c(0.5, NA)), "missing values")
  expect_error(hajek_jip("abc"), "numeric")
  expect_error(hajek_jip(c(0.2, 0.3), eps = -1), "open interval")
})

test_that("hajek_jip works as joint_fn in register_method", {
  simple_pps <- function(pik, n = NULL, prn = NULL, ...) {
    sort(sample.int(length(pik), n, prob = pik))
  }

  register_method(
    "test_hajek_pps",
    type = "wor",
    sample_fn = simple_pps,
    joint_fn = hajek_jip,
    fixed_size = TRUE
  )
  on.exit(unregister_method("test_hajek_pps"))

  pik <- inclusion_prob(c(2, 3, 4, 5, 6, 7, 8, 9), n = 4)
  s <- unequal_prob_wor(pik, method = "test_hajek_pps")

  pikl <- joint_inclusion_prob(s)
  expect_equal(dim(pikl), c(8, 8))
  expect_equal(pikl, t(pikl))
  expect_equal(diag(pikl), pik)

  # sampled_only also works
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)
  idx <- s$sample
  expect_equal(unname(sub), pikl[idx, idx, drop = FALSE])

  # Full chain: sampling_cov
  cov_mat <- sampling_cov(s)
  expect_equal(dim(cov_mat), c(8, 8))
})

test_that("hajek_jip with larger population", {
  set.seed(1)
  N <- 100
  n <- 15
  pik <- inclusion_prob(runif(N), n = n)
  pikl <- hajek_jip(pik)

  expect_equal(dim(pikl), c(N, N))
  expect_equal(pikl, t(pikl))
  expect_equal(diag(pikl), pik)
  expect_true(all(pikl >= -1e-10))
  expect_true(all(pikl <= outer(pik, pik, pmin) + 1e-10))
})

test_that("hajek_jip with sample_idx and certainty units", {
  pik <- c(1, 0.2, 0.3, 0.5, 1)
  full <- hajek_jip(pik)
  idx <- c(1L, 2L, 4L, 5L)
  sub <- hajek_jip(pik, sample_idx = idx)

  expect_equal(dim(sub), c(4, 4))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("hajek_jip formula is correct analytically", {
  # For equal pi, hajek should give pi_ij = pi^2 * [1 - (1-pi)^2 / (N*pi*(1-pi))]
  N <- 10
  n <- 4
  pik <- rep(n / N, N)
  pikl <- hajek_jip(pik)

  pi <- n / N
  D <- N * pi * (1 - pi)
  expected_ij <- pi^2 * (1 - (1 - pi)^2 / D)

  off_diag <- pikl[1, 2]
  expect_equal(off_diag, expected_ij, tolerance = 1e-12)
})


## both: eps passthrough via ...

test_that("eps passes through registered joint_fn dispatch", {
  simple_pps <- function(pik, n = NULL, prn = NULL, ...) {
    sort(sample.int(length(pik), n, prob = pik))
  }

  register_method(
    "test_eps_pass",
    type = "wor",
    sample_fn = simple_pps,
    joint_fn = he_jip,
    fixed_size = TRUE
  )
  on.exit(unregister_method("test_eps_pass"))

  pik <- inclusion_prob(c(2, 3, 4, 5, 6, 7, 8, 9), n = 4)
  s <- unequal_prob_wor(pik, method = "test_eps_pass")

  # Default eps = 1e-6
  pikl_default <- joint_inclusion_prob(s)
  # Custom eps passed through ...
  pikl_custom <- joint_inclusion_prob(s, eps = 1e-4)

  # Both should work and be valid matrices
  expect_equal(dim(pikl_default), c(8, 8))
  expect_equal(dim(pikl_custom), c(8, 8))
})

## Pairs of near-certainty units

test_that("near-certainty pairs take the smaller probability in any order", {
  pik <- c(0.9999999, 0.9999998, 0.0000003)
  perm <- c(2L, 3L, 1L)

  for (f in list(he_jip, hajek_jip)) {
    J <- f(pik)
    expect_true(all(J <= outer(pik, pik, pmin)))
    expect_identical(J[1, 2], min(pik[1:2]))
    # A submatrix of unnamed pik is labeled with its population indices,
    # as joint_inclusion_prob() labels it, so compare the values only.
    expect_equal(
      unname(f(pik, sample_idx = 3:1)),
      J[3:1, 3:1],
      tolerance = 1e-12
    )
    expect_equal(f(pik[perm]), J[perm, perm], tolerance = 1e-12)

    wide <- f(c(0.99, 0.91, 0.1), eps = 0.1)
    expect_identical(wide[1, 2], 0.91)
  }
})

test_that("near-certainty pairs are bounded through joint_inclusion_prob", {
  # sps, not brewer: Brewer's joint is exact on a frame this small
  pik <- c(1 - 1e-7, 1 - 2e-7, 0.5, 0.5, 0.5, 0.5 + 3e-7)
  s <- unequal_prob_wor(pik, method = "sps")
  full <- suppressWarnings(joint_inclusion_prob(s))
  expect_identical(full[1, 2], min(pik[1:2]))

  s$sample <- 2:1
  sub <- suppressWarnings(joint_inclusion_prob(s, sampled_only = TRUE))
  expect_identical(sub[1, 2], min(pik[1:2]))
})

## Labels, size limit and sampled_only

test_that("he_jip and hajek_jip label rows as joint_inclusion_prob does", {
  pik <- c(a = 0.2, b = 0.3, c = 0.5, d = 0.6, e = 0.4)
  for (f in list(he_jip, hajek_jip)) {
    J <- f(pik)
    expect_identical(dimnames(J), list(names(pik), names(pik)))
    sub <- f(pik, sample_idx = c(4, 2))
    expect_identical(dimnames(sub), list(c("d", "b"), c("d", "b")))
    expect_equal(sub, J[c(4, 2), c(4, 2)])

    unnamed <- unname(pik)
    expect_null(dimnames(f(unnamed)))
    expect_identical(
      dimnames(f(unnamed, sample_idx = c(4, 2))),
      list(c("4", "2"), c("4", "2"))
    )
  }

  # sps, not brewer: Brewer's method with two draws has exact joint
  # probabilities, and these frames sum to 2; sps keeps the approximation
  s <- unequal_prob_wor(unname(pik), method = "sps")
  s$sample <- c(2L, 4L)
  expect_identical(
    he_jip(unname(pik), sample_idx = c(2L, 4L)),
    joint_inclusion_prob(s, sampled_only = TRUE)
  )
})

test_that("he_jip and hajek_jip refuse sampled_only and keep other dots", {
  pik <- c(0.2, 0.3, 0.5, 0.6, 0.4)
  for (f in list(he_jip, hajek_jip)) {
    expect_error(f(pik, sampled_only = TRUE), "not an argument of")
    expect_no_error(f(pik, custom_arg = 1))
  }
})

test_that("he_jip and hajek_jip refuse a dense matrix above 10,000 units", {
  pik <- rep(0.5, 10002)
  for (f in list(he_jip, hajek_jip)) {
    expect_error(f(pik), "N = 10002 is too large")
    # The refusal names the argument of a direct call, 'sample'
    expect_error(f(pik), "'sample'")
    expect_error(f(pik, sample_idx = 1:10001), "length\\(sample_idx\\) = 10001")
    expect_identical(dim(f(pik, sample_idx = 1:3)), c(3L, 3L))
  }
})

## The pole of the high-entropy coefficients
##
## A denominator within 1e-15 of 0 is set to 1e-15 on the full matrix.
## The sampled submatrix kept a denominator of -6.7e-16, whose coefficient
## is large and negative, and returned 0 where the full matrix has 0.25.

test_that("the pole fixture has a denominator inside the guard", {
  b <- 0.25 - 2^-54
  pik <- c(0.75, b, b, b)
  n <- sum(pik)
  den <- n - (2 * n - 1) / (n - 1) * pik + sum(pik^2) / (n - 1)
  # Its sign depends on how sum() accumulates: -6.7e-16 with an 80-bit
  # long double, 0 with a 64-bit one (arm64)
  expect_lt(abs(den[1]), 1e-15)
  expect_lte(den[1], 0)
})

test_that("full and sampled high-entropy joints agree at the pole", {
  b <- 0.25 - 2^-54
  pik <- c(0.75, b, b, b)
  # Closed form: the guarded coefficient of unit 1 is (n - 1) / 1e-15, so
  # its pairs exceed min(pi_1, pi_j) = b and take that upper bound
  expect_identical(he_jip(pik)[1, ], c(0.75, b, b, b))
  expect_identical(unname(he_jip(pik, sample_idx = 1:4)[1, ]), c(0.75, b, b, b))
  expect_identical(unname(he_jip(pik, sample_idx = 4:1)[4, ]), c(b, b, b, 0.75))

  # Through the dispatcher, on a frame that sums to 6 exactly
  pik6 <- c(rep(0.9, 5), 0.75 + 3 * 2^-54, b, b, b)
  expect_identical(sum(pik6), 6)
  full <- suppressWarnings(
    joint_inclusion_prob(pik6, method = "sps", eps = 0.1)
  )
  sub <- suppressWarnings(
    joint_inclusion_prob(pik6, method = "sps", sample = 6:9, eps = 0.1)
  )
  expect_identical(unname(full[6, 7:9]), c(b, b, b))
  expect_identical(unname(sub[1, 2:4]), c(b, b, b))
  # R against C arithmetic elsewhere, so to rounding
  expect_equal(unname(sub), unname(full[6:9, 6:9]), tolerance = 1e-14)
  s <- unequal_prob_wor(pik6, method = "sps")
  s$sample <- c(1:2, 6:9)
  sub2 <- suppressWarnings(
    joint_inclusion_prob(s, sampled_only = TRUE, eps = 0.1)
  )
  expect_equal(
    unname(sub2),
    unname(full[s$sample, s$sample]),
    tolerance = 1e-14
  )
})

## One draw left to the units below 1
##
## The high-entropy routines took a unit with pik >= 1 - eps as certain,
## and gave it pi_kl = min(pi_k, pi_l). With one draw left to the units
## below 1, no two of them occur together, so pi_12 = 1e-7 on
## c(1e-7, 1 - 1e-7) was wrong, and sampling_cov() turned the negative
## covariance -1e-7 into +1e-14.

test_that("no two units below 1 are joined when one draw is left", {
  frames <- list(
    c(1e-7, 1 - 1e-7),
    c(1, 1e-7, 1 - 1e-7),
    c(2e-7, 3e-7, 1 - 5e-7, 1, 0)
  )
  seen <- character(0)
  for (pik in frames) {
    below <- which(pik > 0 & pik < 1)
    cert <- which(pik >= 1)
    for (method in c("brewer", "sps", "pareto", "cube")) {
      J <- joint_inclusion_prob(pik, method = method)
      expect_identical(
        unname(J[below, below][upper.tri(diag(length(below)))]),
        rep(0, choose(length(below), 2))
      )
      # A unit at 1 pairs with the other unit's marginal
      if (length(cert)) {
        expect_equal(
          unname(J[cert[1], below]),
          unname(diag(J)[below]),
          tolerance = 0
        )
      }
      seen <- c(seen, method)
    }
    # The row sums behind the defect warning are those of the matrix
    expect_equal(
      unname(sondage:::.he_row_sums(pik, 1e-6)),
      unname(rowSums(he_jip(pik))),
      tolerance = 1e-15
    )
    for (f in list(he_jip, hajek_jip)) {
      J <- f(pik)
      expect_identical(
        unname(J[below, below][upper.tri(diag(length(below)))]),
        rep(0, choose(length(below), 2))
      )
      Js <- f(pik, sample = below)
      expect_identical(
        unname(Js[upper.tri(Js)]),
        rep(0, choose(length(below), 2))
      )
    }
  }
  expect_setequal(seen, c("brewer", "sps", "pareto", "cube"))
  # The covariance of the two units is -pi_1 pi_2, and no defect is reported
  s <- unequal_prob_wor(c(1e-7, 1 - 1e-7), method = "sps")
  expect_no_warning(V <- sampling_cov(s))
  expect_equal(V[1, 2], -1e-7 * (1 - 1e-7), tolerance = 1e-12)
  # With more than one draw left, a unit near 1 keeps the certainty band
  J <- joint_inclusion_prob(c(1 - 1e-7, 0.5, 0.5 + 1e-7), method = "sps")
  expect_identical(J[1, 2], 0.5)
})
