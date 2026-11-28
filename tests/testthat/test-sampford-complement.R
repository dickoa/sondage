## Sampford joints of rare pairs in a design computed on its complement
## (n > N / 2)
##
## Both units in the sample is both out of the working sample, and the map
## pi_ij = pi_i + pi_j - 1 + q_ij keeps no digit of a pair far below 1:
## 5.55e-17 where the law gives 1.50e-18, and an exact 0 for a pair near
## 1e-24, which sampling_cov(weighted = TRUE) then reported as NA. The
## lower Frechet bound pi_i + pi_j - 1 cancels the same way and raised
## such a pair. A pair below 1e-3 is now the weight of the working samples
## that hold neither unit, a sum of positive terms.

## Rung 2 oracle: Sampford's law, p(s) proportional to
## prod(pik / (1 - pik)) * (n - sum(pik)) over the units of s, enumerated
## over all samples
sampford_law_joint <- function(pik, n) {
  N <- length(pik)
  lam <- pik / (1 - pik)
  S <- utils::combn(N, n)
  w <- apply(S, 2, function(s) prod(lam[s]) * (n - sum(pik[s])))
  w <- w / sum(w)
  J <- matrix(0, N, N)
  for (j in seq_len(ncol(S))) {
    s <- S[, j]
    J[s, s] <- J[s, s] + w[j]
  }
  J
}

rel_err <- function(J, E) {
  off <- row(E) != col(E)
  max(abs(J[off] - E[off]) / E[off])
}

rare_frames <- list(
  # A small unit, two ordinary ones and two next to 1 (the filed case)
  list(pik = c(1e-9, 0.5, 0.5, 1 - 5e-10, 1 - 5e-10), n = 3L),
  # The same at 2^-40, whose sum is exact; the pairs were exactly 0
  list(pik = c(2^-40, 0.5, 0.5, 1 - 2^-41, 1 - 2^-41), n = 3L),
  # Two ordinary units that are almost never drawn together (m = 1)
  list(pik = c(0.5 + 2^-40, 0.5, 1 - 2^-40), n = 2L),
  # Two small units and their own pair
  list(pik = c(2^-20, 2^-20, 0.75, 0.75, 0.75, 0.75 - 2^-19 + 2^-29,
               1 - 2^-30, 1 - 2^-30), n = 5L)
)

test_that("the enumeration oracle reproduces a closed form", {
  # Equal probabilities are simple random sampling
  J <- sampford_law_joint(rep(0.6, 5), 3L)
  expect_equal(J[1, 2], 3 * 2 / (5 * 4), tolerance = 1e-14)
  expect_equal(diag(J), rep(0.6, 5), tolerance = 1e-14)
})

test_that("the fixtures sum exactly and run on the complement", {
  for (f in rare_frames) {
    expect_identical(sum(f$pik), as.double(f$n))
    expect_gt(f$n, length(f$pik) - f$n)
  }
})

test_that("rare pairs of a complement Sampford design match the law", {
  for (f in rare_frames) {
    E <- sampford_law_joint(f$pik, f$n)
    J <- joint_inclusion_prob(f$pik, method = "sampford")
    expect_lt(rel_err(J, E), 1e-9)
    expect_false(any(J == 0 & E > 0))
    # The pairs of a row sum to (n - 1) times its diagonal
    expect_equal(rowSums(J) - diag(J), (f$n - 1) * diag(J),
                 tolerance = 1e-12)
  }
})

test_that("the sampled-only route gives the same rare pairs", {
  for (f in rare_frames) {
    E <- sampford_law_joint(f$pik, f$n)
    for (units in list(1:3, c(3L, 1L, 2L))) {
      J <- joint_inclusion_prob(f$pik, method = "sampford", sample = units)
      expect_lt(rel_err(unname(J), E[units, units]), 1e-9)
    }
  }
})

test_that("a small unit among ordinary ones keeps its digits", {
  # 12 units, 9 draws: the error was 1.3e-8 at 1e-8 and 3.3e-7 at 1e-10
  for (e in c(1e-4, 1e-6, 1e-8, 1e-10)) {
    pik <- c(e, rep((9 - e) / 11, 11))
    E <- sampford_law_joint(pik, 9L)
    J <- joint_inclusion_prob(pik, method = "sampford")
    expect_lt(max(abs(J[1, -1] - E[1, -1]) / E[1, -1]), 1e-11)
    expect_equal(J[-1, -1], E[-1, -1], tolerance = 1e-12)
  }
})

test_that("the weighted covariance of a rare pair is a number", {
  f <- rare_frames[[2L]]
  set.seed(1)
  s <- unequal_prob_wor(f$pik, method = "sampford")
  expect_no_warning(v <- sampling_cov(s, weighted = TRUE))
  expect_false(anyNA(v))
  # 1 - pi_i pi_j / pi_ij from the law, for the pair that was NA
  E <- sampford_law_joint(f$pik, f$n)
  expect_equal(v[1, 2], 1 - E[1, 1] * E[2, 2] / E[1, 2], tolerance = 1e-9)
})
