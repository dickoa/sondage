# Tille Example 10 (page 86), known exact values
tille_pik <- c(0.07, 0.17, 0.41, 0.61, 0.83, 0.91)

tille_expected <- matrix(
  c(
    0.07,
    0.0049,
    0.0130,
    0.0215,
    0.0447,
    0.0559,
    0.0049,
    0.17,
    0.0324,
    0.0537,
    0.1113,
    0.1377,
    0.0130,
    0.0324,
    0.41,
    0.1407,
    0.2888,
    0.3452,
    0.0215,
    0.0537,
    0.1407,
    0.61,
    0.4691,
    0.5351,
    0.0447,
    0.1113,
    0.2888,
    0.4691,
    0.83,
    0.7461,
    0.0559,
    0.1377,
    0.3452,
    0.5351,
    0.7461,
    0.91
  ),
  nrow = 6,
  byrow = TRUE
)

test_that("joint_inclusion_prob.cps returns correct dimensions", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "cps")
  pikl <- joint_inclusion_prob(s)

  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
})

test_that("joint_inclusion_prob.cps is symmetric", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  expect_equal(pikl, t(pikl))
})

test_that("joint_inclusion_prob.cps has correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  expect_equal(diag(pikl), pik)
})

test_that("joint_inclusion_prob.cps satisfies marginal constraint", {
  pik <- tille_pik
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  n <- sum(pik)

  for (k in seq_along(pik)) {
    row_sum <- sum(pikl[k, ]) - pikl[k, k]
    expected <- (n - 1) * pik[k]
    expect_equal(row_sum, expected, tolerance = 0.01)
  }
})

test_that("joint_inclusion_prob.cps matches Tille Example 10", {
  pikl <- joint_inclusion_prob(unequal_prob_wor(tille_pik, method = "cps"))

  expect_equal(pikl, tille_expected, tolerance = 0.01)
})

test_that("joint_inclusion_prob.cps produces valid probabilities", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  expect_true(all(pikl >= 0))
  expect_true(all(pikl <= 1))

  for (i in 1:3) {
    for (j in 1:3) {
      if (i != j) {
        expect_true(pikl[i, j] <= min(pik[i], pik[j]) + 1e-9)
      }
    }
  }
})

test_that("joint_inclusion_prob.cps handles n=1 case", {
  pik <- c(0.3, 0.3, 0.4)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  expect_equal(diag(pikl), pik)
  off_diag <- pikl
  diag(off_diag) <- 0
  expect_equal(sum(off_diag), 0, tolerance = 1e-9)
})

test_that("joint_inclusion_prob.cps handles certainty selections", {
  pik <- c(0.5, 0.5, 1.0)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  expect_equal(pikl[3, 1], pik[1], tolerance = 1e-6)
  expect_equal(pikl[3, 2], pik[2], tolerance = 1e-6)
})

test_that("joint_inclusion_prob.systematic returns correct dimensions", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))

  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
})

test_that("joint_inclusion_prob.systematic is symmetric", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))

  expect_equal(pikl, t(pikl))
})

test_that("joint_inclusion_prob.systematic has correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))

  expect_equal(diag(pikl), pik)
})

test_that("joint_inclusion_prob.systematic produces valid probabilities", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))

  expect_true(all(pikl >= 0))
  expect_true(all(pikl <= 1))
})

test_that("joint_inclusion_prob.systematic can have zero joint probs", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))

  off_diag <- pikl[row(pikl) != col(pikl)]
  expect_true(any(off_diag == 0) || all(off_diag > 0))
})

test_that("joint_inclusion_prob.systematic satisfies marginal constraint", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))
  n <- sum(pik)

  for (k in seq_along(pik)) {
    row_sum <- sum(pikl[k, ]) - pikl[k, k]
    expected <- (n - 1) * pik[k]
    expect_equal(row_sum, expected, tolerance = 0.01)
  }
})

test_that("joint_inclusion_prob.brewer returns correct dimensions", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
})

test_that("joint_inclusion_prob.brewer is symmetric", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_equal(pikl, t(pikl))
})

test_that("joint_inclusion_prob.brewer has correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_equal(diag(pikl), pik)
})

test_that("joint_inclusion_prob.brewer produces valid probabilities", {
  pik <- c(0.2, 0.3, 0.5)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_true(all(pikl >= 0))
  expect_true(all(pikl <= 1))
})

test_that("joint_inclusion_prob.brewer approximates CPS reasonably", {
  pik <- tille_pik
  pikl_brewer <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))
  pikl_exact <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  off_diag_brewer <- pikl_brewer[row(pikl_brewer) != col(pikl_brewer)]
  off_diag_exact <- pikl_exact[row(pikl_exact) != col(pikl_exact)]
  expect_true(cor(off_diag_brewer, off_diag_exact) > 0.99)

  mad <- mean(abs(pikl_brewer - pikl_exact))
  expect_true(mad < 0.03)
})

test_that("joint_inclusion_prob.brewer handles n <= 1 case", {
  pik <- c(0.3, 0.3, 0.4)
  pikl <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_equal(diag(pikl), pik)
  off_diag <- pikl
  diag(off_diag) <- 0
  expect_equal(sum(off_diag), 0, tolerance = 1e-9)
})

test_that("joint_expected_hits.chromy returns valid matrix", {
  x <- c(10, 20, 15, 25, 30)
  hits <- expected_hits(x, n = 3)
  s <- unequal_prob_wr(hits, method = "chromy")
  joint <- joint_expected_hits(s)

  expect_equal(dim(joint), c(5, 5))
  expect_equal(joint, t(joint))
  expect_true(all(joint > 0))

  pik <- 3 * x / sum(x)
  expect_equal(diag(joint), pik, tolerance = 0.05)
})

test_that("joint_expected_hits rejects non-positive nsim (full matrix)", {
  set.seed(1)
  s <- unequal_prob_wr(c(0.2, 0.3, 0.5) * 2, method = "chromy")
  expect_error(joint_expected_hits(s, nsim = 0), "nsim")
  expect_error(joint_expected_hits(s, nsim = NA), "nsim")
  expect_error(joint_expected_hits(s, nsim = "x"), "nsim")
})

test_that("joint_expected_hits rejects non-positive nsim (sampled_only)", {
  set.seed(1)
  s <- unequal_prob_wr(c(0.2, 0.3, 0.5) * 2, method = "chromy")
  expect_error(
    joint_expected_hits(s, sampled_only = TRUE, nsim = 0),
    "nsim"
  )
})

test_that("all joint_inclusion_prob methods agree on diagonal", {
  pik <- c(0.2, 0.3, 0.5)

  pikl_cps <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  pikl_sys <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))
  pikl_brewer <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_equal(diag(pikl_cps), pik)
  expect_equal(diag(pikl_sys), pik)
  expect_equal(diag(pikl_brewer), pik)
})

test_that("all joint methods produce symmetric matrices", {
  pik <- c(0.15, 0.25, 0.35, 0.25)

  pikl_cps <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  pikl_sys <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))
  pikl_brewer <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))

  expect_equal(pikl_cps, t(pikl_cps))
  expect_equal(pikl_sys, t(pikl_sys))
  expect_equal(pikl_brewer, t(pikl_brewer))
})

test_that("equal-prob systematic JIP differs from SRS", {
  N <- 12
  n <- 3
  s <- equal_prob_wor(N, n, method = "systematic")
  pikl <- joint_inclusion_prob(s)

  # Should NOT be uniform (SRS would be n(n-1)/(N(N-1)) = 1/22 for all pairs)
  off_diag <- pikl[row(pikl) != col(pikl)]
  expect_true(length(unique(round(off_diag, 8))) > 1)

  # Some pairs should have pi_ij = 0 (never co-occur in systematic)
  expect_true(any(off_diag == 0))
  # Some pairs should have pi_ij = n/N = 0.25 (always co-occur)
  expect_true(any(abs(off_diag - n / N) < 1e-10))

  # Diagonal should still be n/N
  expect_equal(diag(pikl), rep(n / N, N))
})

test_that("high-entropy JIP warns on large marginal defect", {
  # Skewed pik with n = 2 gives defect/n of about 6.9%, which warns
  # sps, not brewer: Brewer's method with two draws has exact joint
  # probabilities, and these frames sum to 2; sps keeps the approximation
  pik_skewed <- c(
    0.190194,
    0.702073,
    0.168549,
    0.026420,
    0.441842,
    0.304860,
    0.109806,
    0.056256
  )
  s <- unequal_prob_wor(pik_skewed, method = "sps")
  expect_warning(joint_inclusion_prob(s), "marginal defect")
})

test_that("high-entropy JIP does not warn for well-spread pik", {
  # Tille pik gives defect/n of about 1.7%, which does not warn
  pik_tille <- c(0.07, 0.17, 0.41, 0.61, 0.83, 0.91)
  s <- unequal_prob_wor(pik_tille, method = "brewer")
  expect_no_warning(joint_inclusion_prob(s))
})

test_that("high-entropy JIP handles certainty units correctly", {
  pik <- c(
    1,
    1,
    0.191473,
    1,
    0.636845,
    0.653934,
    0.292246,
    1,
    1,
    0.214227,
    0.846962,
    0.224352,
    1,
    0.437642,
    0.758233,
    0.618972,
    0.178129,
    0.795222,
    1,
    0.87704,
    0.452308,
    0.703438,
    1,
    0.423387,
    0.69559
  )
  upper <- outer(pik, pik, pmin)
  cert <- which(pik == 1)

  for (m in c("brewer", "sps", "pareto")) {
    s <- unequal_prob_wor(pik, method = m)
    J <- joint_inclusion_prob(s)

    # No entry exceeds 1
    expect_true(all(J <= 1 + 1e-10), info = paste(m, "entries > 1"))
    # No entry exceeds min(pi_i, pi_j)
    expect_true(all(J <= upper + 1e-10), info = paste(m, "entries > upper"))
    # No negative entries
    expect_true(all(J >= -1e-10), info = paste(m, "negative entries"))
    # Certainty-certainty pairs = 1
    expect_true(all(J[cert, cert] == 1), info = paste(m, "cert-cert"))
    # Certainty-other pairs = pik[other]
    for (ci in cert) {
      others <- setdiff(seq_along(pik), ci)
      expect_equal(
        J[ci, others],
        pik[others],
        tolerance = 1e-10,
        info = paste(m, "cert-other for unit", ci)
      )
    }
  }
})

test_that("joint methods work with larger populations", {
  set.seed(1)
  N <- 50
  n <- 10
  x <- runif(N)
  pik <- n * x / sum(x)
  hits <- expected_hits(x, n = n)

  pikl_cps <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  pikl_brewer <- joint_inclusion_prob(unequal_prob_wor(pik, method = "brewer"))
  pikl_sys <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))
  pikl_chromy <- joint_expected_hits(unequal_prob_wr(hits, method = "chromy"))

  expect_equal(dim(pikl_cps), c(N, N))
  expect_equal(dim(pikl_brewer), c(N, N))
  expect_equal(dim(pikl_sys), c(N, N))
  expect_equal(dim(pikl_chromy), c(N, N))

  expect_equal(pikl_cps, t(pikl_cps))
  expect_equal(pikl_brewer, t(pikl_brewer))
  expect_equal(pikl_sys, t(pikl_sys))
  expect_equal(pikl_chromy, t(pikl_chromy))
})


test_that("joint_inclusion_prob for srs with n=1 returns diag matrix", {
  set.seed(1)
  s <- equal_prob_wor(5, 1)
  J <- joint_inclusion_prob(s)
  expect_equal(dim(J), c(5, 5))
  # off-diagonal must be zero when n<2
  offdiag <- J
  diag(offdiag) <- 0
  expect_equal(sum(offdiag), 0)
  expect_equal(diag(J), rep(1 / 5, 5))
})

test_that("joint_inclusion_prob srs sampled_only with n=1", {
  set.seed(1)
  s <- equal_prob_wor(5, 1)
  J <- joint_inclusion_prob(s, sampled_only = TRUE)
  expect_equal(dim(J), c(1, 1))
  expect_equal(as.numeric(J), 1 / 5)
})

test_that("sampled_only returns n x n for CPS matching full[s,s]", {
  pik <- tille_pik
  s <- unequal_prob_wor(pik, method = "cps")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only CPS matches full[s,s] for larger N", {
  set.seed(1)
  N <- 100
  n <- 10
  pik <- inclusion_prob(runif(N), n = n)
  s <- unequal_prob_wor(pik, method = "cps")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only CPS handles certainty units", {
  pik <- c(1, 0.2, 0.3, 0.5, 1)
  s <- unequal_prob_wor(pik, method = "cps")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only CPS handles equal-pik case", {
  N <- 20
  n <- 6
  pik <- rep(n / N, N)
  s <- unequal_prob_wor(pik, method = "cps")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only returns n x n for systematic matching full[s,s]", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "systematic")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only systematic matches full[s,s] for larger N", {
  set.seed(123)
  N <- 100
  n <- 10
  pik <- inclusion_prob(runif(N), n = n)
  s <- unequal_prob_wor(pik, method = "systematic")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only systematic handles certainty units", {
  pik <- c(1, 0.2, 0.3, 0.5, 1)
  s <- unequal_prob_wor(pik, method = "systematic")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only returns n x n for HE methods matching full[s,s]", {
  set.seed(1)
  N <- 50
  n <- 10
  pik <- inclusion_prob(runif(N), n = n)

  for (method in c("brewer", "sps", "pareto")) {
    s <- unequal_prob_wor(pik, method = method)
    full <- joint_inclusion_prob(s)
    sub <- joint_inclusion_prob(s, sampled_only = TRUE)

    idx <- s$sample
    expect_equal(
      dim(sub),
      c(length(idx), length(idx)),
      info = paste("dim for", method)
    )
    expect_equal(
      unname(sub),
      full[idx, idx, drop = FALSE],
      tolerance = 1e-10,
      info = paste("values for", method)
    )
  }
})

test_that("sampled_only returns n x n for Poisson matching full[s,s]", {
  set.seed(1)
  pik <- c(0.5, 0.6, 0.7, 0.8, 0.9)
  s <- unequal_prob_wor(pik, method = "poisson")
  # Ensure at least 2 sampled units for meaningful test
  while (length(s$sample) < 2) {
    s <- unequal_prob_wor(pik, method = "poisson")
  }
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only returns n x n for SRS WOR matching full[s,s]", {
  s <- equal_prob_wor(10, 3)
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(3, 3))
  expect_equal(unname(sub), full[idx, idx])
})

test_that("sampled_only returns n x n for Bernoulli matching full[s,s]", {
  set.seed(2)
  s <- equal_prob_wor(10, 3, method = "bernoulli")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx])
})

test_that("sampled_only errors for batch WOR designs", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "cps", nrep = 3)
  expect_error(
    joint_inclusion_prob(s, sampled_only = TRUE),
    "not supported for batch"
  )
})

test_that("sampled_only errors for random-size batch WOR designs", {
  pik <- c(0.3, 0.3, 0.4)
  s <- unequal_prob_wor(pik, method = "poisson", nrep = 3)
  expect_error(
    joint_inclusion_prob(s, sampled_only = TRUE),
    "not supported for batch"
  )
})

test_that("sampled_only gives the same marginal defect warning for HE", {
  # This pik vector triggers the marginal defect warning. The sampled-only
  # route skipped it until the row sums were computed without the full
  # matrix; both routes now warn on the same designs.
  pik_skewed <- c(
    0.190194,
    0.702073,
    0.168549,
    0.026420,
    0.441842,
    0.304860,
    0.109806,
    0.056256
  )
  # sps, not brewer: Brewer's method with two draws has exact joint
  # probabilities, and these frames sum to 2; sps keeps the approximation
  s <- unequal_prob_wor(pik_skewed, method = "sps")
  expect_warning(joint_inclusion_prob(s), "marginal defect")
  expect_warning(
    joint_inclusion_prob(s, sampled_only = TRUE),
    class = "sondage_warning_high_entropy_defect"
  )
})

test_that("sampled_only works with HE certainty units", {
  pik <- c(1, 0.5, 0.5, 1)
  s <- unequal_prob_wor(pik, method = "brewer")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(
    unname(sub),
    full[idx, idx, drop = FALSE],
    tolerance = 1e-10
  )
})

test_that("N > 10K error suggests sampled_only", {
  pik <- rep(0.5, 10001)
  expect_error(
    joint_inclusion_prob(unequal_prob_wor(pik, method = "poisson")),
    "sampled_only = TRUE"
  )
})

test_that("sampled_only CPS with n=1 returns diagonal only", {
  pik <- c(0.3, 0.3, 0.4)
  s <- unequal_prob_wor(pik, method = "cps")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only systematic with equal pik matches full[s,s]", {
  N <- 12
  n <- 3
  s <- equal_prob_wor(N, n, method = "systematic")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), full[idx, idx, drop = FALSE])
})

test_that("sampled_only works for all WOR methods at N=500", {
  skip_on_cran()
  set.seed(99)
  N <- 500
  n <- 15
  pik <- inclusion_prob(runif(N), n = n)

  for (method in c("cps", "systematic", "brewer", "sps", "pareto")) {
    s <- unequal_prob_wor(pik, method = method)
    sub <- joint_inclusion_prob(s, sampled_only = TRUE)

    idx <- s$sample
    expect_equal(
      dim(sub),
      c(length(idx), length(idx)),
      info = paste("dim for", method)
    )
    expect_equal(sub, t(sub), info = paste("symmetry for", method))
    expect_equal(
      unname(diag(sub)),
      pik[idx],
      tolerance = 1e-8,
      info = paste("diagonal for", method)
    )
    expect_true(all(sub >= -1e-10), info = paste("non-negative for", method))
  }
})

test_that("sampled_only supports N > 10K for CPS", {
  N <- 10001
  n <- 5
  pik <- rep(n / N, N)
  s <- unequal_prob_wor(pik, method = "cps")

  expect_error(joint_inclusion_prob(s), "sampled_only = TRUE")
  sub <- expect_no_error(joint_inclusion_prob(s, sampled_only = TRUE))

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(diag(sub)), pik[idx], tolerance = 1e-10)
})

test_that("sampled_only supports N > 10K for systematic", {
  set.seed(321)
  N <- 10001
  n <- 5
  pik <- inclusion_prob(runif(N), n = n)
  s <- unequal_prob_wor(pik, method = "systematic")

  expect_error(joint_inclusion_prob(s), "sampled_only = TRUE")
  sub <- expect_no_error(joint_inclusion_prob(s, sampled_only = TRUE))

  idx <- s$sample
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(diag(sub)), pik[idx], tolerance = 1e-10)
})

test_that("sampled_only sampling_cov end-to-end for all methods", {
  set.seed(7)
  N <- 50
  n <- 8
  pik <- inclusion_prob(runif(N), n = n)

  for (method in c("cps", "systematic", "brewer")) {
    s <- unequal_prob_wor(pik, method = method)
    full_cov <- sampling_cov(s)
    sub_cov <- sampling_cov(s, sampled_only = TRUE)

    idx <- s$sample
    expect_equal(
      dim(sub_cov),
      c(length(idx), length(idx)),
      info = paste("dim for", method)
    )
    expect_equal(
      unname(sub_cov),
      full_cov[idx, idx, drop = FALSE],
      tolerance = 1e-10,
      info = paste("values for", method)
    )
  }
})


## CPS JIP equal/near-equal weight regression

test_that("cps jip is exact for equal-pik case", {
  N <- 20
  n <- 6
  pik <- rep(n / N, N)

  s <- unequal_prob_wor(pik, method = "cps")
  J <- joint_inclusion_prob(s)

  # Known exact off-diagonal for equal-pi fixed-size (SRS)
  target <- n * (n - 1) / (N * (N - 1))
  offdiag <- J[row(J) != col(J)]
  expect_equal(offdiag, rep(target, N * (N - 1)), tolerance = 1e-10)

  # Diagonal = pik
  expect_equal(diag(J), pik, tolerance = 1e-14)
})

test_that("cps jip satisfies row-sum identity for equal-pik", {
  N <- 20
  n <- 6
  pik <- rep(n / N, N)

  J <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))

  # Fixed-size identity: sum_{j != i} pi_ij = (n-1) * pi_i
  for (i in seq_len(N)) {
    row_sum <- sum(J[i, ]) - J[i, i]
    expect_equal(row_sum, (n - 1) * pik[i], tolerance = 1e-10)
  }
})

test_that("cps jip is exact for certainty + equal valid units", {
  # 2 certainty units + 8 equal valid units
  N <- 10
  pik <- c(1.0, 1.0, rep(3 / 8, 8))

  s <- unequal_prob_wor(pik, method = "cps")
  J <- joint_inclusion_prob(s)

  # Certainty-certainty: 1.0

  expect_equal(J[1, 2], 1.0, tolerance = 1e-14)
  # Certainty-valid: pik[valid]
  for (i in 3:10) {
    expect_equal(J[1, i], pik[i], tolerance = 1e-14)
    expect_equal(J[2, i], pik[i], tolerance = 1e-14)
  }

  # Valid-valid off-diagonal: n_valid*(n_valid-1)/(N_valid*(N_valid-1))
  N_valid <- 8
  n_valid <- 3 # sum(pik[3:10])
  target <- n_valid * (n_valid - 1) / (N_valid * (N_valid - 1))
  for (i in 3:9) {
    for (j in (i + 1):10) {
      expect_equal(J[i, j], target, tolerance = 1e-10)
    }
  }
})

test_that("cps jip row-sum identity holds for skewed pik", {
  # Non-equal pik - verify the fix doesn't break the general case
  pik <- tille_pik
  J <- joint_inclusion_prob(unequal_prob_wor(pik, method = "cps"))
  n <- sum(pik)

  for (i in seq_along(pik)) {
    row_sum <- sum(J[i, ]) - J[i, i]
    expect_equal(row_sum, (n - 1) * pik[i], tolerance = 1e-5)
  }
})

test_that("sampling_cov.wor with weighted=TRUE returns NA on diagonal for zero-pik units", {
  # Regression for the diag(m) <- 1-pik override that was clobbering NAs.
  pik <- c(0, 0.3, 0.5, 0.7, 0)
  s <- unequal_prob_wor(pik, method = "poisson")
  cv <- sampling_cov(s, weighted = TRUE)
  # Zero-pik units should have NA on the diagonal (SYG check is undefined)
  expect_true(is.na(cv[1, 1]))
  expect_true(is.na(cv[5, 5]))
  # Non-zero entries on the diagonal match 1 - pik
  expect_equal(cv[2, 2], 1 - 0.3)
  expect_equal(cv[3, 3], 1 - 0.5)
  expect_equal(cv[4, 4], 1 - 0.7)
})

test_that("sampling_cov.wor with weighted=FALSE handles zero-pik units cleanly", {
  # The non-weighted path was never buggy; pin this behavior too.
  pik <- c(0, 0.3, 0.5, 0.7, 0)
  s <- unequal_prob_wor(pik, method = "poisson")
  cv <- sampling_cov(s)
  expect_equal(cv[1, ], rep(0, 5))
  expect_equal(cv[, 5], rep(0, 5))
})

test_that("sampling_cov.wr with weighted=TRUE returns NA on diagonal for zero-hits units", {
  # Parallel to the WOR fix: the WR path already does the right thing via
  # ifelse(d == 0, NA_real_, ...), but we pin the behavior to lock
  # future WOR/WR symmetry.
  hits <- c(0, 1.5, 2.0, 0, 1.5) # sum = 5
  s <- unequal_prob_wr(hits, method = "multinomial")
  cv <- sampling_cov(s, weighted = TRUE)
  expect_true(is.na(cv[1, 1]))
  expect_true(is.na(cv[4, 4]))
  expect_false(is.na(cv[2, 2]))
  expect_false(is.na(cv[3, 3]))
})

## CPS joint probabilities with near-equal odds

# Exact CPS on the working odds w by enumeration of all samples.
cps_enum <- function(w, n) {
  S <- utils::combn(length(w), n)
  lw <- apply(S, 2, function(s) sum(log(w[s])))
  pr <- exp(lw - max(lw))
  pr <- pr / sum(pr)
  J <- matrix(0, length(w), length(w))
  for (k in seq_len(ncol(S))) {
    s <- S[, k]
    J[s, s] <- J[s, s] + pr[k]
  }
  J
}

# Exact joint probabilities of pik from the calibrated odds the package uses.
cps_exact_jip <- function(pik) {
  d <- .Call(C_cps_design, as.double(pik))
  v <- pik > 0 & pik < 1
  pv <- pik[v]
  Jw <- cps_enum(d$w, d$n_work)
  # The law of the calibrated design, marginals included: in the
  # complement design a unit is drawn when the working design leaves it
  # out
  r <- as.numeric(pik >= 1)
  r[v] <- if (d$use_complement) 1 - diag(Jw) else diag(Jw)
  J <- outer(r, r)
  J[v, v] <- if (d$use_complement) outer(r[v], r[v], "+") - 1 + Jw else Jw
  diag(J) <- r
  J
}

test_that("CPS joint probabilities are exact for near-equal odds", {
  # Aires' identity with the target pik divided the calibration residue by
  # the gap between the odds: 4e-5 at a spread of 1e-7.
  for (base in c(0.4, 0.7)) {
    for (sp in 10^c(-12, -9, -7, -6, -5, -3)) {
      p <- base + sp * seq(-4.5, 4.5)
      s <- unequal_prob_wor(p, method = "cps")
      J <- joint_inclusion_prob(s)
      L <- cps_exact_jip(p)
      # Pairs to 1e-10: Aires' identity loses DBL_EPSILON over the
      # relative gap of the odds, 2e-11 just above the gap where the
      # subtraction-free form takes over. The diagonal has no such loss.
      expect_lt(max(abs(J - L)), 1e-10)
      expect_lt(max(abs(diag(J) - diag(L))), 1e-13)
      expect_lt(max(abs(diag(J) - p)), 1e-9)
      s$sample <- c(2L, 5L, 9L)
      expect_identical(
        unname(joint_inclusion_prob(s, sampled_only = TRUE)),
        unname(J[c(2, 5, 9), c(2, 5, 9)])
      )
    }
  }
})

test_that("the review's near-equal CPS example satisfies the fixed-size identities", {
  p <- 0.4 + 1e-7 * seq(-4.5, 4.5)
  s <- unequal_prob_wor(p, method = "cps")
  J <- joint_inclusion_prob(s)
  expect_lt(max(abs(rowSums(J) - 4 * p)), 1e-9)
  D <- sampling_cov(s)
  expect_lt(abs(sum(D)), 1e-12)
  expect_gt(min(eigen(D, symmetric = TRUE, only.values = TRUE)$values), -1e-12)
})

test_that("CPS joint probabilities mix exact ties, near ties and fixed units", {
  p <- c(
    rep(0.3, 4),
    rep(0.3 + 1e-7, 3),
    0.3 + 2e-6,
    0.5,
    0.1 + 1e-9,
    0.1,
    1,
    0
  )
  p[9] <- p[9] + (round(sum(p)) - sum(p))
  J <- joint_inclusion_prob(unequal_prob_wor(p, method = "cps"))
  Jex <- cps_exact_jip(p)
  Jex[13, ] <- 0
  Jex[, 13] <- 0
  Jex[13, 13] <- 0
  expect_lt(max(abs(J - Jex)), 1e-10)
})

test_that("near-equal CPS joint probabilities stay fast", {
  # One exact recurrence per near pair took 12.5 s here.
  skip_on_cran()
  set.seed(1)
  N <- 800
  p <- rep(0.4, N) + 1e-7 * (runif(N) - 0.5)
  p <- p * 320 / sum(p)
  s <- unequal_prob_wor(p, method = "cps")
  elapsed <- system.time(J <- joint_inclusion_prob(s))[["elapsed"]]
  expect_lt(elapsed, 2)
  expect_lt(max(abs(rowSums(J) - 320 * p)), 1e-8)
})
