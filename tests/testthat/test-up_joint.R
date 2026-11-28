test_that("joint_inclusion_prob.poisson returns correct structure", {
  pik <- c(0.2, 0.5, 0.8)
  s <- unequal_prob_wor(pik, method = "poisson")
  pikl <- joint_inclusion_prob(s)
  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
  expect_equal(pikl, t(pikl))
  expect_equal(diag(pikl), pik)
})

test_that("joint_inclusion_prob.poisson computes pi_i * pi_j off-diagonal", {
  pik <- c(0.2, 0.5, 0.8)
  s <- unequal_prob_wor(pik, method = "poisson")
  pikl <- joint_inclusion_prob(s)
  expect_equal(pikl[1, 2], 0.2 * 0.5)
  expect_equal(pikl[1, 3], 0.2 * 0.8)
  expect_equal(pikl[2, 3], 0.5 * 0.8)
})

test_that("joint_inclusion_prob.poisson does not require integer sum(pik)", {
  pik <- c(0.2, 0.3, 0.4)
  s <- unequal_prob_wor(pik, method = "poisson")
  expect_no_warning(joint_inclusion_prob(s))
})

test_that("joint_inclusion_prob.cps returns symmetric matrix with correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "cps")
  pikl <- joint_inclusion_prob(s)
  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
  expect_equal(pikl, t(pikl), tolerance = 1e-10)
  expect_equal(diag(pikl), pik, tolerance = 1e-10)
})

test_that("joint_inclusion_prob.brewer returns symmetric matrix with correct diagonal", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "brewer")
  pikl <- joint_inclusion_prob(s)
  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
  expect_equal(pikl, t(pikl), tolerance = 1e-10)
  expect_equal(diag(pikl), pik, tolerance = 1e-10)
})

test_that("joint_inclusion_prob.systematic returns symmetric matrix", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "systematic")
  pikl <- joint_inclusion_prob(s)
  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
  expect_equal(pikl, t(pikl), tolerance = 1e-10)
  expect_equal(diag(pikl), pik, tolerance = 1e-10)
})

test_that("joint_inclusion_prob.srs returns known formula", {
  s <- equal_prob_wor(10, 3)
  pikl <- joint_inclusion_prob(s)
  expect_equal(dim(pikl), c(10, 10))
  expect_equal(diag(pikl), rep(3 / 10, 10))
  expect_equal(pikl[1, 2], 3 * 2 / (10 * 9))
})

test_that("joint_inclusion_prob.bernoulli returns p^2 off-diagonal", {
  s <- equal_prob_wor(5, 1.5, method = "bernoulli")
  pikl <- joint_inclusion_prob(s)
  p <- 1.5 / 5
  expect_equal(dim(pikl), c(5, 5))
  expect_equal(diag(pikl), rep(p, 5))
  expect_equal(pikl[1, 2], p * p)
})

test_that("joint_expected_hits.chromy returns matrix of correct size", {
  x <- c(10, 20, 30)
  hits <- expected_hits(x, n = 2)
  s <- unequal_prob_wr(hits, method = "chromy")
  pikl <- joint_expected_hits(s, nsim = 1000)
  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(3, 3))
  expect_equal(pikl, t(pikl), tolerance = 0.05)
})

test_that("joint_expected_hits.chromy rejects non-integer nsim", {
  x <- c(10, 20, 30)
  hits <- expected_hits(x, n = 1)
  s <- unequal_prob_wr(hits, method = "chromy")
  expect_error(joint_expected_hits(s, nsim = 100.7), "not close to an integer")
})

test_that("joint_expected_hits.chromy rejects Inf nsim", {
  x <- c(10, 20, 30)
  hits <- expected_hits(x, n = 1)
  s <- unequal_prob_wr(hits, method = "chromy")
  expect_error(joint_expected_hits(s, nsim = Inf), "finite")
})

test_that("joint_expected_hits.chromy accepts integer-like nsim", {
  x <- c(10, 20, 30)
  hits <- expected_hits(x, n = 2)
  s <- unequal_prob_wr(hits, method = "chromy")
  expect_no_error(joint_expected_hits(s, nsim = 100.0))
})

test_that("joint_expected_hits.multinomial returns correct values", {
  x <- c(10, 20, 30, 40)
  hits <- expected_hits(x, n = 5)
  s <- unequal_prob_wr(hits, method = "multinomial")
  pikl <- joint_expected_hits(s)
  expect_true(is.matrix(pikl))
  expect_equal(dim(pikl), c(4, 4))

  p <- x / sum(x)
  n <- 5
  # Off-diagonal: n*(n-1)*p_i*p_j
  expect_equal(pikl[1, 2], n * (n - 1) * p[1] * p[2])
  # Diagonal: E(n_k^2) = n*p_k*(1-p_k) + (n*p_k)^2
  expect_equal(diag(pikl), n * p * (1 - p) + (n * p)^2)
})

test_that("joint_expected_hits.srs_wr returns correct values", {
  s <- equal_prob_wr(10, 5)
  pikl <- joint_expected_hits(s)
  expect_equal(dim(pikl), c(10, 10))
  p <- 1 / 10
  expect_equal(diag(pikl), rep(5 * p * (1 - p) + (5 * p)^2, 10))
  expect_equal(pikl[1, 2], 5 * 4 * p * p)
})

test_that("sampling_cov.wor returns correct matrix", {
  pik <- c(0.2, 0.3, 0.5)
  s <- unequal_prob_wor(pik, method = "cps")
  delta <- sampling_cov(s)
  pikl <- joint_inclusion_prob(s)

  expect_equal(delta, pikl - outer(pik, pik), tolerance = 1e-10)
  # Diagonal should be pik * (1 - pik)
  expect_equal(diag(delta), pik * (1 - pik), tolerance = 1e-10)
})

test_that("sampling_cov works for all WOR design types", {
  expect_no_error(sampling_cov(equal_prob_wor(10, 3)))
  expect_no_error(sampling_cov(unequal_prob_wor(
    c(0.2, 0.3, 0.5),
    method = "brewer"
  )))
  expect_no_error(sampling_cov(unequal_prob_wor(
    c(0.2, 0.3, 0.5),
    method = "cps"
  )))
  expect_no_error(sampling_cov(unequal_prob_wor(
    c(0.2, 0.3, 0.5),
    method = "systematic"
  )))
  expect_no_error(sampling_cov(unequal_prob_wor(
    c(0.2, 0.3, 0.5),
    method = "poisson"
  )))
})

test_that("sampling_cov works for WR designs", {
  x <- c(10, 20, 30)
  hits <- expected_hits(x, n = 2)
  expect_no_error(sampling_cov(
    unequal_prob_wr(hits, method = "chromy"),
    nsim = 500
  ))
  expect_no_error(sampling_cov(unequal_prob_wr(hits, method = "multinomial")))
  expect_no_error(sampling_cov(equal_prob_wr(10, 3)))
})

test_that("sampling_cov weighted returns correct matrix for WOR", {
  pik <- c(0.2, 0.4, 0.6, 0.8) # n = 2, all pi_ij > 0
  s <- unequal_prob_wor(pik, method = "cps")
  chk <- sampling_cov(s, weighted = TRUE)
  pikl <- joint_inclusion_prob(s)

  # Centered on the diagonal of the joint matrix, the marginals the
  # calibrated design realizes, which meet pik to 1e-9
  d <- diag(pikl)
  expect_lt(max(abs(d - pik)), 1e-9)
  expected <- 1 - outer(d, d) / pikl
  diag(expected) <- 1 - d
  expect_equal(chk, expected, tolerance = 1e-14)
})

test_that("sampling_cov weighted warns and returns NA when pi_ij = 0", {
  pik <- c(0.2, 0.3, 0.5) # n = 1, all off-diagonal pi_ij = 0
  s <- unequal_prob_wor(pik, method = "cps")

  expect_warning(
    chk <- sampling_cov(s, weighted = TRUE),
    "Sen-Yates-Grundy"
  )

  # diagonal is 1 - pik
  expect_equal(diag(chk), 1 - pik)
  # off-diagonal entries are NA
  off_diag <- chk[row(chk) != col(chk)]
  expect_true(all(is.na(off_diag)))
})

test_that("sampling_cov weighted off-diagonal is non-positive for high-entropy designs", {
  pik <- c(0.2, 0.4, 0.6, 0.8) # n = 2

  chk_cps <- sampling_cov(
    unequal_prob_wor(pik, method = "cps"),
    weighted = TRUE
  )
  off_diag <- chk_cps[row(chk_cps) != col(chk_cps)]
  expect_true(all(off_diag <= 1e-10))
  # 1 minus the realized marginals, pik to the calibration tolerance
  expect_lt(max(abs(diag(chk_cps) - (1 - pik))), 1e-9)

  chk_brewer <- sampling_cov(
    unequal_prob_wor(pik, method = "brewer"),
    weighted = TRUE
  )
  off_diag_b <- chk_brewer[row(chk_brewer) != col(chk_brewer)]
  expect_true(all(off_diag_b <= 1e-10))
  expect_equal(diag(chk_brewer), 1 - pik, tolerance = 1e-10)
})

test_that("sampled_only returns correct dims for Chromy", {
  x <- c(10, 20, 30, 40, 50)
  hits <- expected_hits(x, n = 3)
  s <- unequal_prob_wr(hits, method = "chromy")
  full <- joint_expected_hits(s, nsim = 5000)
  sub <- joint_expected_hits(s, sampled_only = TRUE, nsim = 5000)

  idx <- which(s$hits > 0)
  expect_equal(dim(sub), c(length(idx), length(idx)))
  # Values come from same simulation engine, may differ due to RNG state,
  # so just check structure
  expect_equal(sub, t(sub), tolerance = 0.1)
  expect_true(all(diag(sub) > 0))
})

test_that("sampled_only chromy matches full[s,s] with same seed", {
  x <- c(10, 20, 30, 40, 50)
  hits <- expected_hits(x, n = 3)
  s <- unequal_prob_wr(hits, method = "chromy")
  idx <- which(s$hits > 0)

  set.seed(123)
  full <- joint_expected_hits(s, nsim = 5000)

  set.seed(123)
  sub <- joint_expected_hits(s, sampled_only = TRUE, nsim = 5000)

  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), unname(full[idx, idx, drop = FALSE]))
})

test_that("sampled_only returns correct dims and values for multinomial", {
  x <- c(10, 20, 30, 40)
  hits <- expected_hits(x, n = 5)
  s <- unequal_prob_wr(hits, method = "multinomial")
  full <- joint_expected_hits(s)
  sub <- joint_expected_hits(s, sampled_only = TRUE)

  idx <- which(s$hits > 0)
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), unname(full[idx, idx, drop = FALSE]))
})

test_that("sampled_only returns correct dims and values for SRS WR", {
  s <- equal_prob_wr(10, 5)
  full <- joint_expected_hits(s)
  sub <- joint_expected_hits(s, sampled_only = TRUE)

  idx <- which(s$hits > 0)
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(unname(sub), unname(full[idx, idx, drop = FALSE]))
})

test_that("sampled_only errors for batch WR designs", {
  hits <- expected_hits(c(10, 20, 30), n = 2)
  s <- unequal_prob_wr(hits, method = "multinomial", nrep = 3)
  expect_error(
    joint_expected_hits(s, sampled_only = TRUE),
    "not supported for batch"
  )
})

test_that("sampled_only chromy at larger N produces valid submatrix", {
  skip_on_cran()
  set.seed(55)
  N <- 200
  n <- 10
  x <- runif(N)
  hits <- expected_hits(x, n = n)
  s <- unequal_prob_wr(hits, method = "chromy")

  sub <- joint_expected_hits(s, sampled_only = TRUE, nsim = 5000)

  idx <- which(s$hits > 0)
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(sub, t(sub), tolerance = 0.1)
  expect_true(all(diag(sub) > 0))
})

test_that("sampled_only sampling_cov.wr end-to-end for chromy", {
  set.seed(10)
  x <- c(10, 20, 30, 40, 50)
  hits <- expected_hits(x, n = 3)
  s <- unequal_prob_wr(hits, method = "chromy")

  set.seed(123)
  full_cov <- sampling_cov(s, nsim = 5000)
  set.seed(123)
  sub_cov <- sampling_cov(s, sampled_only = TRUE, nsim = 5000)

  idx <- which(s$hits > 0)
  expect_equal(dim(sub_cov), c(length(idx), length(idx)))
  expect_equal(unname(sub_cov), unname(full_cov[idx, idx, drop = FALSE]))
})

test_that("joint queries consistently preserve named population units", {
  pik <- c(north = 0.2, south = 0.4, east = 0.6, west = 0.8)
  s_wor <- unequal_prob_wor(pik, method = "cps")
  full_wor <- joint_inclusion_prob(s_wor)
  sub_wor <- joint_inclusion_prob(s_wor, sampled_only = TRUE)
  selected_wor <- names(pik)[s_wor$sample]

  expect_identical(dimnames(full_wor), list(names(pik), names(pik)))
  expect_identical(dimnames(sub_wor), list(selected_wor, selected_wor))
  expect_identical(
    dimnames(sampling_cov(s_wor, sampled_only = TRUE)),
    list(selected_wor, selected_wor)
  )

  hits <- c(north = 0.2, south = 0.6, east = 1.2, west = 1)
  s_wr <- unequal_prob_wr(hits, method = "chromy")
  selected_wr <- names(hits)[which(s_wr$hits > 0)]

  expect_identical(
    dimnames(joint_expected_hits(s_wr, nsim = 20)),
    list(names(hits), names(hits))
  )
  expect_identical(
    dimnames(joint_expected_hits(s_wr, sampled_only = TRUE, nsim = 20)),
    list(selected_wr, selected_wr)
  )
})

test_that("sampled-only queries label unnamed units with population indices", {
  s <- unequal_prob_wor(c(0.2, 0.4, 0.6, 0.8), method = "cps")
  full <- joint_inclusion_prob(s)
  sub <- joint_inclusion_prob(s, sampled_only = TRUE)
  selected <- as.character(s$sample)

  expect_null(dimnames(full))
  expect_identical(dimnames(sub), list(selected, selected))
})

test_that("sampled_only supports N > 10K for Chromy", {
  N <- 10001
  hits <- c(rep(1, 30), rep(0, N - 30))
  s <- unequal_prob_wr(hits, method = "chromy")

  expect_error(joint_expected_hits(s, nsim = 200), "sampled_only = TRUE")
  sub <- expect_no_error(
    joint_expected_hits(s, sampled_only = TRUE, nsim = 200)
  )

  idx <- which(s$hits > 0)
  expect_equal(dim(sub), c(length(idx), length(idx)))
  expect_equal(sub, t(sub))
  expect_true(all(diag(sub) > 0))
})

test_that("N > 10K error for joint_expected_hits suggests sampled_only", {
  hits <- rep(1, 10001)
  expect_error(
    joint_expected_hits(unequal_prob_wr(hits, method = "multinomial")),
    "sampled_only = TRUE"
  )
})

test_that("sampling_cov.wor with sampled_only matches subset", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  s <- unequal_prob_wor(pik, method = "cps")
  full_cov <- sampling_cov(s)
  sub_cov <- sampling_cov(s, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub_cov), c(length(idx), length(idx)))
  expect_equal(unname(sub_cov), full_cov[idx, idx, drop = FALSE])
})

test_that("sampling_cov.wr with sampled_only matches subset", {
  x <- c(10, 20, 30, 40)
  hits <- expected_hits(x, n = 5)
  s <- unequal_prob_wr(hits, method = "multinomial")
  full_cov <- sampling_cov(s)
  sub_cov <- sampling_cov(s, sampled_only = TRUE)

  idx <- which(s$hits > 0)
  expect_equal(dim(sub_cov), c(length(idx), length(idx)))
  expect_equal(unname(sub_cov), full_cov[idx, idx, drop = FALSE])
})

test_that("sampling_cov.wor weighted with sampled_only matches subset", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  s <- unequal_prob_wor(pik, method = "cps")
  full_cov <- sampling_cov(s, weighted = TRUE)
  sub_cov <- sampling_cov(s, weighted = TRUE, sampled_only = TRUE)

  idx <- s$sample
  expect_equal(dim(sub_cov), c(length(idx), length(idx)))
  expect_equal(unname(sub_cov), full_cov[idx, idx, drop = FALSE])
})
