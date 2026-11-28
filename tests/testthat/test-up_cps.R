test_that("cps returns sondage_sample object", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  s <- unequal_prob_wor(pik, method = "cps")
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wor")
  expect_s3_class(s, "unequal_prob")
  expect_equal(s$method, "cps")
  expect_equal(s$n, 2L)
  expect_equal(s$N, 4L)
  expect_equal(s$pik, pik)
})

test_that("cps returns correct number of indices", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  expect_length(unequal_prob_wor(pik, method = "cps")$sample, 2)
})

test_that("cps indices are in valid range", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  idx <- unequal_prob_wor(pik, method = "cps")$sample
  expect_true(all(idx >= 1 & idx <= 4))
})

test_that("cps has no duplicates", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  idx <- unequal_prob_wor(pik, method = "cps")$sample
  expect_equal(length(unique(idx)), length(idx))
})

test_that("cps achieves correct inclusion probabilities", {
  pik <- c(0.07, 0.17, 0.41, 0.61, 0.83, 0.91)
  N <- length(pik)
  n_sim <- 5000

  set.seed(42)
  counts <- integer(N)
  for (i in 1:n_sim) {
    idx <- unequal_prob_wor(pik, method = "cps")$sample
    counts[idx] <- counts[idx] + 1
  }
  pi_hat <- counts / n_sim

  expect_equal(pi_hat, pik, tolerance = 0.03)
})

test_that("cps handles certainty selections", {
  pik <- c(1.0, 0.5, 0.5)
  set.seed(123)
  for (i in 1:50) {
    idx <- unequal_prob_wor(pik, method = "cps")$sample
    expect_true(1 %in% idx)
  }
})

test_that("cps is reproducible with set.seed", {
  pik <- c(0.2, 0.3, 0.5)

  set.seed(999)
  idx1 <- unequal_prob_wor(pik, method = "cps")$sample
  set.seed(999)
  idx2 <- unequal_prob_wor(pik, method = "cps")$sample

  expect_identical(idx1, idx2)
})

test_that("cps batch mode returns design object with matrix sample", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  s <- unequal_prob_wor(pik, method = "cps", nrep = 100)

  expect_s3_class(s, "sondage_sample")
  expect_true(is.matrix(s$sample))
  expect_equal(nrow(s$sample), 2)
  expect_equal(ncol(s$sample), 100)
  expect_equal(s$pik, pik)
  expect_equal(s$method, "cps")
})

test_that("cps batch achieves correct inclusion probabilities", {
  skip_on_cran()
  pik <- c(0.07, 0.17, 0.41, 0.61, 0.83, 0.91)
  N <- length(pik)

  set.seed(42)
  s <- unequal_prob_wor(pik, method = "cps", nrep = 5000)
  samples <- s$sample

  counts <- integer(N)
  for (j in 1:ncol(samples)) {
    counts[samples[, j]] <- counts[samples[, j]] + 1
  }
  pi_hat <- counts / ncol(samples)

  expect_equal(pi_hat, pik, tolerance = 0.03)
})

test_that("cps batch is faster than loop", {
  skip_on_cran()
  pik <- c(0.07, 0.17, 0.41, 0.61, 0.83, 0.91)
  nrep <- 500

  t_batch <- system.time({
    set.seed(42)
    unequal_prob_wor(pik, method = "cps", nrep = nrep)
  })[3]

  t_loop <- system.time({
    set.seed(42)
    replicate(nrep, unequal_prob_wor(pik, method = "cps")$sample)
  })[3]

  expect_true(t_batch < t_loop / 2 || t_batch < 0.1)
})

test_that("cps works with larger populations", {
  set.seed(123)
  N <- 500
  n <- 100
  pik <- runif(N)
  pik <- pik / sum(pik) * n

  idx <- unequal_prob_wor(pik, method = "cps")$sample
  expect_length(idx, n)
  expect_true(all(idx >= 1 & idx <= N))
})

test_that("cps rejects invalid input", {
  expect_error(unequal_prob_wor(c(0.5, NA, 0.5), method = "cps"),
               "missing values")
  expect_error(unequal_prob_wor(c("a", "b"), method = "cps"), "numeric")
  expect_error(unequal_prob_wor(numeric(0), method = "cps"), "empty")
})

test_that("cps rejects invalid nrep", {
  expect_error(unequal_prob_wor(c(0.5, 0.5), method = "cps", nrep = 0),
               "at least 1")
})

test_that("cps rejects non-integer sum(pik)", {
  expect_error(unequal_prob_wor(c(0.49, 0.49, 0.49), method = "cps"),
               "not close to an integer")
})

test_that("cps batch rejects non-integer sum(pik)", {
  expect_error(
    unequal_prob_wor(c(0.49, 0.49, 0.49), method = "cps", nrep = 2),
    "not close to an integer"
  )
})

test_that("cps rejects slightly non-integer sum(pik)", {
  expect_error(unequal_prob_wor(c(0.501, 0.25, 0.25), method = "cps"),
               "not close to an integer")
})

test_that("cps silently accepts integer sum(pik)", {
  expect_no_error(unequal_prob_wor(c(0.2, 0.4, 0.6, 0.8), method = "cps"))
})

test_that("cps rejects non-integer nrep", {
  expect_error(unequal_prob_wor(c(0.5, 0.5), method = "cps", nrep = 2.9),
               "not close to an integer")
})

test_that("cps rejects Inf nrep", {
  expect_error(unequal_prob_wor(c(0.5, 0.5), method = "cps", nrep = Inf),
               "finite")
})

test_that("cps handles N=1 census", {
  s <- unequal_prob_wor(1.0, method = "cps")
  expect_equal(s$sample, 1L)
})

test_that("cps handles all-certainty pik", {
  s <- unequal_prob_wor(c(1.0, 1.0, 1.0), method = "cps")
  expect_equal(sort(s$sample), 1:3)
})

test_that("unequal_prob_wor dispatches to cps by default", {
  set.seed(42)
  s <- unequal_prob_wor(c(0.2, 0.3, 0.5))
  expect_equal(s$method, "cps")
  expect_s3_class(s, "wor")
})

test_that("cps handles high sampling fraction via complement path", {
  skip_on_cran()
  set.seed(321)

  N <- 400L
  n <- 360L
  pik <- inclusion_prob(rgamma(N, shape = 0.7, rate = 1), n = n)

  # Single draws
  for (i in 1:20) {
    s <- unequal_prob_wor(pik, method = "cps")
    expect_length(s$sample, n)
    expect_true(all(s$sample >= 1L & s$sample <= N))
    expect_false(anyDuplicated(s$sample) > 0)
  }

  # Batch draws
  sb <- unequal_prob_wor(pik, method = "cps", nrep = 100)
  expect_true(is.matrix(sb$sample))
  expect_equal(dim(sb$sample), c(n, 100))
  for (j in 1:100) {
    col <- sb$sample[, j]
    expect_true(all(col >= 1L & col <= N))
    expect_false(anyDuplicated(col) > 0)
  }
})

test_that("cps complement path achieves correct inclusion probs", {
  skip_on_cran()
  set.seed(42)

  N <- 100L
  n <- 80L
  pik <- inclusion_prob(rgamma(N, shape = 0.7, rate = 1), n = n)
  n_sim <- 5000

  counts <- integer(N)
  for (i in 1:n_sim) {
    idx <- unequal_prob_wor(pik, method = "cps")$sample
    counts[idx] <- counts[idx] + 1
  }
  pi_hat <- counts / n_sim

  expect_equal(pi_hat, pik, tolerance = 0.03)
})

test_that("cps complement path is faster for high sampling fractions", {
  skip_on_cran()
  set.seed(123)

  N <- 1000L
  n_high <- 900L
  n_low <- 100L
  pik_high <- inclusion_prob(rgamma(N, shape = 0.7, rate = 1), n = n_high)
  pik_low <- inclusion_prob(rgamma(N, shape = 0.7, rate = 1), n = n_low)

  # High fraction (n=900, complement=100) should be comparable to low (n=100)
  t_high <- system.time({
    set.seed(42)
    unequal_prob_wor(pik_high, method = "cps", nrep = 50)
  })[3]

  t_low <- system.time({
    set.seed(42)
    unequal_prob_wor(pik_low, method = "cps", nrep = 50)
  })[3]

  # High fraction should take at most 3x the time of low (without complement
  # path it would be 9x+ due to O(N*n) DP). Allow generous margin for CI.
  expect_true(t_high < t_low * 4 || t_high < 0.5)
})

test_that("cps stress: repeated medium-large draws do not crash", {
  skip_on_cran()
  set.seed(123)
  N <- 2500L
  n <- 1250L
  pik <- inclusion_prob(rgamma(N, shape = 0.7, rate = 1), n = n)

  # Single draws
  for (i in 1:40) {
    s <- unequal_prob_wor(pik, method = "cps")
    expect_length(s$sample, n)
    expect_true(all(s$sample >= 1L & s$sample <= N))
    expect_false(anyDuplicated(s$sample) > 0)
  }

  # Batch draw
  sb <- unequal_prob_wor(pik, method = "cps", nrep = 40)
  expect_true(is.matrix(sb$sample))
  expect_equal(nrow(sb$sample), n)
  expect_equal(ncol(sb$sample), 40L)
  for (j in 1:40) {
    col <- sb$sample[, j]
    expect_true(all(col >= 1L & col <= N))
    expect_false(anyDuplicated(col) > 0)
  }
})

test_that("CPS near-certainty pik: warning reports the units and the boundary", {
  # Units within 1e-14 of 1 whose exclusions must be balanced by a unit
  # at 1e-20: the sum of pik holds only to rounding, so no design meets
  # every target to the relative tolerance, and the warning names the
  # unit and its target.
  pik <- c(1 - 1e-14, 1 - 1e-14, 1e-20, 2e-14 - 1e-20)
  w <- expect_warning(unequal_prob_wor(pik, method = "cps"),
                      class = "sondage_warning_cps_calibration")
  expect_identical(w$worst_unit, 1L)
  expect_true(w$worst_relative)
  expect_identical(w$near_boundary, 4L)
  expect_match(conditionMessage(w), "unit 1, whose 1 - pik")
  expect_match(conditionMessage(w), "relative tolerance of 1e-06")
  expect_match(conditionMessage(w), "pik within 1e-03 of 0 or 1")
})

test_that("CPS near-certainty pik calibrates on the scale of 1 - pik", {
  # This frame stalled at about 3e-7 and warned while the iteration was
  # additive with a floor at 1e-10. Calibrated on a relative scale near 0
  # and 1, it converges without a warning, and the law enumerated from
  # the stored odds meets each pik and 1 - pik to the relative tolerance.
  pik <- c(0.99999, 0.99998, 1e-05, 2e-05)
  expect_no_warning(unequal_prob_wor(pik, method = "cps"))
  d <- .Call(sondage:::C_cps_design, pik)
  S <- combn(4, 2)
  p <- apply(S, 2, function(s) prod(d$w[s]))
  p <- p / sum(p)
  inc <- vapply(1:4, function(i) sum(p[colSums(S == i) > 0]), 1)
  exc <- vapply(1:4, function(i) sum(p[colSums(S == i) == 0]), 1)
  expect_lt(max(abs(inc[3:4] / pik[3:4] - 1)), 1e-6)
  expect_lt(max(abs(exc[1:2] / (1 - pik[1:2]) - 1)), 1e-6)
})

test_that("CPS near-certainty: realized pik close to the target", {
  # Empirical check that the design is statistically correct even when
  # the warning fires: realized pi_hat should be close to the target.
  set.seed(2026)
  pik <- c(0.99999, 0.99998, 1e-05, 2e-05)
  nsim <- 5000
  hits <- integer(4)
  for (i in seq_len(nsim)) {
    s <- suppressWarnings(unequal_prob_wor(pik, method = "cps"))
    hits[s$sample] <- hits[s$sample] + 1L
  }
  pi_hat <- hits / nsim
  # MC error ~ sqrt(p*(1-p)/n) is at most ~0.007 for n=5000.
  # The non-convergence defect is about 3e-7, far below MC noise.
  expect_lt(max(abs(pi_hat - pik)), 0.02)
})

test_that("CPS with well-spread pik converges silently", {
  # Complement to the near-certainty test: without boundary units,
  # Newton converges in ~15 iter and no warning fires.
  pik <- c(0.2, 0.4, 0.5, 0.6, 0.3)  # sum = 2
  expect_silent(res <- unequal_prob_wor(pik, method = "cps"))
  expect_length(res$sample, 2)
})

test_that("CPS warns only once per call even at max_iter=500", {
  # Convergence cap was bumped from 100 to 500; ensure the warning
  # still fires exactly once and doesn't suppress the sample.
  pik <- c(1 - 1e-14, 1 - 1e-14, 1e-20, 2e-14 - 1e-20)
  w <- capture_warnings(s <- unequal_prob_wor(pik, method = "cps"))
  expect_length(w, 1L)
  expect_match(w, "500 iterations")
  expect_length(s$sample, 2)
})

test_that("CPS calibrates one draw exactly, with no warning", {
  # One draw from two units near 0.5 made the fixed-point step overshoot
  # by about its own size, so calibration never closed.
  for (p in c(0.01, 0.2, 0.45, 0.48, 0.49, 0.499, 0.4999, 0.5, 0.51, 0.9)) {
    expect_no_warning(unequal_prob_wor(c(p, 1 - p), method = "cps"))
  }
  expect_no_warning(unequal_prob_wor(c(0.48, 0.52), method = "cps", nrep = 50))
})

test_that("CPS calibrates n = N - 1 exactly through its complement", {
  expect_no_warning(unequal_prob_wor(c(0.51, 0.5, 0.99), method = "cps"))
  expect_no_warning(
    unequal_prob_wor(c(0.52, 0.49, 0.995, 0.995), method = "cps")
  )
})

test_that("CPS one-draw selection frequency matches its target", {
  pik <- c(0.48148, 0.51852)
  set.seed(7)
  s <- unequal_prob_wor(pik, method = "cps", nrep = 2e5)$sample
  z <- (mean(s[1, ] == 1) - pik[1]) / sqrt(pik[1] * pik[2] / 2e5)
  expect_lt(abs(z), 3)
})

test_that("CPS samples of two or more draws are unchanged by the one-draw path", {
  set.seed(1)
  a <- unequal_prob_wor(c(0.2, 0.4, 0.5, 0.6, 0.3), method = "cps", nrep = 5)
  expect_identical(as.vector(a$sample), c(2L, 5L, 4L, 5L, 3L, 4L, 1L, 5L, 4L, 5L))
  set.seed(2)
  b <- unequal_prob_wor(c(0.15, 0.35, 0.5, 0.65, 0.55, 0.8), method = "cps",
                        nrep = 5)
  expect_identical(
    as.vector(b$sample),
    c(3L, 4L, 6L, 2L, 4L, 6L, 2L, 4L, 6L, 3L, 4L, 5L, 4L, 5L, 6L)
  )
})

## Empty working complement

test_that("cps joints stay in bounds when the working complement is empty", {
  cases <- list(
    c(1 - 1e-12, 1 - 2e-12),
    c(1 - 1e-12, 1 - 2e-12, 1 - 3e-12),
    c(1, 0, 1 - 1e-12, 1 - 2e-12)
  )
  for (pik in cases) {
    s <- unequal_prob_wor(pik, method = "cps")
    J <- joint_inclusion_prob(s)
    sub <- joint_inclusion_prob(s, sampled_only = TRUE)

    # Every valid unit is drawn: the realized marginals and pairs are 1,
    # where the matrix held pik and its Frechet lower bound
    d <- unname(diag(J))
    expect_identical(d, as.numeric(pik > 0))
    expect_true(all(J <= outer(d, d, pmin)))
    expect_true(all(J >= pmax(outer(d, d, "+") - 1, 0)))
    expect_equal(unname(sub), unname(J[s$sample, s$sample]), tolerance = 1e-14)
    expect_equal(
      J,
      joint_inclusion_prob(unequal_prob_wor(pik, method = "sampford")),
      tolerance = 1e-14
    )
  }
})
