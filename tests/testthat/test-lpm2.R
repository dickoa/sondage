# Local pivotal method 2 (Grafström, Lundström & Schelin, 2012)

test_that("lpm2 returns sondage_sample object", {
  set.seed(1)
  pik <- c(0.2, 0.4, 0.6, 0.8)
  z <- matrix(runif(8), ncol = 2)
  s <- balanced_wor(pik, spread = z, method = "lpm2")
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wor")
  expect_s3_class(s, "unequal_prob")
  expect_s3_class(s, "balanced")
  expect_equal(s$method, "lpm2")
  expect_equal(s$n, 2L)
  expect_equal(s$N, 4L)
  expect_equal(s$pik, pik)
  expect_true(s$fixed_size)
})

test_that("lpm2 draws fixed-size samples of distinct in-range indices", {
  set.seed(2)
  N <- 50
  pik <- rep(0.2, N)
  z <- matrix(runif(2 * N), ncol = 2)
  for (i in 1:20) {
    idx <- balanced_wor(pik, spread = z, method = "lpm2")$sample
    expect_length(idx, 10)
    expect_true(all(idx >= 1 & idx <= N))
    expect_equal(anyDuplicated(idx), 0L)
    expect_false(is.unsorted(idx))
  }
})

test_that("lpm2 is reproducible with set.seed", {
  pik <- c(0.2, 0.3, 0.5, 0.6, 0.4)
  z <- matrix(seq_len(10) / 10, ncol = 2)

  set.seed(999)
  idx1 <- balanced_wor(pik, spread = z, method = "lpm2")$sample
  set.seed(999)
  idx2 <- balanced_wor(pik, spread = z, method = "lpm2")$sample

  expect_identical(idx1, idx2)
})

test_that("lpm2 respects first-order inclusion probabilities", {
  set.seed(42)
  pik <- c(0.2, 0.25, 0.35, 0.4, 0.5, 0.5, 0.55, 0.65, 0.7, 0.9)
  z <- matrix(c(pik, runif(20)), ncol = 3)
  nrep <- 10000
  s <- balanced_wor(pik, spread = z, method = "lpm2", nrep = nrep)
  emp <- tabulate(as.integer(s$sample), nbins = 10) / nrep
  # 4 x binomial SE at p = 0.5, nrep = 10000
  expect_true(max(abs(emp - pik)) < 0.02)
})

test_that("lpm2 respects marginals on tie-heavy grid coordinates", {
  # Integer grid: exact distance ties everywhere; requires random
  # tie-breaking for E(s) = pik to hold.
  set.seed(43)
  N <- 25
  z <- as.matrix(expand.grid(x = 1:5, y = 1:5))
  storage.mode(z) <- "double"
  pik <- rep(0.2, N)
  nrep <- 5000
  s <- balanced_wor(pik, spread = z, method = "lpm2", nrep = nrep)
  emp <- tabulate(as.integer(s$sample), nbins = N) / nrep
  expect_true(max(abs(emp - pik)) < 0.03)
})

test_that("lpm2 spreads: coincident pairs yield exactly one unit each", {
  # K far-apart locations, two units at each, pik = 0.5: while both
  # units of a pair are undecided each is the other's nearest
  # neighbor, so the first pivotal step touching a pair resolves it
  # to exactly one selected unit.
  set.seed(44)
  K <- 10
  centers <- cbind(10 * (1:K), 10 * (1:K))
  z <- centers[rep(1:K, each = 2), ]
  pik <- rep(0.5, 2 * K)
  for (i in 1:20) {
    idx <- balanced_wor(pik, spread = z, method = "lpm2")$sample
    pair_of <- (idx + 1L) %/% 2L
    expect_length(idx, K)
    expect_equal(sort(pair_of), 1:K)
  }
})

test_that("lpm2 finds the coincident partner in every replicate", {
  # 200 random locations with two units each, so the neighbor search
  # works on a tree several levels deep. A wrong nearest neighbor, or a
  # tree not reset between replicates, would select both or neither
  # unit of some pair. Two columns use the k-d tree; padding to nine
  # columns with zeros keeps the distances and uses the linear scan.
  set.seed(46)
  K <- 200
  centers <- matrix(runif(2 * K), ncol = 2)
  z2 <- centers[rep(seq_len(K), each = 2), ]
  z9 <- cbind(z2, matrix(0, 2 * K, 7))
  pik <- rep(0.5, 2 * K)
  for (z in list(z2, z9)) {
    s <- balanced_wor(pik, spread = z, method = "lpm2", nrep = 20)$sample
    for (j in seq_len(ncol(s))) {
      expect_equal(sort((s[, j] + 1L) %/% 2L), seq_len(K))
    }
  }
})

test_that("lpm2 tree and linear scan give the same sample", {
  # Without exact distance ties both searches find the same neighbor and
  # consume the same random numbers, so a seed must give the same sample.
  # Marginal checks cannot see a search that returns a farther unit, since
  # the pivotal step keeps E(s) = pik for any partner. Padding with zero
  # columns keeps the distances and moves the search to the linear scan.
  set.seed(48)
  N <- 400
  pik <- inclusion_prob(runif(N), 40)
  pad <- function(z) cbind(z, matrix(0, N, 9 - ncol(z)))
  for (d in c(2, 6)) {
    z <- matrix(runif(d * N), ncol = d)
    for (seed in 1:5) {
      set.seed(seed)
      a <- balanced_wor(pik, spread = z, method = "lpm2")$sample
      set.seed(seed)
      b <- balanced_wor(pik, spread = pad(z), method = "lpm2")$sample
      expect_identical(a, b)
    }
    set.seed(9)
    a <- balanced_wor(pik, spread = z, method = "lpm2", nrep = 10)$sample
    set.seed(9)
    b <- balanced_wor(pik, spread = pad(z), method = "lpm2", nrep = 10)$sample
    expect_identical(a, b)
  }
})

test_that("lpm2 respects marginals on a large tie-heavy grid", {
  # 400 grid points: exact ties at every scale of a multi-level tree.
  set.seed(47)
  z <- as.matrix(expand.grid(x = 1:20, y = 1:20))
  storage.mode(z) <- "double"
  pik <- rep(0.2, 400)
  nrep <- 4000
  s <- balanced_wor(pik, spread = z, method = "lpm2", nrep = nrep)
  emp <- tabulate(as.integer(s$sample), nbins = 400) / nrep
  expect_true(max(abs(emp - pik)) < 0.03)
})

test_that("lpm2 is better spread than srs on random coordinates", {
  set.seed(45)
  N <- 100
  z <- matrix(runif(2 * N), ncol = 2)
  pik <- rep(0.2, N)
  nn_dist <- function(idx) {
    d <- as.matrix(dist(z[idx, ]))
    diag(d) <- Inf
    mean(apply(d, 1, min))
  }
  lpm <- mean(replicate(
    30,
    nn_dist(
      balanced_wor(pik, spread = z, method = "lpm2")$sample
    )
  ))
  srs <- mean(replicate(30, nn_dist(sample.int(N, 20))))
  expect_gt(lpm, srs)
})

test_that("lpm2 passes exact 0 and 1 pik through", {
  set.seed(46)
  pik <- c(1, 0, rep(0.5, 8))
  z <- matrix(runif(20), ncol = 2)
  for (i in 1:10) {
    idx <- balanced_wor(pik, spread = z, method = "lpm2")$sample
    expect_true(1L %in% idx)
    expect_false(2L %in% idx)
    expect_length(idx, 5)
  }
})

test_that("lpm2 works when all units are pre-resolved", {
  z <- matrix(1:6 / 6, ncol = 2)
  s <- balanced_wor(c(1, 0, 1), spread = z, method = "lpm2")
  expect_identical(s$sample, c(1L, 3L))
})

test_that("lpm2 works with a single spread column and vector input", {
  set.seed(47)
  pik <- rep(0.5, 6)
  # .check_cube_aux coerces a vector to a one-column matrix
  s <- balanced_wor(pik, spread = as.double(1:6), method = "lpm2")
  expect_length(s$sample, 3)
})

test_that("lpm2 nrep returns matrix with valid fixed-size columns", {
  set.seed(48)
  N <- 20
  pik <- rep(0.25, N)
  z <- matrix(runif(2 * N), ncol = 2)
  s <- balanced_wor(pik, spread = z, method = "lpm2", nrep = 25)
  expect_true(is.matrix(s$sample))
  expect_equal(dim(s$sample), c(5L, 25L))
  for (j in 1:25) {
    col <- s$sample[, j]
    expect_true(all(col >= 1 & col <= N))
    expect_equal(anyDuplicated(col), 0L)
  }
})

test_that("lpm2 nrep is reproducible with set.seed", {
  pik <- rep(0.5, 10)
  z <- matrix(seq_len(20), ncol = 2)
  set.seed(50)
  m1 <- balanced_wor(pik, spread = z, method = "lpm2", nrep = 5)$sample
  set.seed(50)
  m2 <- balanced_wor(pik, spread = z, method = "lpm2", nrep = 5)$sample
  expect_identical(m1, m2)
})

test_that("lpm2 rejects aux, strata, and bounds", {
  pik <- rep(0.5, 10)
  z <- matrix(runif(20), ncol = 2)
  expect_error(
    balanced_wor(pik, aux = matrix(1, 10), spread = z, method = "lpm2"),
    "does not use auxiliary balancing variables"
  )
  expect_error(
    balanced_wor(pik, strata = rep(1:2, 5), spread = z, method = "lpm2"),
    "does not support 'strata'"
  )
  expect_error(
    balanced_wor(
      pik,
      spread = z,
      bounds = list(B = matrix(1, 10), lower = 0, upper = 5),
      method = "lpm2"
    ),
    "'bounds' is only supported by the built-in \"cube\" method"
  )
})

test_that("lpm2 requires spread", {
  expect_error(
    balanced_wor(rep(0.5, 10), method = "lpm2"),
    "method 'lpm2' requires 'spread'"
  )
})

test_that("cube spread error points to lpm2", {
  expect_error(
    balanced_wor(rep(0.5, 10), spread = matrix(runif(20), ncol = 2)),
    "use method = \"lpm2\", method = \"scps\", or a method registered"
  )
})

test_that("lpm2 validates spread", {
  pik <- rep(0.5, 10)
  expect_error(
    balanced_wor(pik, spread = matrix(runif(8), ncol = 2), method = "lpm2"),
    "nrow\\(spread\\) = 4 does not match length\\(pik\\) = 10"
  )
  z_na <- matrix(runif(20), ncol = 2)
  z_na[3, 1] <- NA
  expect_error(
    balanced_wor(pik, spread = z_na, method = "lpm2"),
    "spread must not contain NA, NaN, or Inf"
  )
  expect_error(
    balanced_wor(pik, spread = matrix(numeric(0), nrow = 10), method = "lpm2"),
    "'spread' must have at least one column"
  )
})

test_that("lpm2 rejects pik within eps of the boundaries", {
  z <- matrix(runif(8), ncol = 2)
  expect_error(
    balanced_wor(c(1e-12, 0.5, 0.5, 1 - 1e-12), spread = z, method = "lpm2"),
    "exactly 0 or exactly 1"
  )
  # and accepts them with a smaller eps
  set.seed(51)
  s <- balanced_wor(
    c(1e-12, 0.5, 0.5, 1 - 1e-12),
    spread = z,
    method = "lpm2",
    eps = 1e-14
  )
  expect_length(s$sample, 2)
})

test_that("lpm2 validates eps", {
  pik <- rep(0.5, 4)
  z <- matrix(runif(8), ncol = 2)
  expect_error(
    balanced_wor(pik, spread = z, method = "lpm2", eps = 0.7),
    "eps"
  )
  expect_error(
    balanced_wor(pik, spread = z, method = "lpm2", eps = c(0.1, 0.2)),
    "eps"
  )
})

test_that("print works for lpm2 objects", {
  set.seed(52)
  pik <- rep(0.5, 10)
  z <- matrix(runif(20), ncol = 2)
  s <- balanced_wor(pik, spread = z, method = "lpm2")
  expect_output(print(s), "Balanced WOR \\[lpm2\\]")
  expect_output(print(s), "n=5, N=10")
})

test_that("method_spec reports lpm2 capabilities", {
  spec <- method_spec("lpm2")
  expect_equal(spec$type, "balanced_wor")
  expect_true(spec$fixed_size)
  # A spread design, which a local-mean variance form describes
  expect_equal(spec$variance_family, "spatial")
  expect_false(spec$supports_prn)
  expect_false(spec$supports_aux)
  expect_false(spec$supports_strata)
  expect_true(spec$supports_spread)
})

test_that("lpm2 is a built-in name that cannot be registered", {
  expect_error(
    register_method(
      "lpm2",
      type = "balanced",
      sample_fn = function(pik, n = NULL, aux = NULL, ...) seq_len(n)
    ),
    "'lpm2' is a built-in method and cannot be overridden"
  )
})

test_that("joint_inclusion_prob and sampling_cov error for lpm2", {
  set.seed(53)
  pik <- rep(0.5, 10)
  z <- matrix(runif(20), ncol = 2)
  s <- balanced_wor(pik, spread = z, method = "lpm2")
  expect_error(
    joint_inclusion_prob(s),
    "joint_inclusion_prob not implemented for method 'lpm2'"
  )
  expect_error(
    joint_inclusion_prob(s, sampled_only = TRUE),
    "joint_inclusion_prob not implemented for method 'lpm2'"
  )
  expect_error(sampling_cov(s))
})

test_that("inclusion_prob extracts pik from lpm2 designs", {
  set.seed(54)
  pik <- c(0.2, 0.4, 0.6, 0.8)
  z <- matrix(runif(8), ncol = 2)
  s <- balanced_wor(pik, spread = z, method = "lpm2")
  expect_equal(inclusion_prob(s), pik)
})

test_that("lpm2 handles non-uniform pik summing to 1", {
  set.seed(55)
  pik <- c(0.1, 0.2, 0.3, 0.4)
  z <- matrix(runif(8), ncol = 2)
  nrep <- 5000
  s <- balanced_wor(pik, spread = z, method = "lpm2", nrep = nrep)
  expect_equal(dim(s$sample), c(1L, nrep))
  emp <- tabulate(as.integer(s$sample), nbins = 4) / nrep
  expect_true(max(abs(emp - pik)) < 0.03)
})

## Heavily tied layouts on the tree path

test_that("lpm2 on duplicated points draws an exchangeable sample", {
  # Every unit is at distance 0 from every other, so the design is
  # exchangeable and its pair frequencies are those of SRS.
  skip_on_cran()
  N <- 6
  B <- 20000
  set.seed(5)
  S <- balanced_wor(
    rep(0.5, N),
    spread = matrix(0, N, 2),
    method = "lpm2",
    nrep = B
  )$sample
  H <- apply(S, 2, function(s) tabulate(s, N))
  se1 <- sqrt(0.25 / B)
  expect_true(all(abs(rowMeans(H) - 0.5) < 5 * se1))
  P <- tcrossprod(H) / B
  srs <- 3 * 2 / (6 * 5)
  se2 <- sqrt(srs * (1 - srs) / B)
  expect_true(all(abs(P[row(P) != col(P)] - srs) < 5 * se2))
})

test_that("lpm2 handles thousands of duplicated points on the tree path", {
  # Sorting the tied neighbors made this take about 2 s at N = 4000.
  skip_on_cran()
  N <- 4000
  set.seed(1)
  elapsed <- system.time(
    s <- balanced_wor(rep(0.25, N), spread = matrix(0, N, 1), method = "lpm2")
  )[["elapsed"]]
  expect_length(s$sample, 1000L)
  expect_false(anyDuplicated(s$sample) > 0)
  expect_lt(elapsed, 1)
})

## The fixed size at a large boundary tolerance
##
## A value within eps of 0 or 1 is set to that number, which moves up to
## eps of mass. The last unit left carried the sum of those moves and was
## drawn as a Bernoulli on it, so the size was missed with that chance:
## 2 draws in 50 at eps = 1e-6 and N = 40,000. It now goes to the nearer
## boundary, which completes the size while the moves sum to less than
## one half.

test_that("lpm2 keeps its size at the largest eps on a large frame", {
  skip_on_cran()
  # Dyadic, so the sum is exact: 2^15 - 1 units just above 0.5
  N <- 2^15
  d <- 2^-21
  pik <- c(rep(0.5 + d, N - 1), 0.5 - (N - 1) * d)
  expect_identical(sum(pik), N / 2)
  expect_identical(sum(pik), Reduce(`+`, pik))
  z <- cbind(seq_len(N), 0)
  # A batch of 300 failed at its 17th draw; each draw failed alone with
  # chance 0.016
  set.seed(7)
  s <- balanced_wor(pik, spread = z, method = "lpm2", eps = 1e-6, nrep = 300L)
  expect_identical(dim(s$sample), c(as.integer(N / 2), 300L))
  for (i in 1:40) {
    set.seed(i)
    expect_length(
      balanced_wor(pik, spread = z, method = "lpm2", eps = 1e-6)$sample,
      N / 2
    )
  }
})

test_that("seeded lpm2 draws at the default eps are unchanged", {
  # Values drawn before the last unit went to its nearer boundary; the
  # uniform it used is still drawn, so later replicates keep their stream
  pik <- c(rep(0.25, 12), rep(0.5, 4))
  z <- cbind((1:16)^1.5, sqrt(1:16))
  set.seed(11)
  expect_identical(
    balanced_wor(pik, spread = z, method = "lpm2")$sample,
    c(2L, 8L, 11L, 14L, 16L)
  )
  expect_identical(
    balanced_wor(pik, spread = z, method = "lpm2", nrep = 3L)$sample,
    matrix(c(3L, 7L, 13L, 14L, 16L, 1L, 7L, 8L, 13L, 14L, 1L, 6L, 11L, 13L,
             15L), 5L, 3L)
  )
})

test_that("an lpm2 draw of the wrong size is refused with its class", {
  # eps = 0.45 is far beyond the bound. Fifty units at 0.48 sum to 24;
  # each pair makes 0.96, which is set to 1, so every draw has 25 units
  local_mocked_bindings(.walk_eps_max = 0.49, .package = "sondage")
  pik <- rep(0.48, 50)
  z <- cbind(seq_along(pik), 0)
  for (nrep in c(1L, 4L)) {
    set.seed(nrep)
    e <- tryCatch(
      balanced_wor(pik, spread = z, method = "lpm2", eps = 0.45, nrep = nrep),
      error = function(e) e
    )
    expect_s3_class(e, c("sondage_error_invalid_sample", "sondage_error"))
    expect_identical(e$method, "lpm2")
    expect_identical(e$expected, 24L)
    expect_identical(e$realized, 25L)
    expect_identical(e$replicate, if (nrep == 1L) NA_integer_ else 1L)
    expect_match(conditionMessage(e), "25 units, expected 24")
    expect_match(conditionMessage(e), "eps = 0.45")
  }
})
