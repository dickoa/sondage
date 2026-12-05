test_that("srs wor returns sondage_sample object", {
  s <- equal_prob_wor(100, 5)
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wor")
  expect_s3_class(s, "equal_prob")
  expect_equal(s$method, "srs")
  expect_equal(s$n, 5L)
  expect_equal(s$N, 100L)
  expect_equal(s$pik, rep(5 / 100, 100))
})

test_that("srs wor returns correct number of indices", {
  s <- equal_prob_wor(100, 5)
  expect_length(s$sample, 5)
})

test_that("srs wor indices are in valid range", {
  idx <- equal_prob_wor(50, 10)$sample
  expect_true(all(idx >= 1 & idx <= 50))
})

test_that("srs wor has no duplicates", {
  idx <- equal_prob_wor(100, 20)$sample
  expect_equal(length(unique(idx)), 20)
})

test_that("srs wr can have duplicates", {
  set.seed(42)
  idx <- equal_prob_wr(10, 50)$sample
  expect_true(length(unique(idx)) < 50)
})

test_that("srs wr returns correct object", {
  s <- equal_prob_wr(10, 3)
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wr")
  expect_s3_class(s, "equal_prob")
  expect_equal(s$method, "srs")
  expect_equal(s$n, 3L)
  expect_equal(s$N, 10L)
  expect_equal(s$prob, rep(1 / 10, 10))
})

test_that("srs achieves uniform selection", {
  n_sim <- 5000
  N <- 10
  n <- 3

  set.seed(42)
  counts <- integer(N)
  for (i in 1:n_sim) {
    idx <- equal_prob_wor(N, n)$sample
    counts[idx] <- counts[idx] + 1
  }

  expected <- n_sim * n / N
  expect_true(all(abs(counts - expected) < 0.1 * expected))
})

test_that("srs is reproducible with set.seed", {
  set.seed(123)
  idx1 <- equal_prob_wor(100, 5)$sample
  set.seed(123)
  idx2 <- equal_prob_wor(100, 5)$sample
  expect_identical(idx1, idx2)
})

test_that("srs rejects invalid input", {
  expect_error(equal_prob_wor(5, 10), "cannot exceed")
  expect_error(equal_prob_wor(10, -1), "non-negative")
  expect_error(equal_prob_wor(0, 5), "positive")
})

test_that("srs handles edge cases", {
  # A fixed-size design of size 0 is refused, as in unequal_prob_wor()
  expect_error(equal_prob_wor(10, 0), "n = 0")

  idx <- equal_prob_wor(5, 5)$sample
  expect_equal(sort(idx), 1:5)
})

test_that("systematic returns sondage_sample object", {
  s <- equal_prob_wor(100, 5, method = "systematic")
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wor")
  expect_s3_class(s, "equal_prob")
  expect_equal(s$method, "systematic")
})

test_that("systematic returns correct number of indices", {
  expect_length(equal_prob_wor(100, 5, method = "systematic")$sample, 5)
})

test_that("systematic indices are in valid range", {
  idx <- equal_prob_wor(50, 10, method = "systematic")$sample
  expect_true(all(idx >= 1 & idx <= 50))
})

test_that("systematic has no duplicates", {
  idx <- equal_prob_wor(100, 20, method = "systematic")$sample
  expect_equal(length(unique(idx)), 20)
})

test_that("systematic produces evenly spaced indices", {
  idx <- equal_prob_wor(100, 5, method = "systematic")$sample
  diffs <- diff(idx)
  expect_true(all(diffs >= 19 & diffs <= 21))
})

test_that("systematic achieves uniform selection", {
  n_sim <- 5000
  N <- 12
  n <- 3

  set.seed(42)
  counts <- integer(N)
  for (i in 1:n_sim) {
    idx <- equal_prob_wor(N, n, method = "systematic")$sample
    counts[idx] <- counts[idx] + 1
  }

  expected <- n_sim * n / N
  expect_true(all(abs(counts - expected) < 0.15 * expected))
})

test_that("systematic is reproducible with set.seed", {
  set.seed(123)
  idx1 <- equal_prob_wor(100, 5, method = "systematic")$sample
  set.seed(123)
  idx2 <- equal_prob_wor(100, 5, method = "systematic")$sample
  expect_identical(idx1, idx2)
})

test_that("systematic rejects invalid input", {
  expect_error(equal_prob_wor(5, 10, method = "systematic"), "cannot exceed")
  expect_error(equal_prob_wor(10, -1, method = "systematic"), "non-negative")
})

test_that("bernoulli returns sondage_sample object", {
  s <- equal_prob_wor(100, 50, method = "bernoulli")
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wor")
  expect_s3_class(s, "equal_prob")
  expect_equal(s$method, "bernoulli")
  expect_equal(s$pik, rep(0.5, 100))
})

test_that("bernoulli returns indices in valid range", {
  idx <- equal_prob_wor(100, 50, method = "bernoulli")$sample
  expect_true(all(idx >= 1 & idx <= 100))
})

test_that("bernoulli has no duplicates", {
  idx <- equal_prob_wor(100, 50, method = "bernoulli")$sample
  expect_equal(length(unique(idx)), length(idx))
})

test_that("bernoulli achieves correct expected size", {
  n_sim <- 1000
  N <- 100
  n <- 30

  set.seed(42)
  sizes <- replicate(
    n_sim,
    length(equal_prob_wor(N, n, method = "bernoulli")$sample)
  )

  expect_equal(mean(sizes), n, tolerance = 2)
})

test_that("bernoulli achieves correct inclusion probability", {
  n_sim <- 5000
  N <- 20
  n <- 8 # p = 0.4

  set.seed(42)
  counts <- integer(N)
  for (i in 1:n_sim) {
    idx <- equal_prob_wor(N, n, method = "bernoulli")$sample
    counts[idx] <- counts[idx] + 1
  }

  pi_hat <- counts / n_sim
  expect_equal(pi_hat, rep(n / N, N), tolerance = 0.03)
})

test_that("bernoulli is reproducible with set.seed", {
  set.seed(123)
  idx1 <- equal_prob_wor(100, 50, method = "bernoulli")$sample
  set.seed(123)
  idx2 <- equal_prob_wor(100, 50, method = "bernoulli")$sample
  expect_identical(idx1, idx2)
})

test_that("bernoulli handles boundary cases", {
  idx <- equal_prob_wor(100, 0, method = "bernoulli")$sample
  expect_length(idx, 0)

  idx <- equal_prob_wor(100, 100, method = "bernoulli")$sample
  expect_equal(sort(idx), 1:100)
})

test_that("bernoulli rejects invalid input", {
  expect_error(equal_prob_wor(100, -1, method = "bernoulli"), "non-negative")
  expect_error(
    equal_prob_wor(100, 101, method = "bernoulli"),
    "cannot exceed"
  )
})

test_that("bernoulli accepts non-integer n as expected sample size", {
  # Documented behavior: for Bernoulli, n is the expected sample size
  # (not required to be an integer). Lock this so it doesn't regress.
  expect_silent(s <- equal_prob_wor(100, 2.7, method = "bernoulli"))
  expect_equal(s$n, 2.7)
  expect_type(s$n, "double")
})

test_that("srs rejects Inf inputs", {
  expect_error(equal_prob_wor(10, Inf), "finite")
  expect_error(equal_prob_wor(Inf, 3), "finite")
  expect_error(equal_prob_wor(10, -Inf), "finite")
})

test_that("systematic rejects Inf inputs", {
  expect_error(equal_prob_wor(10, Inf, method = "systematic"), "finite")
  expect_error(equal_prob_wor(Inf, 3, method = "systematic"), "finite")
})

test_that("srs rejects NA inputs", {
  expect_error(equal_prob_wor(10, NA_real_), "must not be NA")
  expect_error(equal_prob_wor(10, NA), "must not be NA")
  expect_error(equal_prob_wor(NA_real_, 3), "must not be NA")
  expect_error(equal_prob_wor(NA, 3), "must not be NA")
})

test_that("systematic rejects NA inputs", {
  expect_error(
    equal_prob_wor(10, NA_real_, method = "systematic"),
    "must not be NA"
  )
  expect_error(
    equal_prob_wor(10, NA, method = "systematic"),
    "must not be NA"
  )
  expect_error(
    equal_prob_wor(NA_real_, 3, method = "systematic"),
    "must not be NA"
  )
  expect_error(equal_prob_wor(NA, 3, method = "systematic"), "must not be NA")
})

test_that("bernoulli rejects NA inputs", {
  expect_error(
    equal_prob_wor(100, NA_real_, method = "bernoulli"),
    "must not be NA"
  )
  expect_error(
    equal_prob_wor(100, NA, method = "bernoulli"),
    "must not be NA"
  )
  expect_error(
    equal_prob_wor(NA_real_, 50, method = "bernoulli"),
    "must not be NA"
  )
  expect_error(equal_prob_wor(NA, 50, method = "bernoulli"), "must not be NA")
})

test_that("srs rejects non-integer n", {
  expect_error(equal_prob_wor(10, 2.9), "not close to an integer")
})

test_that("srs rejects non-integer N", {
  expect_error(equal_prob_wor(10.7, 2), "not close to an integer")
})

test_that("srs silently accepts integer-like doubles", {
  expect_no_error(equal_prob_wor(10, 3.0))
  expect_no_error(equal_prob_wor(10.0, 3))
})

test_that("systematic rejects non-integer n", {
  expect_error(
    equal_prob_wor(10, 2.9, method = "systematic"),
    "not close to an integer"
  )
})

test_that("bernoulli rejects non-integer N", {
  expect_error(
    equal_prob_wor(10.7, 5, method = "bernoulli"),
    "not close to an integer"
  )
})

test_that("equal_prob_wor rejects nrep < 1", {
  expect_error(equal_prob_wor(10, 3, nrep = 0), "'nrep' must be at least 1")
})

test_that("equal_prob_wr rejects nrep < 1", {
  expect_error(equal_prob_wr(10, 3, nrep = 0), "'nrep' must be at least 1")
})

test_that("equal_prob_wr with nrep > 1 returns batch sample", {
  set.seed(1)
  s <- equal_prob_wr(20, 5, nrep = 4)
  expect_s3_class(s, "sondage_sample")
  expect_s3_class(s, "wr")
  expect_true(is.matrix(s$sample))
  expect_equal(dim(s$sample), c(5, 4))
  expect_true(is.matrix(s$hits))
  expect_equal(dim(s$hits), c(20, 4))
  expect_equal(s$method, "srs")
})

test_that("equal_prob_wr rejects prn (not supported)", {
  expect_error(
    equal_prob_wr(10, 3, prn = runif(10)),
    "does not support 'prn'"
  )
})

test_that("fixed-size equal-prob designs refuse n = 0, Bernoulli keeps it", {
  # Size 0 was accepted here and refused by the unequal-probability and
  # balanced dispatchers; a random-size design may have expected size 0,
  # as poisson may
  expect_error(equal_prob_wor(10, 0, method = "systematic"), "n = 0")
  expect_error(equal_prob_wr(10, 0), "n = 0")
  expect_error(equal_prob_wor(10, 0, nrep = 3), "n = 0")
  s <- equal_prob_wor(10, 0, method = "bernoulli")
  expect_length(s$sample, 0)
  expect_identical(s$n, 0)
})

test_that("systematic indices stay in 1..N when N / n rounds up", {
  # 1000 / 29 rounds up, so k * 29 exceeds 1000 and a start just below k
  # gave index 1001
  k <- 1000 / 29
  expect_gt(k * 29, 1000)
  idx <- sondage:::.systematic_ep_draw(1000, 29, u = k - 2^-52 * k)
  expect_identical(max(idx), 1000L)
  expect_type(idx, "integer")
  # The start drawn by default is the same runif() call as before
  set.seed(8)
  a <- sondage:::.systematic_ep_draw(50, 7)
  set.seed(8)
  b <- sondage:::.systematic_ep_draw(50, 7, u = runif(1, 0, 50 / 7))
  expect_identical(a, b)
})

## Permanent random numbers

# Oracle for these tests: the definition (the n units with the smallest
# PRNs, ties to the smallest index), written by hand or enumerated

test_that("srs with prn selects the n smallest PRNs", {
  prn <- c(0.52, 0.11, 0.87, 0.30, 0.95, 0.07, 0.64, 0.41)
  # smallest three: 0.07 (unit 6), 0.11 (unit 2), 0.30 (unit 4)
  expect_identical(equal_prob_wor(8, 3, prn = prn)$sample, c(2L, 4L, 6L))
  expect_identical(equal_prob_wor(8, 1, prn = prn)$sample, 6L)
})

test_that("srs with prn breaks ties at the boundary toward the smallest index", {
  prn <- c(0.5, 0.2, 0.5, 0.5, 0.1)
  expect_identical(equal_prob_wor(5, 3, prn = prn)$sample, c(1L, 2L, 5L))
  expect_identical(
    equal_prob_wor(5, 4, prn = prn)$sample,
    c(1L, 2L, 3L, 5L)
  )
})

test_that("srs with prn is the definition on adjacent doubles", {
  # Distinct PRNs one ulp apart, in decreasing index order; the keys
  # u / pik of the sps route tie on these and pick other units
  u <- 0.75 + (5:0) * 2^-53
  expect_false(anyDuplicated(u) > 0)
  expect_identical(equal_prob_wor(6, 4, prn = u)$sample, 3:6)
  u <- 0.625 + (4:0) * 2^-53
  expect_false(anyDuplicated(u) > 0)
  expect_identical(equal_prob_wor(5, 3, prn = u)$sample, 3:5)
})

# All 120 orderings of five distinct PRNs, one per row
prn_orderings <- function() {
  g <- as.matrix(expand.grid(rep(list(1:5), 5)))
  g <- g[apply(g, 1L, function(r) length(unique(r)) == 5L), , drop = FALSE]
  matrix(c(0.1, 0.3, 0.5, 0.7, 0.9)[g], nrow = nrow(g))
}

test_that("srs with prn is SRSWOR over all orderings of the PRNs", {
  u <- prn_orderings()
  expect_identical(nrow(u), 120L)
  keys <- apply(u, 1L, function(r) {
    paste(equal_prob_wor(5, 2, prn = r)$sample, collapse = "-")
  })
  counts <- table(keys)
  expect_setequal(names(counts), combn(5, 2, paste, collapse = "-"))
  expect_true(all(counts == 12L))
})

test_that("srs with prn adds an SRSWOR of the remaining units", {
  u <- prn_orderings()
  first <- apply(u, 1L, function(r) {
    identical(equal_prob_wor(5, 2, prn = r)$sample, 1:2)
  })
  expect_identical(sum(first), 12L)
  added <- apply(u[first, , drop = FALSE], 1L, function(r) {
    paste(setdiff(equal_prob_wor(5, 4, prn = r)$sample, 1:2), collapse = "-")
  })
  counts <- table(added)
  expect_setequal(names(counts), c("3-4", "3-5", "4-5"))
  expect_true(all(counts == 4L))
})

test_that("srs samples drawn with the same prn are nested in n", {
  set.seed(11)
  prn <- runif(30)
  sizes <- c(1L, 2L, 5L, 9L, 17L, 29L, 30L)
  pairs <- 0L
  for (i in seq_along(sizes)[-length(sizes)]) {
    s1 <- equal_prob_wor(30, sizes[i], prn = prn)$sample
    for (n2 in sizes[-seq_len(i)]) {
      s2 <- equal_prob_wor(30, n2, prn = prn)$sample
      expect_true(all(s1 %in% s2))
      pairs <- pairs + 1L
    }
  }
  expect_identical(pairs, 21L)
})

test_that("srs with prn returns the fields of an srs draw", {
  set.seed(12)
  prn <- runif(20)
  s <- equal_prob_wor(20, 5, prn = prn)
  s0 <- equal_prob_wor(20, 5)
  expect_identical(class(s), class(s0))
  expect_identical(names(s), names(s0))
  expect_identical(s$pik, rep(5 / 20, 20))
  expect_identical(s$n, 5L)
  expect_identical(s$N, 20L)
  expect_identical(s$method, "srs")
  expect_true(s$fixed_size)
  expect_type(s$sample, "integer")
  expect_false(is.unsorted(s$sample, strictly = TRUE))
  expect_identical(equal_prob_wor(20, 20, prn = prn)$sample, 1:20)
})

test_that("srs with prn keeps the exact SRS probabilities", {
  set.seed(13)
  prn <- runif(9)
  s <- equal_prob_wor(9, 4, prn = prn)
  expect_equal(inclusion_prob(s), rep(4 / 9, 9), tolerance = 1e-15)
  pikl <- joint_inclusion_prob(s)
  expect_equal(diag(pikl), rep(4 / 9, 9), tolerance = 1e-15)
  off <- pikl[upper.tri(pikl)]
  expect_equal(off, rep(4 * 3 / (9 * 8), length(off)), tolerance = 1e-15)
  expect_identical(pikl, joint_inclusion_prob(equal_prob_wor(9, 4)))
})

test_that("srs with prn consumes no random numbers and is deterministic", {
  prn <- (1:20 - 0.5) / 20
  set.seed(42)
  before <- .Random.seed
  s1 <- equal_prob_wor(20, 5, prn = prn)
  expect_identical(.Random.seed, before)
  s2 <- equal_prob_wor(20, 5, prn = prn)
  expect_identical(s1, s2)
  expect_identical(s1$sample, 1:5)
})

test_that("srs with prn and 1 - prn gives disjoint samples", {
  set.seed(14)
  prn <- runif(25)
  for (n in c(1L, 6L, 12L)) {
    a <- equal_prob_wor(25, n, prn = prn)$sample
    b <- equal_prob_wor(25, n, prn = 1 - prn)$sample
    expect_length(intersect(a, b), 0L)
  }
})

test_that("srs with prn refuses invalid input", {
  prn <- runif(10)
  expect_error(
    equal_prob_wor(10, 3, prn = prn, nrep = 2),
    "prn and nrep > 1 cannot be used together"
  )
  expect_error(equal_prob_wor(10, 3, prn = runif(9)), "must have length 10")
  expect_error(
    equal_prob_wor(10, 3, prn = c(0, prn[-1])),
    "open interval"
  )
  expect_error(
    equal_prob_wor(10, 3, prn = c(1, prn[-1])),
    "open interval"
  )
  expect_error(
    equal_prob_wor(10, 3, prn = c(-0.2, prn[-1])),
    "open interval"
  )
  expect_error(
    equal_prob_wor(10, 3, prn = c(NA, prn[-1])),
    "missing values in 'prn'"
  )
  expect_error(
    equal_prob_wor(10, 3, prn = letters[1:10]),
    "'prn' must be a numeric vector"
  )
  expect_error(
    equal_prob_wor(10, 3, prn = matrix(prn)),
    "'prn' must be a numeric vector"
  )
  # n = 0 stays refused with prn, as without it
  expect_error(equal_prob_wor(10, 0, prn = prn), "need at least n = 1")
  expect_error(equal_prob_wor(10, 11, prn = prn), "cannot exceed 'N'")
})
