## Joint expected hits and their covariance describe the draw
##
## chromy walks the running sums of the fractional parts. A part below
## the last bit of those sums adds nothing to them, so its unit is never
## the start and never hit, while the joint reported the moments asked
## for: a diagonal of 1e-20 and pairs of 5e-21 for a unit with no hit in
## any draw.
##
## sampling_cov() centered the joint of chromy and systematic_mr on
## n * prob. The split into whole and fractional parts rounds hits of
## c(1, 1e-15) to a draw that is always c(1, 0), and the covariance of
## that constant was 2.2e-15, -1e-15 and a variance of -1e-30.

test_that("a part below the last bit of the sums has no chromy moment", {
  hits <- c(0.5, 1e-20, 0.5, 0.5, 0.5)
  expect_identical(sum(hits), 2)
  # The draw never hits unit 2
  set.seed(1)
  s <- unequal_prob_wr(hits, method = "chromy", nrep = 2000L)
  expect_identical(sum(s$hits[2, ]), 0L)
  # Unit 2 adds nothing to the sums, so the draw is Chromy's on four
  # parts of 0.5: each keeps its chance of 0.5 and the hits sum to 2
  J <- joint_expected_hits(hits, method = "chromy")
  expect_identical(J[2, ], rep(0, 5))
  expect_identical(J[, 2], rep(0, 5))
  expect_identical(diag(J)[-2], rep(0.5, 4))
  expect_equal(rowSums(J)[-2], 2 * diag(J)[-2], tolerance = 1e-15)
  # The submatrix gives the same entries
  sub <- joint_expected_hits(hits, method = "chromy", sample = c(4L, 2L, 1L))
  expect_identical(unname(sub), unname(J[c(4, 2, 1), c(4, 2, 1)]))
})

test_that("a part the sums can hold keeps its chromy moments", {
  # 2^-40 beside 0.5 is exact in the running sums
  hits <- c(0.5, 2^-40, 0.5, 0.5, 0.5 - 2^-40)
  expect_identical(sum(hits), 2)
  J <- joint_expected_hits(hits, method = "chromy")
  expect_identical(diag(J), hits)
  expect_lt(max(abs(rowSums(J) - 2 * hits) / (2 * hits)), 1e-12)
})

test_that("the covariance of a draw that never varies is zero", {
  kinds <- character(0)
  for (method in c("chromy", "systematic_mr")) {
    set.seed(2)
    s <- unequal_prob_wr(c(1, 1e-15), method = method, nrep = 50L)
    expect_true(all(s$hits == c(1L, 0L)))
    s1 <- unequal_prob_wr(c(1, 1e-15), method = method)
    expect_identical(unname(sampling_cov(s1)), matrix(0, 2, 2))
    expect_identical(
      unname(sampling_cov(s1, sampled_only = TRUE)),
      matrix(0, 1, 1)
    )
    kinds <- c(kinds, method)
  }
  expect_setequal(kinds, c("chromy", "systematic_mr"))
})

test_that("rows of the with-replacement covariance sum to zero", {
  # The hits sum to n in every draw, so each row of their covariance does
  set.seed(3)
  kinds <- character(0)
  for (method in c("chromy", "systematic_mr", "multinomial")) {
    for (r in 1:10) {
      N <- sample(3:12, 1)
      hits <- expected_hits(rlnorm(N, sdlog = 2), sample(1:(2 * N), 1))
      s <- unequal_prob_wr(hits, method = method)
      V <- sampling_cov(s)
      expect_lt(max(abs(rowSums(V))), 1e-12 * max(1, sum(hits)))
      expect_gte(min(diag(V)), -1e-15)
    }
    kinds <- c(kinds, method)
  }
  expect_setequal(kinds, c("chromy", "systematic_mr", "multinomial"))
})

test_that("joint_expected_hits() carries no internal attribute", {
  for (method in c("chromy", "systematic_mr")) {
    s <- unequal_prob_wr(c(0.5, 0.75, 0.75), method = method)
    expect_null(attr(joint_expected_hits(s), "realized"))
    expect_null(attr(joint_expected_hits(s, sampled_only = TRUE), "realized"))
    expect_null(
      attr(joint_expected_hits(c(0.5, 0.75, 0.75), method = method), "realized")
    )
  }
})

## A subclass keeps its own joint method under sampling_cov()
##
## sampling_cov() called the internal helper that carries the realized
## means, for every with-replacement design. A subclass whose
## joint_expected_hits() method returned diag(2) was ignored: the
## covariance came out as the multinomial one, 0.5 and -0.5, instead of
## diag(2) - 1.

test_that("sampling_cov dispatches joint_expected_hits on a subclass", {
  registerS3method(
    "joint_expected_hits",
    "wr_realized_sub",
    function(x, ...) matrix(c(2, 0, 0, 2), 2L),
    envir = asNamespace("sondage")
  )
  s <- unequal_prob_wr(c(1, 1), method = "multinomial")
  plain <- sampling_cov(s)
  class(s) <- c("wr_realized_sub", class(s))
  # By hand: E(n_k n_l) from the method minus the expected hits 1 * 1
  expect_identical(unname(sampling_cov(s)), matrix(c(1, -1, -1, 1), 2L))
  expect_identical(unname(plain), matrix(c(0.5, -0.5, -0.5, 0.5), 2L))
  # A subclass without a method of its own keeps the built-in route and
  # its realized means
  d <- unequal_prob_wr(c(1, 1e-15), method = "chromy")
  class(d) <- c("wr_realized_plain", class(d))
  expect_identical(unname(sampling_cov(d)), matrix(0, 2L, 2L))
})

## A method defined by the caller is found by sampling_cov()
##
## sampling_cov() looked up the subclass method from its own frame, so a
## method defined inside local() or a function was missed: the WR route
## returned the chromy covariance, 0, and the WOR route the CPS one.

test_that("sampling_cov uses a joint method defined by its caller", {
  wr <- local({
    joint_expected_hits.caller_sub <- function(x, ...) matrix(c(2, 0, 0, 2), 2L)
    d <- unequal_prob_wr(c(1, 1), method = "chromy")
    class(d) <- c("caller_sub", class(d))
    sampling_cov(d)
  })
  # By hand: E(n_k n_l) from the method minus the expected hits 1 * 1
  expect_identical(unname(wr), matrix(c(1, -1, -1, 1), 2L))

  wor <- local({
    joint_inclusion_prob.caller_sub <- function(x, ...) {
      matrix(c(0.5, 0.25, 0.25, 0.5), 2L)
    }
    d <- unequal_prob_wor(c(0.5, 0.5), method = "cps")
    class(d) <- c("caller_sub", class(d))
    sampling_cov(d)
  })
  # The diagonal is pik, so pi_kl - pi_k pi_l is 0.25 and 0
  expect_identical(unname(wor), matrix(c(0.25, 0, 0, 0.25), 2L))

  # A caller's method that calls NextMethod() reaches the built-in one
  f <- function(d) {
    joint_expected_hits.caller_next <- function(x, ...) NextMethod() + 5
    class(d) <- c("caller_next", class(d))
    sampling_cov(d)
  }
  d <- unequal_prob_wr(c(1, 1), method = "chromy")
  expect_identical(unname(f(d)), matrix(5, 2L, 2L))
})

## A unit with no increment at the pinned end of an order
##
## The walk pins V at n_frac for the last unit of each order. A unit that
## adds nothing to the running sums is never the start, but where it ends
## an order whose sums fall short of n_frac it is hit with that shortfall
## as its chance, 2.2e-17 on the frame below. The realized means skipped
## every unit with a zero increment and returned a diagonal of 0.

# The chance of each unit's extra hit, from the running sums the walk
# reads: over starts drawn in proportion to the increments, the unit at
# step t is hit with chance V_t - V_{t-1}, and V is n at the last step
chromy_walk_means <- function(h, n) {
  x <- h / sum(h)
  e <- n * x / Reduce(`+`, x)
  f <- e * (n / sum(e))
  K <- length(f)
  W <- Reduce(`+`, c(0, f), accumulate = TRUE)
  D <- c(W, W[K + 1L] + W[-1L])
  w <- diff(W) / W[K + 1L]
  g <- numeric(K)
  for (s in which(w > 0)) {
    ord <- (seq_len(K) + s - 2L) %% K + 1L
    V <- pmin(n, D[s + seq_len(K)] - D[s])
    V[K] <- n
    g[ord] <- g[ord] + w[s] * diff(c(0, V))
  }
  list(increment = diff(W), means = g)
}

test_that("the oracle of the walk gives the parts of an exact frame", {
  h <- c(0.5, 0.25, 0.75, 0.5)
  o <- chromy_walk_means(h, 2)
  expect_identical(o$means, h)
  expect_identical(o$increment, h)
})

test_that("a unit hit only at the pinned end keeps that chance", {
  # The last bits decide the case, so the comparison with an R oracle is
  # kept off CRAN's platforms
  skip_on_cran()
  # 17 significant digits give back the same doubles
  h <- c(
    0.60001905057847849,
    0.33781096333829203,
    0.17191768609844116,
    0.58318880891286073,
    0.11232210800259282,
    6.1137807736448836e-21,
    0.19474138306933469
  )
  o <- chromy_walk_means(h, 2)
  # The fixture is the case: no increment, yet a positive chance
  expect_identical(o$increment[6], 0)
  expect_gt(o$means[6], 1e-17)
  J <- joint_expected_hits(h, method = "chromy")
  # As ratios: expect_equal() compares values this small absolutely
  expect_lt(abs(J[6, 6] / o$means[6] - 1), 1e-6)
  expect_equal(diag(J)[-6], o$means[-6], tolerance = 1e-14)
  # Its pairs lie within their bounds. They are formed as a product of
  # means plus a covariance, with an absolute error of a few 1e-18, so
  # their sum is not held to (n - 1) times a chance of 2e-17: it was
  # 1.008 times it on one build and 0.82 with fused multiply-add
  expect_true(all(J[6, -6] >= 0 & J[6, -6] <= J[6, 6]))
})
