# Brewer's method: exact joint probabilities when two draws remain after
# the units at pik = 1 (closed form) and on small frames with three draws
# or more (enumeration), the high-entropy approximation otherwise

## Oracle

test_that("two draws give Sampford's joint probabilities", {
  # Brewer (1975, p. 170): at n = 2 the joint probabilities of Brewer
  # (1963) and Sampford (1967) are identical; sondage's Sampford joint is
  # exact and computed by another route
  set.seed(4)
  checked <- 0L
  for (r in 1:80) {
    N <- sample(3:80, 1)
    pik <- inclusion_prob(rgamma(N, runif(1, 0.3, 3)), 2)
    if (r %% 4 == 0) {
      pik <- c(pik, 1, 0, 1)[sample(N + 3)]
    }
    if (sum(pik > 0 & pik < 1) < 2) {
      next
    }
    s <- unequal_prob_wor(pik, method = "brewer")
    expect_no_warning(J <- joint_inclusion_prob(s))
    S <- joint_inclusion_prob(pik, method = "sampford")
    expect_equal(unname(J), unname(S), tolerance = 1e-12)
    expect_identical(
      unname(joint_inclusion_prob(s, sampled_only = TRUE)),
      unname(J[s$sample, s$sample])
    )
    expect_identical(
      unname(joint_inclusion_prob(pik, method = "brewer")),
      unname(J)
    )
    checked <- checked + 1L
  }
  expect_gt(checked, 70L)
})

## Draws

test_that("the two-draw matrix matches Brewer's draws", {
  # A six-unit frame with one unit at 0.98, where the high-entropy
  # approximation was 710% off on the pair (5, 6) and warned; the exact
  # matrix needs no warning
  pik <- c(0.98, 0.3, 0.3, 0.2, 0.12, 0.1)
  expect_no_warning(J <- joint_inclusion_prob(pik, method = "brewer"))
  set.seed(9)
  s <- unequal_prob_wor(pik, method = "brewer", nrep = 100000)
  M <- apply(s$sample, 2, tabulate, nbins = 6)
  freq <- tcrossprod(M) / 100000
  off <- upper.tri(J)
  se <- sqrt(J[off] * (1 - J[off]) / 100000)
  expect_lt(max(abs(freq[off] - J[off]) / se), 4.5)
  # Positive Sen-Yates-Grundy weights, as at n = 2 in general
  expect_true(all((outer(pik, pik) - J)[off] > 0))
})

## Three draws or more
##
## The approximation gave pi_kl > pi_k pi_l for pairs of large units (on
## the frame of the report, +0.0294 where the design has -0.0108), so a
## Sen-Yates-Grundy estimate could be negative. The law is now enumerated
## when the frame is small.

# Rung 2 oracle: every ordered sequence of draws, with the draw
# probabilities of Brewer (1975) as in Tille (2006, Algorithm 6.10). It
# shares no code with the package.
brewer_law <- function(pik) {
  live <- which(pik > 0 & pik < 1)
  p <- pik[live]
  n <- round(sum(p))
  m <- length(p)
  J <- matrix(0, m, m)
  walk <- function(s, prob, i) {
    if (i > n) {
      J[s, s] <<- J[s, s] + prob
      return(invisible())
    }
    a <- sum(p[s])
    rest <- setdiff(seq_len(m), s)
    q <- p[rest] * (n - a - p[rest]) / (n - a - p[rest] * (n - i + 1))
    q <- q / sum(q)
    for (j in seq_along(rest)) {
      walk(c(s, rest[j]), prob * q[j], i + 1)
    }
  }
  walk(integer(0), 1, 1)
  full <- outer(as.numeric(pik >= 1), as.numeric(pik >= 1))
  full[live, ] <- outer(diag(J), as.numeric(pik >= 1))
  full[, live] <- outer(as.numeric(pik >= 1), diag(J))
  full[live, live] <- J
  diag(full) <- ifelse(pik >= 1, 1, 0)
  diag(full)[live] <- diag(J)
  full
}

test_that("the oracle gives the closed forms it should", {
  # Equal chances: every sample is equally likely, so srs
  J <- brewer_law(rep(0.5, 6))
  expect_equal(J[1, 2], 3 * 2 / (6 * 5), tolerance = 1e-14)
  expect_equal(diag(J), rep(0.5, 6), tolerance = 1e-14)
  # Brewer's method keeps the inclusion probabilities
  p <- 3 * c(0.08, 0.10, 0.12, 0.15, 0.22, 0.33)
  expect_equal(diag(brewer_law(p)), p, tolerance = 1e-13)
})

test_that("three draws on Table 1 of Brewer (1975) are exact", {
  pik <- 3 * c(0.08, 0.10, 0.12, 0.15, 0.22, 0.33)
  expect_no_warning(J <- joint_inclusion_prob(pik, method = "brewer"))
  # The paper prints 0.0333 for the pair (1, 2); the approximation has
  # 0.0440
  expect_lt(abs(J[1, 2] - 0.0333), 5e-5)
  expect_gt(he_jip(pik)[1, 2] / J[1, 2] - 1, 0.3)
  expect_equal(unname(J), brewer_law(pik), tolerance = 1e-13)
  # A fixed-size design: each row of pairs sums to (n - 1) pi_k
  expect_equal(unname(rowSums(J) - diag(J)), 2 * pik, tolerance = 1e-13)
  expect_equal(unname(diag(J)), pik, tolerance = 1e-13)
})

test_that("small frames match the enumeration of the law", {
  set.seed(21)
  seen <- character(0)
  for (r in 1:150) {
    N <- sample(5:10, 1)
    n <- sample(3:(N - 1), 1)
    pik <- inclusion_prob(rlnorm(N), n)
    if (r %% 3 == 0) {
      pik <- c(pik, 0, 1)[sample(N + 2)]
    }
    live <- pik > 0 & pik < 1
    nd <- round(sum(pik[live]))
    if (nd < 3) {
      next
    }
    expect_identical(sondage:::.brewer_exact_route(pik), "enumerate")
    expect_no_warning(J <- joint_inclusion_prob(pik, method = "brewer"))
    L <- brewer_law(pik)
    expect_equal(unname(J), L, tolerance = 1e-12)
    expect_identical(unname(J), unname(t(J)))
    expect_equal(unname(diag(J)), pik, tolerance = 1e-12)
    # Pairs with a unit at 1 or at 0
    one <- which(pik >= 1)
    zero <- which(pik <= 0)
    if (length(one)) {
      expect_identical(unname(J[one[1], ]), unname(diag(J)))
    }
    if (length(zero)) {
      expect_true(all(J[zero[1], ] == 0))
    }
    # The design route and both submatrix routes read the same matrix
    set.seed(r)
    s <- unequal_prob_wor(pik, method = "brewer")
    expect_identical(unname(joint_inclusion_prob(s)), unname(J))
    expect_identical(
      unname(joint_inclusion_prob(s, sampled_only = TRUE)),
      unname(J[s$sample, s$sample])
    )
    idx <- sample(length(pik), 3)
    expect_identical(
      unname(joint_inclusion_prob(pik, method = "brewer", sample = idx)),
      unname(J[idx, idx])
    )
    seen <- union(
      seen,
      paste(
        "draws",
        min(nd, 4L),
        if (length(one)) "certain" else "plain"
      )
    )
  }
  expect_setequal(
    seen,
    c(
      "draws 3 plain",
      "draws 4 plain",
      "draws 3 certain",
      "draws 4 certain"
    )
  )
})

test_that("the exact matrix matches Brewer's draws", {
  # The frame of the report: three units at 1, three draws among seven
  pik <- inclusion_prob(c(3, 1, 9, 7, 2, 6, 3, 5, 1, 1), 6)
  J <- joint_inclusion_prob(pik, method = "brewer")
  set.seed(31)
  s <- unequal_prob_wor(pik, method = "brewer", nrep = 200000)
  M <- apply(s$sample, 2, tabulate, nbins = 10)
  freq <- tcrossprod(M) / 200000
  live <- pik < 1
  off <- upper.tri(J) & outer(live, live)
  se <- sqrt(J[off] * (1 - J[off]) / 200000)
  expect_lt(max(abs(freq[off] - J[off]) / se), 4.5)
  # The approximation is 40 standard errors away on the pair (1, 8)
  expect_gt(
    abs(freq[1, 8] - he_jip(pik)[1, 8]) /
      sqrt(J[1, 8] * (1 - J[1, 8]) / 200000),
    20
  )
  # Every Sen-Yates-Grundy weight is positive on this frame, and two were
  # negative with the approximation
  expect_true(all((outer(pik, pik) - J)[off] > 0))
  expect_identical(sum((outer(pik, pik) - he_jip(pik))[off] < 0), 2L)
  expect_equal((J - outer(pik, pik))[1, 8], -0.01079028, tolerance = 1e-6)
})

test_that("sampling_cov() of a small Brewer design is exact", {
  pik <- 3 * c(0.08, 0.10, 0.12, 0.15, 0.22, 0.33)
  set.seed(3)
  s <- unequal_prob_wor(pik, method = "brewer")
  expect_no_warning(V <- sampling_cov(s))
  L <- brewer_law(pik)
  expect_equal(unname(V), L - outer(diag(L), diag(L)), tolerance = 1e-13)
  # A fixed size: every row of the covariance sums to 0
  expect_lt(max(abs(rowSums(V))), 1e-13)
})

test_that("the diagonal holds the marginals the law realizes", {
  # A sum of 3 - 4e-11: the law is that of the sampler, which reads the
  # unrounded sum, and its marginals differ from pik by about the residue
  pik <- c(0.5, 0.6, 0.9, 0.7, 0.3 - 4e-11)
  J <- joint_inclusion_prob(pik, method = "brewer")
  d <- unname(diag(J))
  expect_lt(max(abs(d - pik)), 1e-9)
  expect_equal(sum(d), 3, tolerance = 1e-13)
  expect_equal(unname(rowSums(J)) - d, 2 * d, tolerance = 1e-13)
})

test_that("as many draws as units gives the certain sample", {
  # Three draws among three units whose sum rounds to 3
  pik <- c(1 - 1e-12, 1 - 1e-12, 1 - 1e-12, 1)
  J <- joint_inclusion_prob(pik, method = "brewer")
  expect_identical(unname(J), matrix(1, 4, 4))
})

## The size limit

test_that("the enumeration stops at its documented size", {
  work <- function(m, n) m * sum(choose(m, 0:(n - 1)))
  frame <- function(m, n) inclusion_prob(seq(1, 2, length.out = m), n)
  # Just inside and just outside 20 * 2^20 weights, with three draws
  limit <- 20 * 2^20
  inside <- 346L
  outside <- 348L
  expect_lte(work(inside, 3), limit)
  expect_gt(work(outside, 3), limit)
  expect_identical(sondage:::.brewer_exact_route(frame(inside, 3)), "enumerate")
  expect_identical(sondage:::.brewer_exact_route(frame(outside, 3)), "none")
  # Units at 0 and 1 do not count
  padded <- c(frame(inside, 3), rep(1, 5), rep(0, 5))
  expect_identical(sondage:::.brewer_exact_route(padded), "enumerate")
  # Outside, the matrix is the approximation; inside, it is not
  pik <- frame(outside, 3)
  expect_identical(
    unname(joint_inclusion_prob(pik, method = "brewer")),
    unname(he_jip(pik))
  )
  pik <- frame(inside, 3)
  J <- joint_inclusion_prob(pik, method = "brewer")
  expect_false(identical(unname(J), unname(he_jip(pik))))
  expect_equal(unname(rowSums(J) - diag(J)), 2 * pik, tolerance = 1e-12)
  expect_equal(unname(diag(J)), pik, tolerance = 1e-12)
  # Twenty units take any number of draws, twenty-one do not
  for (n in 3:19) {
    expect_identical(
      sondage:::.brewer_exact_route(rep(n / 20, 20)),
      "enumerate"
    )
  }
  expect_identical(sondage:::.brewer_exact_route(rep(20 / 21, 21)), "none")
  # A large frame is not enumerated
  expect_identical(
    sondage:::.brewer_exact_route(inclusion_prob(1:3000, 300)),
    "none"
  )
  # One draw has its own exact route, since a unit near 1 made the
  # approximation join two units that never occur together
  expect_identical(sondage:::.brewer_exact_route(c(0.2, 0.3, 0.5)), "one")
})

test_that("Brewer with one draw left has the exact joint of one draw", {
  # By hand: the last draw takes unit k with chance pik_k / sum(pik), so
  # two units below 1 never occur together and a unit at 1 always occurs
  pik <- c(1, 0.25, 0, 0.5, 0.25)
  J <- joint_inclusion_prob(pik, method = "brewer")
  r <- c(1, 0.25, 0, 0.5, 0.25)
  expected <- outer(r, r)
  expected[c(2, 4, 5), c(2, 4, 5)] <- 0
  diag(expected) <- r
  expect_identical(unname(J), expected)
  s <- unequal_prob_wor(pik, method = "brewer")
  expect_identical(
    unname(joint_inclusion_prob(s, sampled_only = TRUE)),
    expected[s$sample, s$sample]
  )
  # Every unit drawn by the sampler is one of the pairs the matrix allows
  set.seed(5)
  for (i in 1:200) {
    s <- unequal_prob_wor(pik, method = "brewer")$sample
    expect_true(all(J[s, s] > 0))
  }
})

test_that("ten draws among twenty units keep the identities of the design", {
  set.seed(41)
  pik <- inclusion_prob(runif(20, 1, 3), 10)
  J <- joint_inclusion_prob(pik, method = "brewer")
  d <- diag(J)
  expect_equal(unname(d), pik, tolerance = 1e-12)
  expect_equal(unname(rowSums(J) - d), 9 * pik, tolerance = 1e-12)
  off <- upper.tri(J)
  expect_true(all(J[off] >= pmax(0, outer(d, d, "+") - 1)[off] - 1e-14))
  expect_true(all(J[off] <= outer(d, d, pmin)[off] + 1e-14))
})

## The contract of method_spec()

test_that("Brewer's joint is exact exactly when the documented rule holds", {
  # ?method_spec: with m units of 0 < pik < 1 and n draws among them,
  # exact when n is 2, or n >= 3 and
  # m * sum(choose(m, 0:(n - 1))) <= 20 * 2^20.
  # Units at exactly 1 are removed and eps plays no part.
  rule <- function(pik) {
    live <- pik > 0 & pik < 1
    n <- round(sum(pik[live]))
    m <- sum(live)
    n == 2 || (n >= 3 && m * sum(choose(m, 0:(n - 1))) <= 20 * 2^20)
  }
  frames <- list(
    two = c(0.3, 0.5, 0.7, 0.5),
    two_with_certain = c(1, 0.3, 0.5, 0.7, 0.5, 1),
    two_with_zero = c(0, 0.3, 0.5, 0.7, 0.5),
    # 0.96 lies within eps = 0.1 of 1 but is not removed
    two_near_one = c(0.96, 0.24, 0.4, 0.4),
    three = c(0.3, 0.5, 0.7, 0.5, 0.6, 0.4),
    # a unit at 1 leaves three draws
    three_with_certain = c(1, 0.3, 0.5, 0.7, 0.5, 0.6, 0.4),
    one = c(0.2, 0.3, 0.5),
    large = inclusion_prob(1:60, 20)
  )
  seen <- c(exact = 0L, approximate = 0L)
  for (nm in names(frames)) {
    pik <- frames[[nm]]
    for (eps in c(1e-6, 0.1)) {
      J <- suppressWarnings(joint_inclusion_prob(
        pik,
        method = "brewer",
        eps = eps
      ))
      if (rule(pik)) {
        expect_equal(unname(J), brewer_law(pik), tolerance = 1e-12, label = nm)
        seen["exact"] <- seen["exact"] + 1L
      } else {
        expect_identical(unname(J), unname(he_jip(pik, eps = eps)), label = nm)
        seen["approximate"] <- seen["approximate"] + 1L
      }
    }
  }
  expect_identical(unname(seen), c(12L, 4L))
  # The field states the general case
  expect_identical(method_spec("brewer")$joint_probabilities, "approximate")
})
