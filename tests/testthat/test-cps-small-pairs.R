## CPS joints of two small units, in a design computed on its complement
## (n > N / 2) and in a direct one
##
## Complement: both units in the sample is both out of the working
## sample, and the map pi_ij = pik_i + pik_j - 1 + q_ij kept no digits of
## such a pair. Aires' identity in the original domain subtracted two
## terms near 1: 0 for a pair of units at 1e-15, 3 digits at 1e-14 for
## units of different odds. The pair is now a product of positive terms.
##
## Direct: Aires' numerator w_j pi_i - w_i pi_j cancels by the absolute
## gap of the odds, so two small units lost about eps / pik of their pair
## whatever the ratio of their odds, 2.6e-4 for units near 1e-8 of an
## ordinary skewed frame. Units of odds below 1.4e-14 also fell into one
## tie group and shared the value of their smallest pair.

## Rung 2 oracle: the law of the stored odds, enumerated over all samples
cps_law_joint <- function(p) {
  d <- .Call(sondage:::C_cps_design, as.double(p))
  N <- length(d$w)
  m <- d$n_work
  S <- utils::combn(N, m)
  lw <- colSums(matrix(log(d$w)[S], nrow = m))
  pr <- exp(lw - max(lw))
  pr <- pr / sum(pr)
  I <- vapply(
    seq_len(ncol(S)),
    function(j) 1 * (seq_len(N) %in% S[, j]),
    numeric(N)
  )
  if (d$use_complement == 1L) {
    I <- 1 - I
  }
  tcrossprod(sweep(I, 2, sqrt(pr), "*"))
}

small_pair_frames <- function() {
  fr <- list()
  for (t in c(1e-4, 1e-8, 1e-12, 1e-14, 1e-30, 1e-100)) {
    fr[[sprintf("equal %g", t)]] <- c(t, t, rep((5 - 2 * t) / 6, 6))
    fr[[sprintf("unequal %g", t)]] <- c(t, 2 * t, rep((5 - 3 * t) / 6, 6))
  }
  fr[["three small"]] <- c(1e-10, 3e-10, 5e-10, rep((5 - 9e-10) / 5, 5))
  fr
}

test_that("the oracle is right where the old route was", {
  # Units of 0.5 and 0.7: no small unit, so the route did not change
  p <- c(0.5, 0.5, rep(4 / 6, 6))
  expect_equal(
    joint_inclusion_prob(p, method = "cps"),
    cps_law_joint(p),
    tolerance = 1e-10
  )
})

test_that("pairs of two small units match the law, full and sampled-only", {
  checked <- character(0)
  for (nm in names(small_pair_frames())) {
    p <- small_pair_frames()[[nm]]
    O <- cps_law_joint(p)
    J <- suppressWarnings(joint_inclusion_prob(p, method = "cps"))
    small <- which(p < 1e-3)
    for (i in small) {
      for (j in small) {
        if (i < j) {
          expect_lt(abs(J[i, j] / O[i, j] - 1), 1e-8, label = paste(nm, i, j))
        }
      }
    }
    # The sampled-only route, in another order, gives the same pairs
    r <- c(small[2], 4, small[1])
    Js <- suppressWarnings(joint_inclusion_prob(p, method = "cps", sample = r))
    expect_lt(abs(Js[1, 3] / O[small[1], small[2]] - 1), 1e-8, label = nm)
    # Rows of small units: every entry against the law
    off <- row(J) != col(J)
    rel <- abs(J / O - 1)
    expect_lt(max(rel[small, ][off[small, ]]), 1e-6, label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(small_pair_frames()))
})

test_that("a pair near the underflow limit keeps its representable digits", {
  # 5.3e-321 is subnormal, with about 3 digits; computing the ratio
  # before the two tiny factors keeps them
  for (p in list(
    c(1e-160, 1e-160, rep((5 - 2e-160) / 6, 6)),
    c(1e-160, 2e-160, rep((5 - 3e-160) / 6, 6))
  )) {
    O <- cps_law_joint(p)
    J <- suppressWarnings(joint_inclusion_prob(p, method = "cps"))
    expect_gt(J[1, 2], 0)
    expect_lt(abs(J[1, 2] / O[1, 2] - 1), 1e-2)
  }
})

test_that("many small units are handled in one sweep", {
  # 200 units below 1e-3 in a design of n = 1400 from N = 2000; the
  # sampled-only route reads the same pairs as the full matrix
  set.seed(3)
  small <- runif(200, 1e-8, 1e-4)
  rest <- runif(1800, 0.6, 0.85)
  rest <- rest * (1400 - sum(small)) / sum(rest)
  p <- c(small, rest)
  idx <- c(1:6, 1001:1004)
  J <- suppressWarnings(joint_inclusion_prob(p, method = "cps"))
  Js <- suppressWarnings(joint_inclusion_prob(p, method = "cps", sample = idx))
  expect_equal(unname(Js), unname(J[idx, idx]), tolerance = 1e-14)
  expect_true(all(J[1:6, 1:6][row(diag(6)) != col(diag(6))] > 0))
  # Bounds of the diagonal, the realized marginals, which are p to a
  # relative 1e-6 for these small units
  d <- diag(J)[1:6]
  expect_true(all(J[1:6, 1:6] <= outer(d, d, pmin)))
  expect_lt(max(abs(d / p[1:6] - 1)), 1e-6)
})

## Direct designs: n <= N / 2, so the working design is the original one
direct_pair_frames <- function() {
  fr <- list()
  for (t in c(1e-6, 1e-8, 1e-12, 1e-14, 1e-30, 1e-100)) {
    fr[[sprintf("unequal %g", t)]] <- c(t, 2 * t, rep((2 - 3 * t) / 6, 6))
  }
  ## The frame of the review
  fr[["review"]] <- c(1e-20, 2e-20, 0.5, 0.6, 0.9 - 3e-20)
  ## Odds 1000 apart, all below the old absolute tie floor
  fr[["ratio 1000"]] <- c(1e-30, 1e-27, 1e-24, 0.5, 0.6, 0.9 - 1.001001e-24)
  ## Two tied ordinary units send the frame through the sweep on their
  ## own, as before the change, so the tie groups decide the rare pairs
  fr[["tied ordinary"]] <- c(1e-30, 1e-27, 0.4, 0.4, 0.6, 0.6 - 1.001e-27)
  fr
}

test_that("pairs of two small units match the law in a direct design", {
  checked <- character(0)
  for (nm in names(direct_pair_frames())) {
    p <- direct_pair_frames()[[nm]]
    d <- .Call(sondage:::C_cps_design, as.double(p))
    expect_identical(d$use_complement, 0L, label = nm)
    O <- cps_law_joint(p)
    J <- joint_inclusion_prob(p, method = "cps")
    small <- which(p < 1e-3)
    expect_gte(length(small), 2L)
    for (i in small) {
      for (j in small) {
        if (i < j) {
          expect_gt(J[i, j], 0, label = paste(nm, i, j))
          expect_lt(abs(J[i, j] / O[i, j] - 1), 1e-12, label = paste(nm, i, j))
        }
      }
    }
    r <- c(small[2], length(p), small[1])
    Js <- joint_inclusion_prob(p, method = "cps", sample = r)
    expect_lt(abs(Js[1, 3] / O[small[1], small[2]] - 1), 1e-12, label = nm)
    off <- row(J) != col(J)
    rel <- abs(J / O - 1)
    expect_lt(max(rel[small, ][off[small, ]]), 1e-10, label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(direct_pair_frames()))
})
