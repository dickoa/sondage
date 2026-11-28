## Systematic joints on frames p = a / D with integer a
##
## Oracle, rung 2: the intended arcs are cumsum(a) / D, so every overlap
## on the circle is computed in integers, sharing no arithmetic with the
## package. The doubles 0.2 or 1 / 3 do not encode the intended design,
## and arcs that abut in it used to overlap by a few ulps of n in the
## package, so sampling_cov(weighted = TRUE) returned about -1e15 where
## the pair is never drawn together.

## Overlap of [lo1, hi1) and [lo2, hi2) on a circle of length D, integers
int_circ_overlap <- function(lo1, hi1, lo2, hi2, D) {
  base <- round((lo1 - lo2) / D) * D
  tot <- 0
  for (s in base + c(-D, 0, D)) {
    w <- min(hi1, hi2 + s) - max(lo1, lo2 + s)
    if (w > 0) tot <- tot + w
  }
  tot
}

## Overlaps of the arcs of the units with f > 0, in units of 1 / D
int_overlaps <- function(f, D) {
  N <- length(f)
  hi <- cumsum(f)
  lo <- hi - f
  O <- matrix(0, N, N)
  for (i in seq_len(N)) {
    for (j in seq_len(N)) {
      if (i != j && f[i] > 0 && f[j] > 0) {
        O[i, j] <- int_circ_overlap(lo[i], hi[i], lo[j], hi[j], D)
      }
    }
  }
  O
}

oracle_wor <- function(a, D) {
  J <- int_overlaps(a, D) / D
  diag(J) <- a / D
  J
}

oracle_mr <- function(a, D) {
  m <- a %/% D
  f <- a %% D
  g <- f / D
  J <- outer(m, m) + outer(m, g) + outer(g, m) + int_overlaps(f, D) / D
  diag(J) <- m^2 + 2 * m * g + g
  J
}

wor_frames <- function() {
  fr <- list(
    readme = list(a = c(2, 4, 6, 8), D = 10),
    thirds = list(a = rep(1, 6), D = 3),
    dec_15_35 = list(a = rep(c(15, 35), 10), D = 100),
    dec_1_4 = list(a = rep(1:4, 5), D = 10),
    twelfths = list(a = rep(c(1, 2, 4, 5), 5), D = 12)
  )
  for (N in c(5, 10, 20, 40, 60, 100)) {
    for (n in unique(c(2, round(N / 7), round(N / 3), round(N / 2) - 1))) {
      if (n >= 1) fr[[sprintf("eq_%d_%d", n, N)]] <- list(a = rep(n, N), D = N)
    }
  }
  fr
}

test_that("the integer oracle is right on closed-form cases", {
  # Two units of 1 / 2 with n = 1 are never drawn together; three units
  # of 2 / 3 with n = 2 give every pair 1 / 3
  expect_identical(oracle_wor(c(1, 1), 2)[1, 2], 0)
  J <- oracle_wor(c(2, 2, 2), 3)
  expect_equal(J[row(J) != col(J)], rep(1 / 3, 6))
  expect_equal(rowSums(J), 2 * c(2, 2, 2) / 3)
})

test_that("pairs never drawn together are exactly 0, full and sampled-only", {
  checked <- character(0)
  interior <- FALSE
  for (nm in names(wor_frames())) {
    fr <- wor_frames()[[nm]]
    p <- fr$a / fr$D
    N <- length(p)
    O <- oracle_wor(fr$a, fr$D)
    zero <- O == 0
    J <- joint_inclusion_prob(p, method = "systematic")
    expect_true(all(J[zero] == 0), info = nm)
    expect_equal(J, O, tolerance = 1e-12, info = nm)
    # The sampled-only route, in a given order that is not the frame's
    r <- rev(seq_len(N))
    Js <- joint_inclusion_prob(p, method = "systematic", sample = r)
    expect_true(all(Js[zero[r, r]] == 0), info = nm)
    expect_equal(unname(Js), unname(O[r, r]), tolerance = 1e-12, info = nm)
    if (
      any(
        zero & row(O) != col(O) & !(row(O) %in% c(1, N) & col(O) %in% c(1, N))
      )
    ) {
      interior <- TRUE
    }
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(wor_frames()))
  # Zeros away from the pair (1, N), which another test already pins
  expect_true(interior)
})

test_that("the equal-probability design reads the same exact zeros", {
  for (fr in list(c(2, 10), c(4, 10), c(2, 20), c(9, 60), c(20, 60))) {
    n <- fr[1]
    N <- fr[2]
    O <- oracle_wor(rep(n, N), N)
    J <- joint_inclusion_prob(equal_prob_wor(N, n, method = "systematic"))
    expect_true(all(J[O == 0] == 0), info = paste(n, N))
    expect_equal(J, O, tolerance = 1e-12, info = paste(n, N))
  }
})

test_that("sampling_cov() gives NA, not a huge value, on the README vector", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  O <- oracle_wor(c(2, 4, 6, 8), 10)
  set.seed(1)
  s <- unequal_prob_wor(pik, method = "systematic")
  expect_identical(joint_inclusion_prob(s)[2, 3], 0)
  expect_warning(
    m <- sampling_cov(s, weighted = TRUE),
    class = "sondage_warning_zero_joint"
  )
  off <- row(m) != col(m)
  expect_true(all(is.na(m[O == 0 & off])))
  expect_false(anyNA(m[O > 0 & off]))
  expect_true(all(abs(m[!is.na(m)]) < 10))
})

test_that("systematic_mr joints keep the exact zeros", {
  frames <- list(
    mixed = list(a = c(15, 35, 115, 35, 210, 90), D = 100),
    thirds = list(a = c(1, 1, 4, 1, 1, 1), D = 3),
    below_one = list(a = rep(1, 9), D = 3)
  )
  checked <- character(0)
  for (nm in names(frames)) {
    fr <- frames[[nm]]
    h <- fr$a / fr$D
    O <- oracle_mr(fr$a, fr$D)
    J <- joint_expected_hits(h, method = "systematic_mr")
    expect_true(any(O == 0), info = nm)
    expect_true(all(J[O == 0] == 0), info = nm)
    expect_equal(J, O, tolerance = 1e-12, info = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(frames))
})

test_that("the last arc keeps its length on a long walk", {
  # Rung 1: with every expected hit below 1, a unit's diagonal entry is
  # the length of its arc, which should be its expected hit. A running
  # sum in double drifted by 2.3e-7 on the last arc at N = 100,000. What
  # remains is the rounding of 0.7 itself, summed over the walk.
  N <- 1e5
  e <- rep(0.7, N)
  J <- joint_expected_hits(e, method = "systematic_mr", sample = c(1, N - 1, N))
  expect_lt(max(abs(diag(J) - 0.7)), 4 * 70000 * .Machine$double.eps)
})

## True overlaps next to the zeros
##
## Oracle, rung 1: on a frame of dyadic values whose sums are exact, the
## stored doubles are the design, and the overlap of two arcs is a
## difference of exact sums. The allowance for a zero was 4 ulps of the
## whole walk, which erased these overlaps.

dyadic_frames <- function() {
  fr <- list()
  for (k in c(51, 50, 45, 30)) {
    d <- 2^-k
    ## arcs 1 and 4 overlap by d, around one turn of the circle
    fr[[sprintf("five_%d", k)]] <-
      list(
        p = c(0.375, 0.625 - d, 0.375, 0.375, 0.25 + d),
        pair = c(1L, 4L),
        value = d
      )
    ## the pair with the last unit, whose arc end is pinned
    fr[[sprintf("four_%d", k)]] <-
      list(p = c(0.5, 0.5 - d, 0.5, 0.5 + d), pair = c(1L, 4L), value = d)
  }
  fr
}

test_that("a true overlap above the rounding of its span is kept", {
  seen <- character()
  for (nm in names(dyadic_frames())) {
    f <- dyadic_frames()[[nm]]
    p <- f$p
    expect_identical(sum(p), Reduce(`+`, p), label = nm)
    expect_identical(sum(p), 2, label = nm)
    i <- f$pair[1]
    j <- f$pair[2]
    got <- c(
      wor = joint_inclusion_prob(p, method = "systematic")[i, j],
      wor_sub = joint_inclusion_prob(
        p,
        method = "systematic",
        sample = c(j, i)
      )[1, 2],
      mr = joint_expected_hits(p, method = "systematic_mr")[i, j],
      mr_sub = joint_expected_hits(
        p,
        method = "systematic_mr",
        sample = c(j, i)
      )[1, 2]
    )
    for (route in names(got)) {
      expect_identical(got[[route]], f$value, label = paste(nm, route))
      seen <- c(seen, paste(nm, route))
    }
  }
  expect_setequal(
    seen,
    as.vector(outer(
      names(dyadic_frames()),
      c("wor", "wor_sub", "mr", "mr_sub"),
      paste
    ))
  )
})

test_that("sampling_cov(weighted = TRUE) is finite on a kept overlap", {
  d <- 2^-51
  p <- c(0.375, 0.625 - d, 0.375, 0.375, 0.25 + d)
  s <- unequal_prob_wor(p, method = "systematic")
  m <- suppressWarnings(
    sampling_cov(s, weighted = TRUE),
    classes = "sondage_warning_zero_joint"
  )
  expect_identical(m[1, 4], 1 - p[1] * p[4] / d)
})

test_that("a true overlap within the allowance is returned as 0", {
  ## The documented bound: with sum(pik) exactly 2, units 1 and 4 have
  ## the mass 1.75 between them, so the allowance is 0.5 * 1.75 ulps.
  ## A true overlap of 2^-53 is below it, 2^-52 is above it.
  overlap <- function(e) {
    d <- 2^-e
    p <- c(0.375, 0.625 - d, 0.375, 0.375, 0.25 + d)
    expect_identical(sum(p), 2)
    expect_identical((0.625 - d) + d, 0.625)
    c(
      wor = joint_inclusion_prob(p, method = "systematic")[1, 4],
      mr = joint_expected_hits(p, method = "systematic_mr")[1, 4]
    )
  }
  expect_lt(2^-53, 0.5 * 1.75 * .Machine$double.eps)
  expect_gt(2^-52, 0.5 * 1.75 * .Machine$double.eps)
  expect_identical(unname(overlap(53)), c(0, 0))
  expect_identical(unname(overlap(52)), rep(2^-52, 2))
})

## Frames whose intended zeros carry a residue close to the allowance,
## found by a search over random integer frames a / D: each fails when its
## allowance is cut (to 0.25 ulps exact, 1 ulp rescaled, 0.25 ulps for
## systematic_mr). The first also failed when the lower Frechet bound of
## the realized marginals, 2.2e-16 for two arcs that cover the circle,
## raised a dropped overlap. A rescaled frame keeps the zeros of a / D, so
## the integer oracle still holds for it.
near_allowance_frames <- function() {
  list(
    cover = list(a = rep(c(1, 2, 1), length.out = 11), D = 3, delta = 0),
    exact_5 = list(a = c(1, 8, 11, 12, 8), D = 20, delta = 0),
    exact_9 = list(a = c(10, 11, 2, 2, 1, 2, 11, 2, 19), D = 20, delta = 0),
    exact_12 = list(
      a = c(2, 2, 1, 2, 2, 2, 2, 2, 1, 2, 2, 1),
      D = 3,
      delta = 0
    ),
    scaled_8 = list(a = c(6, 5, 5, 2, 4, 5, 4, 4), D = 7, delta = -3e-11 / 13),
    scaled_9 = list(
      a = c(2, 3, 2, 1, 5, 2, 3, 4, 6),
      D = 7,
      delta = -3e-11 / 13
    )
  )
}

test_that("intended zeros next to the allowance stay 0", {
  checked <- character(0)
  for (nm in names(near_allowance_frames())) {
    fr <- near_allowance_frames()[[nm]]
    N <- length(fr$a)
    p <- (fr$a / fr$D) * (1 + fr$delta)
    O <- oracle_wor(fr$a, fr$D)
    zero <- O == 0 & row(O) != col(O)
    expect_true(any(zero), label = nm)
    J <- joint_inclusion_prob(p, method = "systematic")
    expect_identical(J[zero], rep(0, sum(zero)), label = nm)
    expect_equal(J, O, tolerance = 1e-9, info = nm)
    r <- rev(seq_len(N))
    Js <- joint_inclusion_prob(p, method = "systematic", sample = r)
    expect_identical(Js[zero[r, r]], rep(0, sum(zero)), label = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(near_allowance_frames()))
  ## The covering pair: units 1 and 11 have pik 1/3 and 2/3 and abut
  p <- near_allowance_frames()$cover$a / 3
  expect_identical(p[1] + p[11], 1)
  expect_identical(joint_inclusion_prob(p, method = "systematic")[1, 11], 0)
})

test_that("systematic_mr zeros next to its allowance stay 0", {
  ## Pairs of two units without a whole part: the joint is their overlap
  frames <- list(
    mr_6a = list(e = c(10, 1, 29, 21, 36, 24), D = 11),
    mr_6b = list(e = c(4, 3, 19, 1, 1, 12), D = 5),
    mr_7 = list(e = c(17, 7, 3, 2, 18, 30, 19), D = 12),
    mr_8 = list(e = c(5, 3, 25, 2, 12, 20, 6, 11), D = 7)
  )
  checked <- character(0)
  for (nm in names(frames)) {
    fr <- frames[[nm]]
    O <- oracle_mr(fr$e, fr$D)
    w0 <- fr$e < fr$D
    zero <- int_overlaps(fr$e %% fr$D, fr$D) == 0 &
      row(O) != col(O) &
      outer(w0, w0, "&")
    expect_true(any(zero), label = nm)
    J <- joint_expected_hits(fr$e / fr$D, method = "systematic_mr")
    expect_identical(J[zero], rep(0, sum(zero)), label = nm)
    expect_equal(J, O, tolerance = 1e-12, info = nm)
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(frames))
})

test_that("the allowance follows the span, not the length of the walk", {
  ## 2,000,005 units: the old allowance was 4 ulps of n = 1,000,002,
  ## which is 8.9e-10. Half an ulp of n is 1.1e-10, still above this
  ## overlap between units 1 and 4, whose span is below 2.
  d <- 2^-34
  p <- c(0.375, 0.625 - d, 0.375, 0.375, 0.25 + d, rep(0.5, 2000000))
  J <- joint_inclusion_prob(p, method = "systematic", sample = c(1, 4))
  expect_identical(J[1, 2], d)
})

test_that("a tiny arc across a whole number keeps its length", {
  ## Arc 3 runs from 1 - 2^-54 to 1 + 2^-54. Its length was read as
  ## 2^-54, half of it.
  d <- 2^-54
  p <- c(0.5, 0.5 - d, 2 * d, 0.5, 0.5 - d)
  expect_identical(sum(p), 2)
  J <- joint_expected_hits(p, method = "systematic_mr")
  expect_identical(J[3, 3], 2 * d)
  for (k in 55:60) {
    d <- 2^-k
    p <- c(0.5, 0.5 - d, 2 * d, 0.5, 0.5 - d)
    expect_identical(
      joint_expected_hits(p, method = "systematic_mr")[3, 3],
      2 * d,
      label = sprintf("k = %d", k)
    )
  }
})

test_that("with expected hits, zeros are kept when the fractions are rounded", {
  ## A fractional part carries the rounding of the whole expected hit,
  ## and the hits reach the walk as n * (hits / n). Units 2 and 3 abut
  ## in the intended design; a span counted on the fractional parts, or
  ## an allowance of half an ulp, left 1.7e-16 between them.
  a <- c(38, 7, 5, 29, 29)
  J <- joint_expected_hits(a / 12, method = "systematic_mr")
  expect_identical(J[2, 3], 0)
  expect_equal(J, oracle_mr(a, 12), tolerance = 1e-13)
})
