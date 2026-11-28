# CPS with targets far in the tails: a pik near 0, or a pik near 1 whose
# exclusion probability is small, is calibrated on its own scale. The
# oracle is the law enumerated from the stored odds, which does not use
# the calibration.

## Oracle

# Exact law of the design: every sample of the working size, weighted by
# the product of its odds. In the complement design a unit is in the
# original sample when it is out of the working one, so each probability
# is a sum over samples, never 1 minus a sum.
cps_law <- function(pik) {
  d <- .Call(sondage:::C_cps_design, pik)
  N <- length(pik)
  n <- round(sum(pik))
  k <- if (d$use_complement == 1L) N - n else n
  S <- combn(N, k)
  lp <- colSums(matrix(log(d$w)[S], nrow = nrow(S)))
  p <- exp(lp - max(lp))
  p <- p / sum(p)
  J <- matrix(0, N, N)
  out <- numeric(N)
  for (c in seq_len(ncol(S))) {
    s <- if (d$use_complement == 1L) setdiff(seq_len(N), S[, c]) else S[, c]
    J[s, s] <- J[s, s] + p[c]
    out[-s] <- out[-s] + p[c]
  }
  list(inc = diag(J), exc = out, joint = J)
}

# Relative error on the small side of each unit: pik below 1/2, 1 - pik
# above
small_side_error <- function(pik, law) {
  ifelse(pik < 0.5, law$inc / pik - 1, law$exc / (1 - pik) - 1)
}

## The reported frame

test_that("a target of 1e-14 is met, and its joint row matches the law", {
  # Calibrated with an absolute tolerance and odds floored at 1e-10, unit
  # 1 was drawn with probability 4.85e-11, 4,854 times its target, and
  # its joint row was clipped to 1e-14
  pik <- c(1e-14, 0.5, 0.6, 0.9 - 1e-14)
  expect_no_warning(s <- unequal_prob_wor(pik, method = "cps"))
  law <- cps_law(pik)
  expect_lt(max(abs(small_side_error(pik, law))), 1e-6)
  J <- joint_inclusion_prob(s)
  off <- row(J) != col(J)
  expect_lt(max(abs(J[off] / law$joint[off] - 1)), 1e-6)
  # Each row of the joint matrix sums to (n - 1) pik
  expect_lt(max(abs(rowSums(J) - diag(J) - diag(J)) / diag(J)), 1e-6)
})

## Sweeps

test_that("small targets are met in the direct and the complement design", {
  checked <- 0L
  for (cfg in list(c(N = 4, n = 2), c(N = 10, n = 3), c(N = 12, n = 8))) {
    N <- cfg[["N"]]
    n <- cfg[["n"]]
    set.seed(N)
    for (t in c(1e-4, 1e-8, 1e-11, 1e-16, 1e-30, 1e-300)) {
      repeat {
        base <- runif(N - 1, 0.1, 0.9)
        base <- base * (n - t) / sum(base)
        if (all(base < 0.98)) break
      }
      pik <- c(t, base)
      # The C code attaches a diagnostic, from which R warns, when the
      # calibration stops short
      d <- .Call(sondage:::C_cps_design, pik)
      expect_null(attr(d, "cps_calibration"))
      expect_identical(d$use_complement, as.integer(n > N - n))
      law <- cps_law(pik)
      expect_lt(abs(law$inc[1] / t - 1), 1e-6)
      expect_lt(max(abs(small_side_error(pik, law))), 1e-6)
      checked <- checked + 1L
    }
  }
  expect_identical(checked, 18L)
})

test_that("a unit near 1 has its exclusion probability met", {
  for (cfg in list(c(N = 12, n = 4), c(N = 12, n = 9))) {
    N <- cfg[["N"]]
    n <- cfg[["n"]]
    set.seed(N + n)
    for (t in c(1e-6, 1e-11, 1e-14)) {
      repeat {
        base <- runif(N - 1, 0.1, 0.9)
        base <- base * (n - 1 + t) / sum(base)
        if (all(base < 0.98)) break
      }
      pik <- c(1 - t, base)
      expect_null(attr(.Call(sondage:::C_cps_design, pik), "cps_calibration"))
      law <- cps_law(pik)
      expect_lt(abs(law$exc[1] / (1 - pik[1]) - 1), 1e-6)
    }
  }
})

test_that("joints with a tiny unit match the law in the complement design", {
  # The complement maps pi_ij = pik_i + pik_j - 1 + q_ij, which kept no
  # digits of a pair near 1e-14; those pairs are now formed in the
  # original domain
  pik <- c(1e-14, 0.7, 0.8, 0.9, 0.6 - 1e-14)
  s <- unequal_prob_wor(pik, method = "cps")
  J <- joint_inclusion_prob(s)
  law <- cps_law(pik)
  off <- row(J) != col(J)
  expect_lt(max(abs(J[off] / law$joint[off] - 1)), 1e-6)
  # The sampled-only route gives the same pairs
  Js <- joint_inclusion_prob(pik, method = "cps", sample = c(1, 3, 4))
  expect_identical(unname(Js), unname(J[c(1, 3, 4), c(1, 3, 4)]))
})

test_that("frames mixing units near 0 and near 1 are met", {
  # The suffix table forms 1 - p as 1 / (1 + w). By subtraction, a unit
  # near 1 kept few digits of it, and the entries that need several such
  # units left out lost them: pool 73 of the review sweep was off by a
  # factor 4.2, with a non-convergence warning, and pool 62 by 1.7e-4
  pools <- list(
    p62 = c(
      0.8625691769842132,
      0.13710062654860267,
      0.99999999999996081,
      6.5047068971141545e-05,
      0.00026514939825211255
    ),
    p73 = c(
      0.00016313588262764585,
      0.99999943581317463,
      0.99999943581317463,
      0.99984081342515041,
      0.99999943581317463,
      0.99999943581317463,
      2.0885961149700387e-19,
      0.99999943581317463,
      0.99999943581317463,
      0.99999943581317463
    )
  )
  for (nm in names(pools)) {
    pik <- pools[[nm]]
    expect_null(
      attr(.Call(sondage:::C_cps_design, pik), "cps_calibration"),
      label = nm
    )
    law <- cps_law(pik)
    expect_lt(max(abs(small_side_error(pik, law))), 1e-6, label = nm)
  }
})

## Draws

test_that("draws follow the calibrated law in the tails", {
  # A unit at 1e-3 sits at the switch to the relative scale; its draw
  # frequency must match the target
  pik <- c(1e-3, 0.4, 0.6, 1 - 1e-3)
  set.seed(5)
  s <- unequal_prob_wor(pik, method = "cps", nrep = 200000)
  freq <- tabulate(s$sample, 4) / 200000
  se <- sqrt(pik * (1 - pik) / 200000)
  expect_lt(max(abs(freq - pik) / se), 4.5)
})

## Odds outside the range of a double

# In the complement design (more than half of the units selected) a unit
# has working odds of about 1 / pik. Below a pik of about 5.6e-309 they
# were Inf, the unit came out in every sample, and its joint probability
# with another tiny unit was 0.357 against a pik of 1e-310.

cps_tiny_routes <- function(p) {
  list(
    single = function() unequal_prob_wor(p, method = "cps"),
    batch = function() unequal_prob_wor(p, method = "cps", nrep = 5),
    joint = function() joint_inclusion_prob(p, method = "cps"),
    joint_sub = function() {
      joint_inclusion_prob(p, method = "cps", sample = c(2, 1, 3))
    }
  )
}

test_that("odds beyond the largest double are refused on every route", {
  seen <- character()
  for (t in c(1e-309, 1e-310, 1e-320)) {
    frames <- list(
      two = c(t, t, rep(5 / 6, 6)),
      one = c(t, 0.5, rep(0.9, 5))
    )
    for (fn in names(frames)) {
      routes <- cps_tiny_routes(frames[[fn]])
      for (rn in names(routes)) {
        set.seed(11)
        before <- .Random.seed
        e <- expect_error(routes[[rn]](), class = "sondage_error_invalid_pik")
        expect_identical(e$unit, 1L)
        expect_identical(e$pik, t)
        expect_identical(.Random.seed, before)
        seen <- c(seen, paste(format(t), fn, rn))
      }
    }
  }
  expect_length(unique(seen), 3 * 2 * 4)
})

test_that("the smallest normal doubles are still drawn in the complement", {
  # Rung 2: the law enumerated from the stored odds. A pair of a tiny
  # unit with an ordinary one has probability 2 / 3 of the tiny pik on
  # this frame (the other unit is in 4 of the 6 samples that hold the
  # tiny one, up to terms of the order of pik).
  t <- 1e-308
  p <- c(t, t, rep(5 / 6, 6))
  law <- cps_law(p)
  expect_equal(law$inc[1] / t, 1, tolerance = 1e-6)
  J <- joint_inclusion_prob(p, method = "cps")
  expect_true(all(is.finite(J)))
  expect_equal(J[1, 3:8] / t, law$joint[1, 3:8] / t, tolerance = 1e-8)
  expect_equal(J[1, 3] / t, 2 / 3, tolerance = 1e-8)
  set.seed(3)
  s <- unequal_prob_wor(p, method = "cps", nrep = 500)
  expect_false(any(s$sample %in% 1:2))
})

test_that("a subnormal pik is drawn when the design is not a complement", {
  t <- 1e-320
  p <- c(t, t, rep(1 / 3, 6))
  d <- .Call(sondage:::C_cps_design, p)
  expect_identical(d$use_complement, 0L)
  set.seed(3)
  s <- suppressWarnings(
    unequal_prob_wor(p, method = "cps", nrep = 500),
    classes = "sondage_warning_cps_calibration"
  )
  expect_false(any(s$sample %in% 1:2))
  J <- suppressWarnings(
    joint_inclusion_prob(p, method = "cps"),
    classes = "sondage_warning_cps_calibration"
  )
  expect_true(all(is.finite(J)))
  expect_true(all(J[1, 3:8] > 0 & J[1, 3:8] < t))
})

test_that("the warning prints the relative tolerance of a subnormal target", {
  # A target of 1e-320 holds three digits, so its relative tolerance of
  # 1e-6 is out of reach. The absolute tolerance divided by the target
  # is 0 for it, and the message said "a relative tolerance of 0e+00".
  p <- c(1e-320, 1e-320, rep(1 / 3, 6))
  w <- expect_warning(
    joint_inclusion_prob(p, method = "cps"),
    class = "sondage_warning_cps_calibration"
  )
  expect_true(w$worst_relative)
  expect_identical(w$worst_tolerance, 0)
  expect_match(conditionMessage(w), "relative tolerance of 1e-06", fixed = TRUE)
})
