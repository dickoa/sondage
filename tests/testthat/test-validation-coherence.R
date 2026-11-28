capture_error <- function(expr) {
  tryCatch(
    {
      force(expr)
      NULL
    },
    error = identity
  )
}

test_that("choice errors identify the public argument and hide internal calls", {
  err <- capture_error(equal_prob_wor(10, 2, method = "not-a-method"))
  expect_match(conditionMessage(err), "'method' must be one of", fixed = TRUE)
  expect_null(conditionCall(err))

  err <- capture_error(
    register_method("bad-choice", type = "other", sample_fn = identity)
  )
  expect_match(conditionMessage(err), "'type' must be one of", fixed = TRUE)
  expect_null(conditionCall(err))
})

test_that("an unambiguous abbreviation still matches, with a warning", {
  # Abbreviations are deprecated; they keep working for now
  expect_warning(
    s <- equal_prob_wor(10, 2, method = "sys"),
    class = "sondage_warning_partial_match"
  )
  expect_identical(s$method, "systematic")
  expect_warning(
    w <- unequal_prob_wr(c(1, 1), method = "multi"),
    class = "sondage_warning_partial_match"
  )
  expect_identical(w$method, "multinomial")
})

test_that("documented numeric vectors reject dimensional input", {
  expect_error(
    unequal_prob_wor(matrix(c(0.5, 0.5), ncol = 1), method = "cps"),
    "'pik' must be a numeric vector",
    fixed = TRUE
  )
  expect_error(
    unequal_prob_wr(matrix(c(1, 1), ncol = 1), method = "multinomial"),
    "'hits' must be a numeric vector",
    fixed = TRUE
  )
  expect_error(
    inclusion_prob(matrix(1:4, ncol = 2), 2),
    "'x' must be a numeric vector",
    fixed = TRUE
  )
  expect_error(
    expected_hits(matrix(1:4, ncol = 2), 2),
    "'x' must be a numeric vector",
    fixed = TRUE
  )
  expect_error(
    equal_prob_wor(4, 2, method = "bernoulli", prn = matrix(rep(0.5, 4))),
    "'prn' must be a numeric vector",
    fixed = TRUE
  )
})

test_that("documented scalar numbers reject dimensional input", {
  expect_error(equal_prob_wor(matrix(4), 2), "single numeric value")
  expect_error(equal_prob_wor(4, matrix(2)), "single numeric value")
  expect_error(equal_prob_wor(4, 2, nrep = matrix(1)), "single numeric value")
  expect_error(he_jip(c(0.5, 0.5), eps = matrix(1e-6)), "single numeric value")

  s <- unequal_prob_wr(c(1, 1), method = "chromy")
  expect_error(
    joint_expected_hits(s, nsim = matrix(10)),
    "single numeric value"
  )
})

test_that("auxiliary inputs retain useful coercions and reject non-numeric data", {
  pik <- rep(0.5, 4)
  expect_s3_class(balanced_wor(pik, aux = 1:4), "balanced")
  expect_s3_class(
    balanced_wor(pik, aux = data.frame(x = 1:4)),
    "balanced"
  )

  err <- capture_error(balanced_wor(pik, aux = list(1:4)))
  expect_match(conditionMessage(err), "numeric vector or matrix")
  expect_null(conditionCall(err))

  expect_error(
    balanced_wor(
      pik,
      bounds = list(B = matrix(1, nrow = 4), lower = matrix(0), upper = 4)
    ),
    "numeric vector of length"
  )
})

test_that("strata must be a positive integer-valued numeric vector", {
  pik <- rep(0.5, 4)
  expect_error(
    balanced_wor(pik, strata = c(1.9, 1.9, 2.1, 2.1)),
    "positive integers"
  )
  expect_error(
    balanced_wor(pik, strata = matrix(c(1, 1, 2, 2), ncol = 1)),
    "a vector of positive integers, a character vector or a factor"
  )
  # A factor is accepted since 0.17.0 (see test-balanced-strata-labels.R)
  expect_s3_class(
    balanced_wor(pik, strata = factor(c(1, 1, 2, 2))),
    "balanced"
  )
  expect_s3_class(
    balanced_wor(pik, strata = c(10, 10, 42, 42)),
    "balanced"
  )
})

test_that("logical flags and QR tolerance are validated explicitly", {
  wor <- equal_prob_wor(4, 2)
  expect_error(
    joint_inclusion_prob(wor, sampled_only = NA),
    "'sampled_only' must be TRUE or FALSE",
    fixed = TRUE
  )
  expect_error(
    sampling_cov(wor, weighted = "yes"),
    "'weighted' must be TRUE or FALSE",
    fixed = TRUE
  )

  pik <- rep(0.5, 4)
  expect_error(
    balanced_wor(pik, aux = 1:4, condition_aux = "yes"),
    "'condition_aux' must be TRUE or FALSE",
    fixed = TRUE
  )
  expect_error(
    balanced_wor(pik, aux = 1:4, qr_tol = -1),
    "'qr_tol' must be non-negative",
    fixed = TRUE
  )
  expect_error(
    balanced_wor(pik, aux = 1:4, qr_tol = c(0, 1e-7)),
    "single numeric value"
  )
})

test_that("sample_idx is validated before joint-probability computation", {
  pik <- c(0.2, 0.3, 0.5)
  functions <- list(he_jip, hajek_jip)

  for (fn in functions) {
    expect_error(fn(pik, c(0, 2)), "between 1 and length")
    expect_error(fn(pik, c(1.9, 2)), "whole numbers")
    expect_error(fn(pik, c(NA, 2)), "missing values")
    expect_error(fn(pik, c(1, 1)), "duplicate indices")
    expect_equal(dim(fn(pik, integer())), c(0L, 0L))
  }
})

test_that("registry operations share one non-empty name contract", {
  operations <- list(method_spec, is_registered_method, unregister_method)

  for (fn in operations) {
    for (bad in list(NA_character_, "", 1, c("a", "b"))) {
      err <- capture_error(fn(bad))
      expect_match(conditionMessage(err), "non-empty character string")
      expect_null(conditionCall(err))
    }
  }
})

## Sizes beyond the integer range

test_that("a sample size above the integer range is refused before C", {
  big <- .Machine$integer.max + 1
  for (m in c("chromy", "multinomial", "systematic_mr")) {
    expect_no_warning(expect_error(
      unequal_prob_wr(c(big, 0), method = m),
      "exceeds the largest supported sample size"
    ))
  }
  for (m in c("srs", "systematic", "bernoulli")) {
    expect_no_warning(expect_error(
      equal_prob_wor(big, 2, method = m),
      "'N' = 2.14748e\\+09 exceeds the largest supported integer"
    ))
  }
  expect_no_warning(expect_error(
    equal_prob_wr(10, big),
    "exceeds the largest supported integer"
  ))
})

## Edited design objects before a sampled-only query

test_that("sampled-only queries refuse units the compiled code cannot index", {
  # The submatrix code indexes the population by $sample. An index out of
  # range read outside pik, and a duplicate left a CPS pair uncomputed.
  p <- c(0.3, 0.3 + 1e-9, 0.4, 0.5, 0.5)
  p <- p * 2 / sum(p)
  for (m in c("cps", "sampford", "systematic", "brewer", "poisson")) {
    s <- unequal_prob_wor(p, method = m)
    for (bad in list(c(1L, 1L), c(0L, 2L), c(2L, 7L), c(1, NA))) {
      s$sample <- bad
      expect_error(
        joint_inclusion_prob(s, sampled_only = TRUE),
        "distinct unit indices between 1 and N = 5",
        info = paste(m, deparse(bad))
      )
    }
  }
  s <- unequal_prob_wor(p, method = "cps")
  s$sample <- integer(0)
  expect_identical(dim(joint_inclusion_prob(s, sampled_only = TRUE)), c(0L, 0L))

  w <- unequal_prob_wr(c(0.5, 1.5, 1), method = "systematic_mr")
  w$hits <- c(w$hits, 1L, 1L)
  expect_error(
    joint_expected_hits(w, sampled_only = TRUE),
    "one count per unit, N = 3"
  )
})

test_that("the systematic_mr kernel refuses expected hits it cannot split", {
  # The R entry points refuse these first. Called directly, the kernel
  # used to cast them to int, which is undefined.
  expect_error(
    .Call(C_up_wr_systematic, c(2147483648, 0), 1L),
    "do not add up"
  )
  expect_error(.Call(C_up_wr_systematic, c(NaN, 1), 1L), "do not add up")
  expect_error(.Call(C_wr_systematic_jeh, c(Inf, 1), 1L), "do not add up")
})

## Sizes at the edge of the whole-number tolerance
##
## n = 1e-9 is within the tolerance of 0: the positivity test ran before
## the rounding and a fixed-size design came back empty. The relative
## tolerance passed one half from about 3.4e7 on, so 100000000.5 was a
## whole size. Finite hits whose sum is Inf reached a comparison with NaN
## and failed with a base R error.

test_that("a size that rounds to 0 is refused for a fixed-size design", {
  checked <- character(0)
  calls <- list(
    srs = function(n) equal_prob_wor(5, n),
    systematic = function(n) equal_prob_wor(5, n, method = "systematic"),
    srs_batch = function(n) equal_prob_wor(5, n, nrep = 2),
    wr = function(n) equal_prob_wr(5, n),
    wr_batch = function(n) equal_prob_wr(5, n, nrep = 2)
  )
  for (nm in names(calls)) {
    expect_error(
      calls[[nm]](1e-9),
      "need at least n = 1",
      class = "sondage_error"
    )
    expect_error(calls[[nm]](0), "need at least n = 1", class = "sondage_error")
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(calls))
  # Negative wins over the whole-number test, which wins over zero
  expect_error(equal_prob_wor(5, -1e-9), "non-negative")
  expect_error(equal_prob_wor(5, 0.4), "not close to an integer")
  # A random-size design keeps a tiny expected size
  expect_identical(equal_prob_wor(5, 1e-9, method = "bernoulli")$n, 1e-9)
  # A size within the tolerance of a positive whole number is that number
  expect_identical(equal_prob_wor(5, 2 + 1e-9)$n, 2L)
})

test_that("the whole-number tolerance stays below one half at any size", {
  for (n in c(1e8 + 0.5, 1e8 + 0.25, 2e9 + 0.001, 1e6 + 1e-4)) {
    expect_error(
      expected_hits(1, n),
      "not close to an integer",
      class = "sondage_error"
    )
  }
  expect_error(equal_prob_wor(1e9, 1e8 + 0.5), "not close to an integer")
  # Rounding of a computed size still passes: one ulp at 2e9 is 2.4e-7
  expect_identical(expected_hits(1, 2e9 + 4.8e-7), 2e9)
  expect_identical(expected_hits(1, 3 + 1e-9), 3)
})

test_that("hits whose sum overflows are refused with the input class", {
  big <- c(1e308, 1e308)
  checked <- character(0)
  calls <- list(
    chromy = function() unequal_prob_wr(big),
    multinomial = function() unequal_prob_wr(big, method = "multinomial"),
    systematic_mr = function() unequal_prob_wr(big, method = "systematic_mr"),
    cube = function() balanced_wr(big),
    joint = function() joint_expected_hits(big, method = "chromy")
  )
  for (nm in names(calls)) {
    expect_error(
      calls[[nm]](),
      "not finite",
      class = "sondage_error_invalid_hits"
    )
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(calls))
  # The size measure itself may be that large
  expect_identical(expected_hits(big, 2), c(1, 1))
  expect_identical(inclusion_prob(big, 1), c(0.5, 0.5))
})

## The whole-number check does not depend on the platform's sum()
##
## sum() accumulates in long double, which is a 64-bit double on arm64.
## There a running sum of 100,000 values of 0.7 misses 70,000 by 1.3e-7,
## far above the tolerance of the check, and the frame was refused on
## that platform only.

test_that("a long frame of inexact values passes the whole-number check", {
  x <- rep(0.7, 1e5)
  # The plain double running sum, as sum() gives it on arm64
  plain <- Reduce(`+`, x)
  tol <- 64 * .Machine$double.eps * (length(x) + 70000)
  expect_gt(abs(plain - 70000), tol)
  expect_identical(sondage:::.check_whole_sum(x, "pik"), 70000L)
  expect_identical(sondage:::.check_whole_sum(x, "hits"), 70000L)
  expect_identical(.Call(sondage:::C_sum_compensated, x), 70000)
  # Closed forms: exact sums, signs, and an overflow
  expect_identical(
    .Call(sondage:::C_sum_compensated, c(1, 1e100, 1, -1e100)),
    2
  )
  expect_identical(.Call(sondage:::C_sum_compensated, numeric(0)), 0)
  expect_identical(.Call(sondage:::C_sum_compensated, c(1e308, 1e308)), Inf)
  # A sum that is really off is still refused
  expect_error(
    sondage:::.check_whole_sum(c(x, 1e-6), "pik"),
    class = "sondage_error_invalid_pik"
  )
})
