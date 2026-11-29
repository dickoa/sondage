# Stratum sums that decide fixed sizes and takes do not depend on the
# platform's sum()
#
# sum() accumulates in long double, which is a 64-bit double on arm64.
# There two strata of 30,000 units at 0.1 summed 1.6e-9 away from 3,000,
# above the tolerance of the whole-sum check, so a stratified balanced
# draw warned and lost its fixed size on that platform only. The take
# bounds of a fractional stratum came from rowsum(), which adds in plain
# doubles everywhere, so a stratum summing just above 3,000 was held to
# 2,999 or 3,000.

## Helpers

# The plain double running sum, as sum() gives it on arm64
sum64 <- function(v) Reduce(`+`, v)

# A copy of a sondage helper whose sum() is the arm64 one
arm64_copy <- function(name) {
  f <- get(name, envir = asNamespace("sondage"))
  environment(f) <- list2env(
    list(sum = sum64),
    parent = asNamespace("sondage")
  )
  f
}

# Stratum size and take helpers with the arm64 sum()
local_arm64_sums <- function(env = parent.frame()) {
  local_mocked_bindings(
    .check_stratum_sizes = arm64_copy(".check_stratum_sizes"),
    .check_cube_takes = arm64_copy(".check_cube_takes"),
    .stratum_takes = arm64_copy(".stratum_takes"),
    .package = "sondage",
    .env = env
  )
}

# Two strata of 30,000 units at 0.1: each sums to 3,000
long_pik <- rep(0.1, 60000)
long_strata <- rep(c("a", "b"), each = 30000)
long_tol <- 64 * .Machine$double.eps * (30000 + 3000)

# Takes per stratum of a vector of unit indices, keyed by label
takes <- function(units) {
  as.vector(table(factor(long_strata[units], levels = c("a", "b"))))
}

## Per-stratum compensated sums

test_that("stratum sums are exact on long inexact strata", {
  x <- c(rep(0.7, 1e5), rep(0.1, 30000), 0, 0)
  codes <- rep(c(2L, 1L, 3L), c(1e5, 30000, 2))
  # Closed forms: 3,000, 70,000 and an all-zero stratum
  expect_identical(sondage:::.stratum_sums(x, codes, 3L), c(3000, 70000, 0))
  expect_gt(abs(sum64(rep(0.7, 1e5)) - 70000), 1e-8)
  # Integer input, an overflow, and no units at all
  expect_identical(
    sondage:::.stratum_sums(c(1L, 0L, 1L), c(1, 1, 2), 2),
    c(1, 1)
  )
  expect_identical(
    sondage:::.stratum_sums(c(1e308, 1e308, 1), c(1, 1, 2), 2),
    c(Inf, 1)
  )
  expect_identical(
    sondage:::.stratum_sums(numeric(0), integer(0), 0),
    numeric(0)
  )
  expect_error(sondage:::.stratum_sums(1, 2L, 1L), "outside 1 to 1")
  expect_error(sondage:::.stratum_sums(1:2, 1L, 1L), "length")
})

## Classification and fixed size under the arm64 sum()

test_that("long equal-chance strata stay whole under a 64-bit sum()", {
  # The fixture reaches the case: the 64-bit stratum sum misses
  expect_gt(abs(sum64(rep(0.1, 30000)) - 3000), long_tol)
  local_arm64_sums()
  expect_no_warning(
    w <- sondage:::.check_stratum_sizes(long_pik, long_strata)
  )
  expect_identical(w, c(TRUE, TRUE))
  expect_no_warning(
    w <- sondage:::.check_stratum_sizes(long_pik, long_strata, what = "hits")
  )
  expect_identical(w, c(TRUE, TRUE))
})

test_that("a stratified cube keeps its fixed size under a 64-bit sum()", {
  local_arm64_sums()
  set.seed(1)
  aux <- matrix(runif(60000), ncol = 1)

  expect_no_warning(
    d <- balanced_wor(long_pik, aux = aux, strata = long_strata)
  )
  expect_true(d$fixed_size)
  expect_identical(d$n, 6000L)
  expect_identical(takes(d$sample), c(3000L, 3000L))

  expect_no_warning(
    d <- balanced_wor(long_pik, aux = aux, strata = long_strata, nrep = 2)
  )
  expect_true(d$fixed_size)
  expect_identical(d$n, 6000L)
  expect_identical(dim(d$sample), c(6000L, 2L))
  for (j in 1:2) {
    expect_identical(takes(d$sample[, j]), c(3000L, 3000L))
  }
})

test_that("a stratified balanced_wr keeps its fixed size under a 64-bit sum()", {
  local_arm64_sums()
  set.seed(2)
  aux <- matrix(runif(60000), ncol = 1)
  by_stratum <- function(h) as.vector(rowsum(h, long_strata))

  expect_no_warning(d <- balanced_wr(long_pik, aux = aux, strata = long_strata))
  expect_true(d$fixed_size)
  expect_identical(d$n, 6000L)
  expect_identical(by_stratum(d$hits), c(3000L, 3000L))

  expect_no_warning(
    d <- balanced_wr(long_pik, aux = aux, strata = long_strata, nrep = 2)
  )
  expect_true(d$fixed_size)
  expect_identical(d$n, 6000L)
  expect_identical(dim(d$sample), c(6000L, 2L))
  expect_identical(dim(d$hits), c(60000L, 2L))
  for (j in 1:2) {
    expect_identical(by_stratum(d$hits[, j]), c(3000L, 3000L))
  }
})

test_that("integer pik reach the stratified checks", {
  pik <- c(1L, 0L, 1L, 0L)
  expect_identical(
    sondage:::.check_stratum_sizes(pik, c(1, 1, 2, 2)),
    c(TRUE, TRUE)
  )
  d <- balanced_wor(pik, aux = matrix(1:4), strata = c(1, 1, 2, 2))
  expect_identical(sort(d$sample), c(1L, 3L))
  expect_identical(d$n, 2L)
})

## Take bounds of a fractional stratum

test_that("a fractional stratum just above a whole number allows it and one more", {
  # Stratum "big" sums to 3000 + 1e-9, beyond the tolerance of a whole
  # sum; "small" sums to 1 - 1e-9. The total is 3001.
  x <- c(rep(0.1, 29999L), 0.1 + 1e-9, 0.6, 0.4 - 1e-9)
  codes <- rep(1:2, c(30000L, 2L))
  labels <- c("big", "small")
  # A plain double sum puts "big" below 3000
  expect_lt(sum64(x[1:30000]), 3000)
  whole <- suppressWarnings(
    sondage:::.check_stratum_sizes(x, labels[codes])
  )
  expect_identical(whole, c(FALSE, FALSE))
  check <- function(drawn, wr) {
    sondage:::.check_cube_takes(
      drawn,
      x,
      codes,
      labels,
      whole,
      1e-10,
      wr,
      n = 3001L
    )
  }
  counts <- function(units) tabulate(units, nbins = length(x))

  for (wr in c(FALSE, TRUE)) {
    as_drawn <- if (wr) counts else identity
    expect_no_error(check(as_drawn(1:3001), wr))
    expect_no_error(check(as_drawn(c(1:3000, 30001L)), wr))
    e <- tryCatch(
      check(as_drawn(c(1:2999, 30001L)), wr),
      error = function(e) e
    )
    expect_s3_class(e, "sondage_error_invalid_sample")
    expect_identical(e$strata, "big")
    expect_identical(e$expected, 3000L)
    expect_identical(e$expected_max, 3001L)
    expect_identical(e$realized, 2999L)
  }
})

## Registered methods

test_that("a registered method gets the whole size and takes under a 64-bit sum()", {
  seen <- new.env()
  per_stratum <- function(pik, n, aux = NULL, strata = NULL, ...) {
    seen$n <- n
    seen$strata <- strata
    unlist(
      lapply(split(seq_along(pik), strata), function(units) {
        units[sample.int(length(units), round(sum(pik[units])))]
      }),
      use.names = FALSE
    )
  }
  first_n <- function(pik, n, aux = NULL, strata = NULL, ...) seq_len(n)
  register_method(
    "st_sums_split",
    type = "balanced_wor",
    sample_fn = per_stratum,
    supports_strata = TRUE
  )
  register_method(
    "st_sums_first",
    type = "balanced_wor",
    sample_fn = first_n,
    supports_strata = TRUE
  )
  on.exit(unregister_method("st_sums_split"), add = TRUE)
  on.exit(unregister_method("st_sums_first"), add = TRUE)
  local_arm64_sums()

  set.seed(3)
  expect_no_warning(
    d <- balanced_wor(long_pik, strata = long_strata, method = "st_sums_split")
  )
  expect_identical(seen$n, 6000L)
  expect_identical(seen$strata, rep(1:2, each = 30000))
  expect_true(d$fixed_size)
  expect_identical(d$n, 6000L)
  expect_identical(takes(d$sample), c(3000L, 3000L))

  e <- tryCatch(
    balanced_wor(long_pik, strata = long_strata, method = "st_sums_first"),
    error = function(e) e
  )
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$strata, c("a", "b"))
  expect_identical(e$expected, c(3000L, 3000L))
  expect_identical(e$realized, c(6000L, 0L))
})
