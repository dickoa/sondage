## Boundary tolerance of the balanced walks and the check of the takes
##
## The walks set a working value within eps of 0 or 1 to that value,
## which moves a unit's inclusion probability or expected hit by up to
## eps. At eps = 0.1 the review frame below showed a bias of 14 standard
## errors. eps is now bounded by 1e-6, and the take of every stratum is
## checked, also when other strata have a sum that is not whole.

review_hits <- c(0.725, 0.32, 0.585, 0.37)
review_aux <- c(2, 1, 1, 0)

test_that("an eps above the bound is refused before any random number", {
  set.seed(1)
  N <- 40
  p <- inclusion_prob(runif(N, 1, 3), 10)
  x <- cbind(runif(N), runif(N))
  st <- rep(1:2, each = 20)
  pst <- unlist(lapply(split(p, st), function(z) z * 5 / sum(z)))
  h <- p * 1.6
  h <- h * round(sum(h)) / sum(h)
  calls <- list(
    cube = function(eps) balanced_wor(p, x, eps = eps),
    cube_batch = function(eps) balanced_wor(p, x, eps = eps, nrep = 3),
    cube_strata = function(eps) balanced_wor(pst, x, strata = st, eps = eps),
    cube_bounds = function(eps) {
      balanced_wor(p, x, eps = eps,
                   bounds = list(B = cbind(as.numeric(st == 1)),
                                 lower = 4, upper = 6))
    },
    lpm2 = function(eps) balanced_wor(p, spread = x, method = "lpm2", eps = eps),
    lpm2_batch = function(eps) {
      balanced_wor(p, spread = x, method = "lpm2", eps = eps, nrep = 3)
    },
    scps = function(eps) balanced_wor(p, spread = x, method = "scps", eps = eps),
    wr = function(eps) balanced_wr(h, x, eps = eps),
    wr_batch = function(eps) balanced_wr(h, x, eps = eps, nrep = 3),
    wr_strata = function(eps) balanced_wr(h, x, strata = st, eps = eps)
  )
  checked <- character(0)
  for (nm in names(calls)) {
    set.seed(2)
    before <- .Random.seed
    expect_error(
      suppressWarnings(calls[[nm]](2e-6)),
      "must be at most 1e-06",
      class = "sondage_error",
      info = nm
    )
    expect_identical(.Random.seed, before, info = nm)
    expect_no_error(suppressWarnings(calls[[nm]](1e-6)))
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(calls))
})

test_that("the default eps leaves the review frame unbiased (rung 3)", {
  skip_on_cran()
  # Monte Carlo against the exact target, |z| < 4 fixed in advance, at
  # the largest eps allowed and at the default
  nrep <- 1e5
  for (eps in c(1e-6, 1e-10)) {
    set.seed(9841)
    hits <- balanced_wr(review_hits, review_aux, eps = eps, nrep = nrep)$hits
    z <- (rowMeans(hits) - review_hits) / (apply(hits, 1, sd) / sqrt(nrep))
    expect_lt(max(abs(z)), 4, label = paste("cube WR, eps", eps))

    set.seed(9841)
    S <- balanced_wor(review_hits, review_aux, eps = eps, nrep = nrep)$sample
    I <- matrix(tabulate(S + 4L * (col(S) - 1L), nbins = 4L * nrep), 4)
    z <- (rowMeans(I) - review_hits) / (apply(I, 1, sd) / sqrt(nrep))
    expect_lt(max(abs(z)), 4, label = paste("cube WOR, eps", eps))

    set.seed(9841)
    S <- balanced_wor(review_hits, spread = cbind(review_aux),
                      method = "lpm2", eps = eps, nrep = nrep)$sample
    I <- matrix(tabulate(S + 4L * (col(S) - 1L), nbins = 4L * nrep), 4)
    z <- (rowMeans(I) - review_hits) / (apply(I, 1, sd) / sqrt(nrep))
    expect_lt(max(abs(z)), 4, label = paste("lpm2, eps", eps))
  }
})

## The checks below call the validator on constructed draws, since the
## bound on eps makes a wrong take unreachable through the dispatchers
## on frames of this size.

check_takes <- function(drawn, chance, strata, wr = FALSE) {
  whole <- if (is.null(strata)) {
    TRUE
  } else {
    suppressWarnings(sondage:::.check_stratum_sizes(chance, strata))
  }
  sondage:::.check_cube_takes(
    drawn, chance,
    if (!is.null(strata)) sondage:::.check_strata(strata, length(chance)),
    if (!is.null(strata)) sondage:::.strata_labels(strata),
    whole, 1e-10, wr = wr
  )
}

test_that("a whole stratum's take is checked when other strata are not whole", {
  # Stratum 1 sums to 2, strata 2 and 3 to 0.5 each, so the design has a
  # random size and the check used to return early
  pik <- rep(0.5, 6)
  st <- c(1, 1, 1, 1, 2, 3)
  expect_silent(check_takes(c(1L, 2L, 5L), pik, st))
  expect_silent(check_takes(c(1L, 2L), pik, st))
  err <- expect_error(check_takes(c(1L, 2L, 3L), pik, st),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$strata, "1")
  expect_identical(err$expected, 2L)
  expect_identical(err$expected_max, 2L)
  expect_identical(err$realized, 3L)
  expect_identical(err$replicate, NA_integer_)

  # The same draws as a list batch, the second replicate wrong
  err <- expect_error(
    check_takes(list(c(1L, 2L, 5L), c(1L, 2L, 3L, 6L)), pik, st),
    class = "sondage_error_invalid_sample"
  )
  expect_identical(err$replicate, 2L)

  # WR: hit counts
  expect_silent(check_takes(c(2L, 0L, 0L, 0L, 1L, 0L), pik, st, wr = TRUE))
  err <- expect_error(
    check_takes(c(1L, 0L, 0L, 0L, 1L, 1L), pik, st, wr = TRUE),
    class = "sondage_error_invalid_sample"
  )
  expect_identical(err$realized, 1L)
})

test_that("a fractional stratum takes its floor or its ceiling", {
  # Sums 1.5, 1.5 and 2: takes 1 or 2, 1 or 2, and exactly 2
  pik <- c(0.5, 0.5, 0.5, 0.75, 0.75, 0.5, 0.5, 0.5, 0.5)
  st <- c(1, 1, 1, 2, 2, 3, 3, 3, 3)
  expect_silent(check_takes(c(1L, 4L, 6L, 7L), pik, st))
  expect_silent(check_takes(c(1L, 2L, 4L, 5L, 6L, 7L), pik, st))
  err <- expect_error(check_takes(c(1L, 2L, 3L, 4L, 6L, 7L), pik, st),
                      class = "sondage_error_invalid_sample")
  expect_match(conditionMessage(err), "stratum 1: 3, expected 1 or 2")
  expect_identical(err$expected, 1L)
  expect_identical(err$expected_max, 2L)
  err <- expect_error(check_takes(c(4L, 6L, 7L), pik, st),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$strata, "1")
  expect_identical(err$realized, 0L)

  # A fractional stratum may take 0 when its floor is 0
  pik0 <- c(0.2, 0.2, 0.8, 0.8)
  expect_silent(check_takes(c(3L, 4L), pik0, c(1, 1, 2, 2)))
})

test_that("stratum labels are reported as the caller wrote them", {
  # Interleaved, nonconsecutive labels 7 and 3, and a stratum of
  # deterministic units only
  pik <- c(0.5, 1, 0.5, 1, 0.5, 0, 0.5, 0)
  st <- c(7, 3, 7, 3, 7, 5, 7, 5)
  expect_silent(check_takes(c(1L, 2L, 4L, 5L), pik, st))
  # Total right, takes wrong in strata 3 and 7
  err <- expect_error(check_takes(c(1L, 2L, 3L, 5L), pik, st),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$strata, c("3", "7"))
  expect_identical(err$expected, c(2L, 2L))
  expect_identical(err$realized, c(1L, 3L))
  # A unit at pik = 0 in the stratum that holds only such units
  err <- expect_error(check_takes(c(1L, 2L, 5L, 6L), pik, st),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$strata, c("3", "5"))
})

test_that("an unstratified total is checked on every form of draw", {
  pik <- rep(0.5, 6)
  expect_silent(check_takes(c(1L, 4L, 5L), pik, NULL))
  expect_error(check_takes(c(1L, 4L), pik, NULL),
               class = "sondage_error_invalid_sample")
  expect_error(check_takes(list(c(1L, 4L, 5L), 1:4), pik, NULL),
               class = "sondage_error_invalid_sample")
  # A matrix batch reports a short replicate through bad_size, which is
  # read before any column
  m <- matrix(c(1L, 4L, 5L, 2L, 3L, 6L), 3)
  expect_silent(check_takes(m, pik, NULL))
  attr(m, "bad_size") <- c(2L, 2L)
  err <- expect_error(check_takes(m, pik, NULL),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$replicate, 2L)
  expect_error(check_takes(c(1L, 1L, 0L, 0L, 0L, 0L), pik, NULL, wr = TRUE),
               class = "sondage_error_invalid_sample")
})

test_that("a sparse batch is checked without an N x nrep table", {
  # The timing (0.150 s and 369 MB before, 0.024 s and 38 MB after, for
  # N = 200,000 and 150 replicates) is a measurement, not a test
  N <- 2e5
  p <- numeric(N)
  p[c(10, 5e4, 1e5, 1.9e5)] <- 0.5
  set.seed(3)
  s <- balanced_wor(p, nrep = 150)
  expect_identical(dim(s$sample), c(2L, 150L))
  expect_true(all(s$sample %in% c(10, 5e4, 1e5, 1.9e5)))
  st <- rep(1:2, length.out = N)
  set.seed(3)
  s <- balanced_wor(p, strata = st, nrep = 20)
  expect_identical(dim(s$sample), c(2L, 20L))
})

test_that("the stratum warning names hits for balanced_wr()", {
  # Stratum sums 1, 0.5 and 1.5
  h <- c(0.5, 0.5, 0.25, 0.25, 0.75, 0.75)
  set.seed(4)
  expect_warning(
    balanced_wr(h, strata = c(1, 1, 2, 2, 3, 3), nrep = 5),
    "sum\\(hits\\)",
    class = "sondage_warning_stratum_size_not_integer"
  )
})

## Takes tabulated by blocks of replicates
##
## One table of H strata by nrep replicates cost 4 * H * nrep bytes, and
## its size overflowed an integer above 2^31 cells. The blocks are made
## small here so that a few replicates span several of them.

test_that("stratum takes are checked in every block of replicates", {
  pik <- rep(0.5, 8)
  st <- rep(1:4, each = 2)
  good <- c(1L, 3L, 5L, 7L)
  bad <- c(1L, 2L, 5L, 7L)  # two units of stratum 1, none of stratum 2
  seen <- character()
  for (cells in c(4L, 8L, 12L, 4194304L)) {
    local_mocked_bindings(.take_block = cells, .package = "sondage")
    for (at in c(1L, 2L, 3L, 6L, 7L)) {
      cols <- replicate(7, good, simplify = FALSE)
      expect_silent(check_takes(do.call(cbind, cols), pik, st))
      expect_silent(check_takes(cols, pik, st))
      cols[[at]] <- bad
      for (shape in c("matrix", "list")) {
        drawn <- if (shape == "matrix") do.call(cbind, cols) else cols
        err <- expect_error(check_takes(drawn, pik, st),
                            class = "sondage_error_invalid_sample")
        expect_identical(err$replicate, at)
        expect_identical(err$strata, c("1", "2"))
        expect_identical(err$realized, c(2L, 0L))
        expect_identical(err$expected, c(1L, 1L))
        seen <- c(seen, paste(cells, at, shape))
      }
    }
  }
  expect_length(unique(seen), 4 * 5 * 2)
})

test_that("the first wrong replicate is reported across blocks", {
  local_mocked_bindings(.take_block = 4L, .package = "sondage")
  pik <- rep(0.5, 8)
  st <- rep(1:4, each = 2)
  cols <- replicate(6, c(1L, 3L, 5L, 7L), simplify = FALSE)
  cols[[2]] <- c(1L, 3L, 5L, 6L)
  cols[[5]] <- c(1L, 2L, 5L, 7L)
  err <- expect_error(check_takes(cols, pik, st),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$replicate, 2L)
  expect_identical(err$strata, c("3", "4"))
})

test_that("a list batch of unequal sizes is split at the right units", {
  # Strata 1 and 2 are whole, stratum 3 sums to 0.5 and takes 0 or 1, so
  # the replicates have 2 or 3 units
  local_mocked_bindings(.take_block = 6L, .package = "sondage")
  pik <- c(0.5, 0.5, 0.5, 0.5, 0.5)
  st <- c(1, 1, 2, 2, 3)
  draws <- list(c(1L, 3L), c(2L, 4L, 5L), c(1L, 4L), c(2L, 3L, 5L),
                c(1L, 3L, 5L))
  expect_silent(check_takes(draws, pik, st))
  draws[[4]] <- c(3L, 4L, 5L)
  err <- expect_error(check_takes(draws, pik, st),
                      class = "sondage_error_invalid_sample")
  expect_identical(err$replicate, 4L)
  expect_identical(err$strata, c("1", "2"))
})

test_that("more cells than an integer holds are checked without a table", {
  # 50,000 strata of one unit by 44,000 replicates is 2.2e9 cells. Each
  # block here is one replicate. Only the first replicates are run, since
  # the full check walks every cell.
  H <- 50000L
  p <- c(1, rep(0, H - 1L))
  drawn <- matrix(1L, nrow = 1L, ncol = 40L)
  expect_silent(
    sondage:::.check_cube_takes(drawn, p, seq_len(H),
                                as.character(seq_len(H)), rep(TRUE, H),
                                1e-10, wr = FALSE)
  )
  drawn[1L, 37L] <- 2L
  err <- expect_error(
    sondage:::.check_cube_takes(drawn, p, seq_len(H),
                                as.character(seq_len(H)), rep(TRUE, H),
                                1e-10, wr = FALSE),
    class = "sondage_error_invalid_sample"
  )
  expect_identical(err$replicate, 37L)
})
