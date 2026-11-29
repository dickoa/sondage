# Realized takes of the built-in cube: a large eps can move the sample
# size or a stratum's take, and such a draw is refused, never returned.
# The dispatchers refuse eps above 1e-6, under which no frame this small
# moves a take. The drift still adds up over N, so the refusal stays, and
# these tests lift the bound to reach it through the real pipeline.

lift_eps_bound <- function(env = parent.frame()) {
  local_mocked_bindings(.walk_eps_max = 0.49, .package = "sondage", .env = env)
}

## Frames

st2 <- rep(1:2, each = 4)
h8 <- rep(0.5, 8)
x8 <- rep(c(1, 2, 3, 7), 2)

set.seed(2)
st3 <- rep(1:3, each = 6)
pik3 <- runif(18, 0.2, 0.8)
for (k in 1:3) {
  pik3[st3 == k] <- pik3[st3 == k] * 3 / sum(pik3[st3 == k])
}
x3 <- cbind(rgamma(18, 2), runif(18))

# The takes a fixed-size draw must have, per replicate: n in total and,
# with strata, each stratum's whole sum
takes_hold <- function(counts, n, strata = NULL, take = NULL) {
  counts <- as.matrix(counts)
  all(colSums(counts) == n) &&
    (is.null(strata) ||
      all(apply(counts, 2, function(x) all(tapply(x, strata, sum) == take))))
}
wor_counts <- function(s, N) {
  apply(as.matrix(s$sample), 2, tabulate, nbins = N)
}

## Batch sizes come from the validated sum

# The native batches size their output from the integer that the
# whole-sum check returns, and every route reports against that integer
test_that("native balanced WOR batches use the supplied sample size", {
  pik <- rep(0.5, 8)
  strata <- rep(1:2, each = 4)
  spread <- matrix(as.double(seq_along(pik)), ncol = 1L)
  empty <- matrix(numeric(0), nrow = length(pik), ncol = 0L)
  eps <- 1e-10
  nrep <- 2L
  draws <- list(
    cube = function(n) {
      .Call(sondage:::C_cube_batch, pik, pik, empty, numeric(0), eps, nrep, n)
    },
    stratified_cube = function(n) {
      .Call(sondage:::C_cube_stratified_batch, pik, empty, strata, eps, nrep, n)
    },
    lpm2 = function(n) {
      .Call(sondage:::C_lpm2_batch, pik, spread, eps, nrep, n)
    },
    scps = function(n) {
      .Call(sondage:::C_scps_batch, pik, spread, eps, nrep, n)
    }
  )

  set.seed(4)
  for (method in names(draws)) {
    draw <- draws[[method]]
    valid <- draw(4L)
    expect_identical(dim(valid), c(4L, nrep), info = method)
    expect_null(attr(valid, "bad_size", exact = TRUE), info = method)
    for (n in c(3L, 5L)) {
      bad <- draw(n)
      expect_identical(dim(bad), c(n, nrep), info = method)
      expect_identical(
        attr(bad, "bad_size", exact = TRUE),
        c(1L, 4L),
        info = method
      )
    }
    # The size must be one non-negative integer, never coerced
    for (n in list(3.5, 4, "4", c(4L, 4L), integer(0), NA_integer_, -1L)) {
      expect_error(draw(n), "one non-negative integer", info = method)
    }
  }
})

test_that("balanced draws report mismatches against the validated size", {
  local_mocked_bindings(
    .check_whole_sum = function(x, name, tol = NULL) 3L,
    .package = "sondage"
  )
  pik <- rep(0.5, 8)
  strata <- rep(1:2, each = 4)
  spread <- matrix(seq_along(pik), ncol = 1L)
  draws <- list(
    function() balanced_wor(pik, nrep = 2L),
    function() balanced_wor(pik, strata = strata, nrep = 2L),
    function() balanced_wor(pik, spread = spread, method = "lpm2", nrep = 2L),
    function() balanced_wor(pik, spread = spread, method = "scps", nrep = 2L),
    function() balanced_wr(pik, strata = strata, nrep = 2L)
  )

  set.seed(5)
  for (draw in draws) {
    err <- expect_error(draw(), class = "sondage_error_invalid_sample")
    expect_identical(err$replicate, 1L)
    expect_identical(err$expected, 3L)
    expect_identical(err$realized, 4L)
  }
})

## Every path

test_that("no cube path returns a draw that misses its takes", {
  lift_eps_bound()
  # eps = 0.1 moves the totals in a few percent of draws; each one must
  # be refused with the classed error, the others must keep every take
  paths <- list(
    wr = function(nrep) balanced_wr(h8, x8, eps = 0.1, nrep = nrep),
    wr_strata = function(nrep) {
      balanced_wr(h8, x8, strata = st2, eps = 0.1, nrep = nrep)
    },
    wor = function(nrep) balanced_wor(h8, x8, eps = 0.1, nrep = nrep),
    wor_strata = function(nrep) {
      balanced_wor(h8, x8, strata = st2, eps = 0.1, nrep = nrep)
    }
  )
  refused <- 0L
  checked <- character(0)
  for (nm in names(paths)) {
    strata <- if (grepl("strata", nm)) st2
    for (nrep in c(1L, 3L)) {
      for (i in 1:150) {
        set.seed(i)
        s <- tryCatch(
          paths[[nm]](nrep),
          sondage_error_invalid_sample = function(e) e
        )
        if (inherits(s, "condition")) {
          expect_identical(s$method, "cube")
          expect_identical(
            s$expected,
            if (is.null(s$strata)) {
              4L
            } else {
              rep(2L, length(s$strata))
            }
          )
          refused <- refused + 1L
          next
        }
        counts <- if (grepl("wr", nm)) s$hits else wor_counts(s, 8)
        expect_true(takes_hold(counts, 4, strata, c(2, 2)), label = nm)
        if (grepl("wr", nm) && nrep > 1L) {
          for (j in seq_len(nrep)) {
            expect_identical(s$sample[, j], rep.int(1:8, s$hits[, j]))
          }
        }
      }
      checked <- c(checked, paste(nm, nrep))
    }
  }
  expect_length(checked, 8L)
  # The frame exercises the refusal on every path, not only the check
  expect_gt(refused, 20L)
})

## Fields and wording

test_that("the reviewer's draw is refused with its realized total", {
  lift_eps_bound()
  # Before the check this returned fixed_size = TRUE, n = 4 and 5 hits
  set.seed(26)
  e <- tryCatch(
    balanced_wr(h8, x8, strata = st2, eps = 0.1),
    error = function(e) e
  )
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$replicate, NA_integer_)
  expect_identical(e$expected, 4L)
  expect_identical(e$realized, 5L)
  expect_match(conditionMessage(e), "5 hits, expected 4")
  expect_match(conditionMessage(e), "eps = 0.1")
})

test_that("a stratum missing its take with the total right is refused", {
  lift_eps_bound()
  # Seed 189: strata 2 and 3 receive 2 and 4 units, the total stays 9
  set.seed(189)
  e <- tryCatch(
    balanced_wor(pik3, x3, strata = st3, eps = 0.2),
    error = function(e) e
  )
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$strata, c("2", "3"))
  expect_identical(e$expected, c(3L, 3L))
  expect_identical(e$realized, c(2L, 4L))
  # The same frame in a batch names the replicate. A wrong total in any
  # replicate is reported first, so a stratum-only miss is rarer here
  found <- FALSE
  for (i in 1:400) {
    set.seed(i)
    e <- tryCatch(
      balanced_wor(pik3, x3, strata = st3, eps = 0.2, nrep = 2),
      sondage_error_invalid_sample = function(e) e
    )
    if (inherits(e, "condition") && !is.null(e$strata)) {
      found <- TRUE
      expect_true(e$replicate %in% 1:2)
      break
    }
  }
  expect_true(found)
})

test_that("a batch of the wrong size names its replicate", {
  lift_eps_bound()
  found <- FALSE
  for (i in 1:50) {
    set.seed(i)
    e <- tryCatch(
      balanced_wor(h8, x8, eps = 0.1, nrep = 5),
      sondage_error_invalid_sample = function(e) e
    )
    if (inherits(e, "condition")) {
      found <- TRUE
      expect_true(e$replicate %in% 1:5)
      expect_identical(e$expected, 4L)
      expect_false(e$realized == 4L)
      expect_match(conditionMessage(e), sprintf("replicate %d", e$replicate))
      break
    }
  }
  expect_true(found)
})

## Default eps

test_that("at the default eps every take holds", {
  for (i in 1:100) {
    set.seed(i)
    s <- balanced_wr(h8, x8, strata = st2, nrep = 3)
    expect_true(takes_hold(s$hits, 4, st2, c(2, 2)))
    w <- balanced_wor(pik3, x3, strata = st3, nrep = 2)
    expect_true(takes_hold(wor_counts(w, 18), 9, st3, c(3, 3, 3)))
  }
})
