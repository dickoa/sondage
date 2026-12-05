# A chance that is a whole number in exact arithmetic comes out whole
#
# inclusion_prob() and expected_hits() returned such a value a few
# rounding units away (1 - 2.2e-16, 2 + 4.4e-16), and farther on a long
# frame. The balanced draws refuse a value that close to a whole number
# without being one, so they refused the package's own chances.
#
# Oracle: integer sizes, for which x * n / sum(x) is exact in doubles
# (rung 1, closed form). The frames are built so that one unit's chance
# is whole.

## Helpers

# N - 1 integer sizes whose sum is a multiple of m
sizes <- function(N, m) {
  x <- sample.int(500L, N - 1L, replace = TRUE)
  x[1L] <- x[1L] + (m - sum(x) %% m)
  as.numeric(x)
}

err_class <- function(expr) {
  tryCatch(
    {
      expr
      "ok"
    },
    error = function(e) class(e)[1L]
  )
}

## inclusion_prob()

test_that("a unit at the certainty threshold gets exactly 1", {
  # The frame of the report: 1375 * 3 / 4125 is 1
  x <- c(1375, 257, 26, 76, 393, 155, 378, 359, 326, 161, 132, 487)
  expect_identical(inclusion_prob(x, 3)[1L], 1)

  set.seed(101)
  seen <- character(0)
  for (N in c(12L, 1000L, 100000L)) {
    for (r in seq_len(if (N > 1000L) 5L else 200L)) {
      n <- sample(4:9, 1L)
      x <- sizes(N, n - 1L)
      pik <- inclusion_prob(c(sum(x) / (n - 1L), x), n)
      expect_identical(pik[1L], 1)
      # The others share n - 1 in proportion to size, exactly
      if (max(x) * (n - 1L) < sum(x)) {
        expect_equal(pik[-1L], (n - 1L) * x / sum(x), tolerance = 1e-13)
        seen <- union(seen, paste("N", N))
      }
    }
  }
  expect_setequal(seen, c("N 12", "N 1000", "N 100000"))
})

test_that("the threshold unit is whole after several rounds of capping", {
  set.seed(102)
  checked <- 0L
  for (r in 1:2000) {
    n <- sample(5:9, 1L)
    x <- sample.int(100L, 9L, replace = TRUE)
    if (sum(x) %% (n - 4L) != 0L) {
      next
    }
    pik <- inclusion_prob(c(1e5, 1e4, 1e3, sum(x) / (n - 4L), x), n)
    expect_identical(pik[1:4], rep(1, 4))
    checked <- checked + 1L
  }
  expect_gt(checked, 100L)
})

test_that("a chance clearly below 1 is not moved", {
  # 1 - 1e-12 is far outside the rounding of the scaling
  pik <- inclusion_prob(c(1 - 1e-12, 0.5, 0.5 + 1e-12), 2)
  expect_identical(pik[1L] < 1, TRUE)
  expect_equal(1 - pik[1L], 1e-12, tolerance = 1e-3)
  # A sum of sizes that is already n returns the sizes
  expect_identical(
    inclusion_prob(c(0.25, 0.75, 0.5, 0.5), 2),
    c(0.25, 0.75, 0.5, 0.5)
  )
})

test_that("a fractional n just below a whole number snaps no unit", {
  # The two large chances are within 64 ulp of 1, but n is not whole:
  # snapping them took more than n and gave the third unit a negative
  # chance of -1e-14
  x <- c(1, 1, 1e-15)
  n <- 2 - 1e-14
  pik <- inclusion_prob(x, n)
  # By hand: no unit reaches 1, so the chances are n x / sum(x)
  expect_equal(pik, n * x / sum(x), tolerance = 1e-15)
  expect_true(all(pik[1:2] < 1))
  expect_gt(pik[3L], 0)
  x <- c(rep(1, 100), 1e-15)
  pik <- inclusion_prob(x, 100 - 1e-12)
  expect_gt(min(pik), 0)
  expect_equal(pik, (100 - 1e-12) * x / sum(x), tolerance = 1e-15)
  expect_no_error(unequal_prob_wor(
    inclusion_prob(c(1, 1, 1e-15), 2 - 1e-14),
    "poisson"
  ))
})

## expected_hits()

test_that("a whole number of expected hits comes out whole", {
  set.seed(103)
  whole <- 0L
  for (r in 1:5000) {
    n <- sample(2:20, 1L)
    x <- as.numeric(sample.int(50L, 12L, replace = TRUE))
    h <- expected_hits(x, n)
    w <- which((x * n) %% sum(x) == 0)
    expect_identical(h[w], (x * n / sum(x))[w])
    expect_equal(h, x * n / sum(x), tolerance = 1e-14)
    whole <- whole + length(w)
  }
  expect_gt(whole, 100L)

  # A long frame, where a plain running sum drifts
  set.seed(104)
  for (r in 1:5) {
    n <- sample(4:50, 1L)
    x <- sizes(100000L, n - 2L)
    expect_identical(expected_hits(c(2 * sum(x) / (n - 2L), x), n)[1L], 2)
  }
})

test_that("values away from a whole number are left as computed", {
  h <- expected_hits(c(1, 2, 4), 7)
  expect_identical(h, c(1, 2, 4))
  # 1.5 and 2 + 1e-10 are not rounding distances
  expect_identical(
    sondage:::.snap_whole(c(1.5, 2 + 1e-10, 3 - 1e-10)),
    c(1.5, 2 + 1e-10, 3 - 1e-10)
  )
  # A value next to zero is not a whole number of hits
  expect_identical(sondage:::.snap_whole(c(1e-17, 0)), c(1e-17, 0))
  expect_identical(
    sondage:::.snap_whole(c(a = 2 + 4.4e-16, b = 1 - 2.2e-16)),
    c(a = 2, b = 1)
  )
})

test_that("expected_hits() of a design returns whole hits whole", {
  set.seed(105)
  whole <- 0L
  seen <- character(0)
  for (r in 1:1500) {
    n <- sample(3:60, 1L)
    x <- as.numeric(sample.int(50L, 12L, replace = TRUE))
    h <- expected_hits(x, n)
    w <- which(h == round(h) & h >= 1)
    if (length(w) == 0L) {
      next
    }
    designs <- list(
      chromy = unequal_prob_wr(h, method = "chromy"),
      multinomial = unequal_prob_wr(h, method = "multinomial"),
      systematic_mr = unequal_prob_wr(h, method = "systematic_mr"),
      cube = balanced_wr(h)
    )
    for (m in names(designs)) {
      expect_identical(expected_hits(designs[[m]])[w], h[w], info = m)
      seen <- union(seen, m)
    }
    whole <- whole + length(w)
  }
  expect_gt(whole, 50L)
  expect_setequal(seen, c("chromy", "multinomial", "systematic_mr", "cube"))
})

## Every draw takes the package's own chances

test_that("no method refuses a threshold frame of inclusion_prob()", {
  set.seed(106)
  seen <- character(0)
  for (r in 1:60) {
    n <- sample(4:8, 1L)
    x <- sizes(12L, n - 1L)
    pik <- inclusion_prob(c(sum(x) / (n - 1L), x), n)
    spread <- cbind(runif(12), runif(12))
    res <- c(
      cube = err_class(balanced_wor(pik)),
      lpm2 = err_class(balanced_wor(pik, spread = spread, method = "lpm2")),
      scps = err_class(balanced_wor(pik, spread = spread, method = "scps"))
    )
    for (m in setdiff(names(sondage:::.wor_specs), "poisson")) {
      res[[m]] <- err_class(unequal_prob_wor(pik, method = m))
    }
    expect_identical(
      unname(res),
      rep("ok", length(res)),
      info = paste(names(res)[res != "ok"], collapse = " ")
    )
    seen <- union(seen, names(res))
  }
  expect_setequal(
    seen,
    c("cube", "lpm2", "scps", setdiff(names(sondage:::.wor_specs), "poisson"))
  )
})

test_that("no method refuses whole hits of expected_hits()", {
  set.seed(107)
  drawn <- 0L
  for (r in 1:300) {
    n <- sample(4:50, 1L)
    x <- sizes(12L, n - 2L)
    h <- expected_hits(c(2 * sum(x) / (n - 2L), x), n)
    d <- balanced_wr(h)
    expect_gte(d$hits[1L], 2L)
    # The design's own expected hits draw again
    expect_identical(err_class(balanced_wr(expected_hits(d))), "ok")
    for (m in names(sondage:::.wr_specs)) {
      expect_identical(err_class(unequal_prob_wr(h, method = m)), "ok")
    }
    drawn <- drawn + 1L
  }
  expect_identical(drawn, 300L)
})
