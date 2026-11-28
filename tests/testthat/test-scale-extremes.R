# Balancing and spreading variables at extreme scales: a power of 2
# brings them to a unit scale, which changes no constraint and no metric

## Cube balance

test_that("the cube keeps an auxiliary total at any scale", {
  # The absolute pivot tolerance took a column near 1e-14 as satisfied
  # (65 of 100 draws balanced), and conditioning lost it near 1e-175 and
  # 1e200
  x <- c(0, 0, 1, 1)
  for (sc in c(1, 1e-14, 1e-175, 1e-300, 1e200)) {
    for (cond in c(FALSE, TRUE)) {
      for (i in 1:40) {
        set.seed(i)
        s <- balanced_wor(rep(0.5, 4), aux = x * sc, condition_aux = cond)
        expect_identical(sum(x[s$sample]), 1)
        set.seed(i)
        w <- balanced_wr(rep(0.5, 4), aux = x * sc, condition_aux = cond)
        expect_identical(sum(x * w$hits), 1)
      }
    }
  }
})

test_that("only columns far from a unit scale are rescaled, by powers of 2", {
  # A column whose largest |aux / pik| lies in [2^-20, 2^20] is passed as
  # it is, so draws on ordinary scales do not change; any other column is
  # multiplied by an exact power of 2 that brings it into [1, 2)
  sc <- sondage:::.scale_cube_aux
  pik <- c(0.2, 0.5, 0.3, 0)
  x <- cbind(a = c(1, -3, 2, 7), b = c(1e-14, 0, 3e-14, 5), c = c(4e200, 1, 0, 0))
  y <- sc(x, pik)
  expect_identical(y[, "a"], x[, "a"])
  for (j in c("b", "c")) {
    f <- y[, j] / x[, j]
    f <- f[is.finite(f) & x[, j] != 0]
    expect_true(all(f == f[1]))
    expect_identical(log2(f[1]), round(log2(f[1])))
    m <- max(abs(y[pik > 0, j] / pik[pik > 0]))
    expect_gte(m, 1)
    expect_lt(m, 2)
  }
  s1 <- sondage:::.scale_spread(cbind(c(0, 1, 4)))
  expect_identical(attr(s1, "exp2"), 0)
  s2 <- sondage:::.scale_spread(cbind(c(0, 1, 4) * 1e-170))
  e <- attr(s2, "exp2")
  expect_identical(e, round(e))
  expect_gte(max(s2), 1)
  expect_lt(max(s2), 2)
  # Subnormal coordinates: 2^-e alone overflowed to Inf
  s3 <- sondage:::.scale_spread(cbind(c(0, 1e-310, 4e-310)))
  expect_true(all(is.finite(s3)))
  expect_gte(max(s3), 1)
  expect_lt(max(s3), 2)
})

test_that("a deterministic unit does not set the scale of a column", {
  # The scale was taken over every unit with pik > 0, so 1e200 on a unit
  # the walk never moves (pik = 1, or a whole expected hit) shrank the
  # other entries below the pivot tolerance: 192 of 300 draws kept the
  # total instead of 300
  x <- c(0, 0, 0, 1, 1)
  big <- c(1e200, 0, 0, 0, 0)
  h <- c(1, rep(0.5, 4))
  st <- c(1, 1, 1, 2, 2)
  h_st <- c(1, 0.5, 0.5, 0.5, 0.5)
  checked <- character(0)
  for (cond in c(FALSE, TRUE)) {
    set.seed(42)
    a <- balanced_wr(h, x, nrep = 300, condition_aux = cond)
    set.seed(42)
    b <- balanced_wr(h, x + big, nrep = 300, condition_aux = cond)
    expect_identical(b$hits, a$hits)
    expect_true(all(drop(crossprod(x / h, b$hits)) == 2))

    p <- c(1, rep(0.5, 4), 0)
    x6 <- c(x, 0)
    for (where in c(1, 6)) {
      extra <- replace(numeric(6), where, 1e200)
      set.seed(42)
      a <- balanced_wor(p, x6, nrep = 300, condition_aux = cond)
      set.seed(42)
      b <- balanced_wor(p, x6 + extra, nrep = 300, condition_aux = cond)
      expect_identical(b$sample, a$sample)
      est <- apply(b$sample, 2, function(s) sum(x6[s] / p[s]))
      expect_true(all(est == 2))
      checked <- c(checked, paste("wor", where, cond))
    }

    # Stratified, single and batch: the certain unit is in stratum 1
    for (nrep in c(1L, 50L)) {
      set.seed(7)
      a <- balanced_wor(h_st, x, strata = st, nrep = nrep,
                        condition_aux = cond)
      set.seed(7)
      b <- balanced_wor(h_st, x + big, strata = st, nrep = nrep,
                        condition_aux = cond)
      expect_identical(b$sample, a$sample)
      checked <- c(checked, paste("strata", nrep, cond))
    }
  }
  expect_length(checked, 8L)
})

test_that("an entry overflowing aux / pik no longer stops the flight", {
  # 1e300 / 1e-9 overflows, so the largest ratio was Inf, no scale was
  # applied, and the flight stopped in 95 of 200 seeds. The ratio is now
  # formed on the log scale. Units 3 and 4 cannot always be drawn
  # together, so the landing may relax the total; no draw may fail.
  p <- c(1e-9, 0.5, 0.5, 1 - 1e-9)
  x <- c(1e300, 0, 1e300, 1e300)
  for (i in 1:60) {
    set.seed(i)
    expect_no_error(balanced_wor(p, aux = x))
  }
  # Entries of units the walk does not move that the factor takes out of
  # range are set to 0, not to Inf
  y <- sondage:::.scale_cube_aux(cbind(c(1e300, 1e-300, 2e-300)),
                                 c(1, 0.5, 0.5))
  expect_identical(y[1, 1], 0)
  expect_true(all(is.finite(y)))
  expect_gte(max(y[2:3, 1] / 0.5), 1)
  expect_lt(max(y[2:3, 1] / 0.5), 2)
})

## Spreading variables

test_that("spread_neighbors() is exact at extreme coordinates", {
  # Squared distances overflowed near 1e155 (every unit tied at Inf) and
  # underflowed near 1e-170 (every unit tied at 0)
  ref <- spread_neighbors(c(0, 1, 4), 1:3, k = 1)
  for (sc in c(1e155, 1e-170, 1e300, 1e-300)) {
    nb <- spread_neighbors(c(0, 1, 4) * sc, 1:3, k = 1)
    expect_identical(nb[c("unit", "neighbor", "rank")],
                     ref[c("unit", "neighbor", "rank")])
    expect_equal(nb$distance / sc, ref$distance, tolerance = 1e-14)
  }
})

test_that("spatial samplers and sample_balance() ignore the scale of spread", {
  set.seed(1)
  xy <- cbind(runif(60), runif(60))
  pik <- rep(0.2, 60)
  for (m in c("lpm2", "scps")) {
    set.seed(2)
    ref <- balanced_wor(pik, spread = xy, method = m)
    ref_b <- sample_balance(ref, spread = xy)$spatial
    for (sc in c(1e160, 1e-170)) {
      set.seed(2)
      s <- balanced_wor(pik, spread = xy * sc, method = m)
      expect_identical(s$sample, ref$sample)
      b <- sample_balance(s, spread = xy * sc)$spatial
      expect_equal(b$value, ref_b$value, tolerance = 1e-12)
    }
  }
})

## Subnormal probabilities

test_that("sample_balance() divides by a subnormal pik last", {
  # count / pik overflowed to Inf for pik = 1e-310 before aux canceled it
  b <- sample_balance(c(1e-310, 0.5), sample = 1L, aux = c(1e-310, 0))$aux
  expect_identical(b$estimate, 1)
})

test_that("spread_neighbors() is exact at subnormal coordinates", {
  # The scale factor was Inf and no row was returned
  nb <- spread_neighbors(c(0, 1e-310, 4e-310), 1:3, k = 1)
  expect_identical(nb$unit, 1:3)
  expect_identical(nb$neighbor, c(2L, 1L, 2L))
  # Subnormals keep few digits, so the distances are checked to the
  # spacing of doubles there
  expect_lt(max(abs(nb$distance - c(1e-310, 1e-310, 3e-310))), 1e-322)
})

test_that("sample_balance() keeps estimates near the largest double", {
  # aux * count overflowed: Inf for an estimate of 1e308, and NaN for a
  # difference between an estimate and a total that are equal
  s <- balanced_wr(2)
  b <- sample_balance(s, aux = 1e308)$aux
  expect_identical(b$estimate, 1e308)
  expect_identical(b$difference, 0)
  expect_identical(b$relative, 0)
  b <- sample_balance(c(0.5, 0.5), sample = 1L, aux = c(1e308, 1e308))$aux
  # The estimate and the total are 2e308, beyond the largest double
  expect_identical(b$estimate, Inf)
  expect_identical(b$difference, 0)
  expect_identical(b$relative, 0)
})

test_that("the scaled balance sums agree with the direct ones", {
  # Oracle: a power of 2 on aux scales the estimate, the total and the
  # difference exactly and leaves the relative gap unchanged. 2^700 and
  # 2^-700 send the values to the scaled route, the plain values to the
  # direct one. Fixtures carry negative values, exact zeros, a column of
  # zeros, and with replacement units hit several times.
  set.seed(5)
  N <- 30
  p <- inclusion_prob(runif(N, 1, 3), 8)
  x <- cbind(a = rnorm(N), b = replace(runif(N), c(2, 9, 15), 0), z = 0)
  wor <- balanced_wor(p, x[, 1:2], nrep = 4)
  h <- p * 2.5
  wr <- balanced_wr(h, x[, 1:2], nrep = 4)
  expect_true(any(wr$hits > 1))
  checked <- character(0)
  for (d in list(wor = wor, wr = wr)) {
    ref <- sample_balance(d, aux = x)$aux
    for (k in c(700, -700)) {
      b <- sample_balance(d, aux = x * 2^k)$aux
      for (col in c("estimate", "total", "difference")) {
        expect_equal(b[[col]], ref[[col]] * 2^k, tolerance = 1e-12)
      }
      expect_equal(b$relative, ref$relative, tolerance = 1e-12)
      expect_identical(is.na(b$relative), is.na(ref$relative))
      checked <- c(checked, paste(class(d)[3], k))
    }
  }
  expect_length(checked, 4L)
})

test_that("the balance difference is finite when estimate and total differ in scale", {
  # Rung 1: the estimate is aux / pik = 1 and the total is 1e-310, so
  # the difference is 1 - 1e-310, which rounds to 1. It was formed in
  # units of the total and came out Inf. The gap relative to
  # sum(abs(aux)) is 1e310, beyond the largest double.
  b <- sample_balance(c(1e-310, 0.5), sample = 1L, aux = c(1e-310, 0))$aux
  expect_identical(b$estimate, 1)
  expect_identical(b$total, 1e-310)
  expect_identical(b$difference, 1)
  expect_identical(b$relative, Inf)

  # The mirror: a total of 1e300 from a unit left out, against an
  # estimate of 2e-300 from the unit drawn
  b <- sample_balance(c(0.5, 0.5), sample = 1L, aux = c(1e-300, 1e300))$aux
  expect_identical(b$estimate, 2e-300)
  expect_identical(b$total, 1e300)
  expect_identical(b$difference, -1e300)
  expect_identical(b$relative, -1)

  # Both finite and near the largest double, with opposite signs: the
  # difference 1.88e308 is beyond a double and Inf is its rounding
  b <- sample_balance(c(0.9, 0.5), sample = 1L, aux = c(1.6e308, -1.7e308))$aux
  expect_equal(b$estimate, 1.6e308 / 0.9, tolerance = 1e-15)
  expect_equal(b$total, -1e307, tolerance = 1e-14)
  expect_identical(b$difference, Inf)
})

## A frame whose largest coordinate is beyond 2^200
##
## Such a frame was rescaled by its largest coordinate. With one unit at
## 1e200 and the others on 1, 2, ..., the others squared to 0: lpm2 and
## scps drew adjacent units together as often as simple random sampling
## does (0.243 against 0.146 for the spread design), with no message. A
## first repair refused any frame with nonzero coordinates below 2^-500
## of the largest, which refused frames 0.15.0 drew correctly (a constant
## column at 1e200) and missed a coordinate the scaling had sent to 0.
## The scale now comes from the differences within columns.

test_that("a constant column of any size changes no spread draw", {
  N <- 120L
  pik <- rep(0.25, N)
  seen <- character(0)
  for (method in c("lpm2", "scps")) {
    for (big in c(1e200, -1e300, 1e-250)) {
      set.seed(3)
      plain <- balanced_wor(pik, spread = cbind(seq_len(N)),
                            method = method)$sample
      set.seed(3)
      with <- balanced_wor(pik, spread = cbind(big, seq_len(N)),
                           method = method)$sample
      expect_identical(with, plain)
    }
    seen <- c(seen, method)
  }
  expect_setequal(seen, c("lpm2", "scps"))
  # Neighbors by hand: points 0, 1e-150, 2e-150 on a line. Scaling by
  # 1e200 sent them to 0 before the range test, which then saw nothing
  expected <- data.frame(unit = c(1L, 2L, 2L, 3L),
                         neighbor = c(2L, 1L, 3L, 2L),
                         distance = 1e-150, rank = 1L)
  out <- spread_neighbors(cbind(1e200, c(0, 1e-150, 2e-150)), 1:3, k = 1)
  expect_identical(out[c("unit", "neighbor", "rank")],
                   expected[c("unit", "neighbor", "rank")])
  expect_lt(max(abs(out$distance / 1e-150 - 1)), 1e-12)
})

test_that("two groups 1e200 apart keep their spread within each group", {
  N <- 120L
  pik <- rep(0.25, N)
  far <- cbind(rep(c(0, 1e200), each = 60L), rep(1:60, 2L))
  near <- cbind(rep(c(0, 1e3), each = 60L), rep(1:60, 2L))
  # The same geometry at an ordinary separation gives the same draws:
  # every nearest neighbor is inside a group in both
  for (method in c("lpm2", "scps")) {
    set.seed(5)
    a <- balanced_wor(pik, spread = far, method = method)$sample
    set.seed(5)
    b <- balanced_wor(pik, spread = near, method = method)$sample
    expect_identical(a, b)
  }
  nb <- spread_neighbors(far, c(1:5, 61:65), k = 1)
  expect_true(all(nb$distance == 1))
  # One unit far away, the others on 1, 2, ...: adjacent pairs stay rare
  one <- cbind(c(seq_len(39L), 1e200), 0)
  set.seed(1)
  s <- balanced_wor(rep(0.5, 40L), spread = one, method = "lpm2",
                    nrep = 2000L)
  adj <- mean(apply(s$sample, 2L, function(u) {
    z <- logical(40L)
    z[u] <- TRUE
    mean(z[1:37] & z[2:38])
  }))
  # 0.146 for the spread design, 0.243 for simple random sampling
  expect_lt(adj, 0.19)
})

test_that("a frame whose distances fit no single scale is refused", {
  # Gaps of 1e-150 and of 1e200 in one column: 2^1163 apart
  x <- c(0, 1e-150, 2e-150, 1e200)
  expect_error(spread_neighbors(cbind(x), 1:4, k = 1),
               "cannot be computed on one scale", class = "sondage_error")
  pik <- rep(0.5, 4L)
  for (method in c("lpm2", "scps")) {
    expect_error(balanced_wor(pik, spread = cbind(x), method = method),
                 "cannot be computed on one scale", class = "sondage_error")
  }
  expect_error(sample_balance(pik, 1:2, spread = cbind(x),
                              measure = "voronoi"),
               "cannot be computed on one scale", class = "sondage_error")
  # Across two columns as well
  expect_error(
    balanced_wor(pik, spread = cbind(c(0, 1e-150, 2e-150, 3e-150),
                                     c(0, 1e200, 2e200, 3e200)),
                 method = "lpm2"),
    "cannot be computed on one scale"
  )
  # The unsampled unit of spread_neighbors() is not read
  expect_no_error(spread_neighbors(cbind(x), 1:3, k = 1))
  # A span that overflows as a difference is still assessed
  expect_no_error(
    balanced_wor(pik, spread = cbind(c(-1e308, -5e307, 5e307, 1e308)),
                 method = "lpm2")
  )
})

## Two more ways to a false tie
##
## The untouched path tested the largest coordinate only, so tiny gaps
## beside an ordinary column were squared to 0. The shift of a column far
## from the origin was decided on the largest value of the frame, so a
## constant column at 1e200 shifted c(-1, 0, 1e-120) by 1 and merged its
## last two points.

test_that("tiny gaps beside an ordinary column are not tied", {
  # By hand: points 0, g, 2g on a line, whatever the other column holds
  for (g in c(1e-200, 1e-250, 2^-600)) {
    expected <- data.frame(unit = c(1L, 2L, 2L, 3L),
                           neighbor = c(2L, 1L, 3L, 2L),
                           distance = g, rank = 1L)
    for (other in list(1, c(5, 5, 5), 1e200)) {
      out <- spread_neighbors(cbind(other, c(0, g, 2 * g)), 1:3, k = 1)
      expect_identical(out[c("unit", "neighbor", "rank")],
                       expected[c("unit", "neighbor", "rank")])
      # As a ratio: expect_equal() takes 0 for a distance this small
      expect_lt(max(abs(out$distance / g - 1)), 1e-12)
    }
  }
  # A tiny coordinate that fits beside ordinary gaps changes no draw
  N <- 60L
  pik <- rep(0.25, N)
  x <- seq_len(N)
  for (method in c("lpm2", "scps")) {
    set.seed(9)
    plain <- balanced_wor(pik, spread = cbind(x, 0), method = method)$sample
    set.seed(9)
    tiny <- balanced_wor(pik, spread = cbind(x, c(1e-250, rep(0, N - 1L))),
                         method = method)$sample
    expect_identical(tiny, plain)
  }
})

test_that("a constant column far away shifts no other column", {
  # By hand: -1, 0 and 1e-120; the last two are 1e-120 apart, and the
  # first is 1 from both (1 + 1e-120 is 1 in a double)
  expected <- data.frame(unit = c(1L, 1L, 2L, 3L),
                         neighbor = c(2L, 3L, 3L, 2L),
                         distance = c(1, 1, 1e-120, 1e-120),
                         rank = 1L)
  v <- c(-1, 0, 1e-120)
  # The distance as a ratio: expect_equal() takes 0 for 1e-120
  same <- function(out) {
    expect_identical(out[c("unit", "neighbor", "rank")],
                     expected[c("unit", "neighbor", "rank")])
    expect_lt(max(abs(out$distance / expected$distance - 1)), 1e-12)
  }
  same(spread_neighbors(cbind(v), 1:3, k = 1))
  for (big in c(1e200, -1e300)) {
    same(spread_neighbors(cbind(big, v), 1:3, k = 1))
  }
  # A column that is itself far from the origin keeps its distances
  far <- 2^900 + 2^850 * c(0, 1, 2, 5)
  out <- spread_neighbors(cbind(far), 1:4, k = 1)
  expect_identical(out$neighbor, c(2L, 1L, 3L, 2L, 3L))
  expect_identical(out$distance, 2^850 * c(1, 1, 1, 1, 3))
})
