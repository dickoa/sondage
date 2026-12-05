# sample_balance(): auxiliary discrepancy and spatial balance
# (Stevens & Olsen, 2004; Prentius & Grafstrom, 2024)

## Definitional oracle

# Written from the definitions with a full distance matrix and an explicit
# share matrix. It shares no code with the package, which finds the cells
# with a k-d tree in C. Distances are summed over coordinates in order in
# double precision, as the C code does, so both see the same ties.
oracle_shares <- function(spread, s) {
  spread <- as.matrix(spread)
  N <- nrow(spread)
  d2 <- matrix(0, N, length(s))
  for (k in seq_along(s)) {
    for (c in seq_len(ncol(spread))) {
      d2[, k] <- d2[, k] + (spread[s[k], c] - spread[, c])^2
    }
  }
  near <- d2 == apply(d2, 1, min)
  near / rowSums(near)
}

oracle_vo <- function(pik, spread, s) {
  A <- oracle_shares(spread, s)
  I <- tabulate(s, nbins = length(pik))
  length(s) * sum((colSums(A * (I - pik)) / sum(pik))^2)
}

oracle_lb <- function(pik, spread, s) {
  spread <- as.matrix(spread)
  N <- nrow(spread)
  A <- oracle_shares(spread, s)
  I <- tabulate(s, nbins = N)
  X <- cbind(1, sweep(spread, 2, colMeans(spread)))
  D <- crossprod(A, X * ifelse(I > 0, I / pik - 1, -1))
  sqrt(sum(diag(D %*% solve(crossprod(X)) %*% t(D))) / N)
}

oracle_aux <- function(mu, aux, counts) {
  aux <- as.matrix(aux)
  colSums(aux * ifelse(counts > 0, counts / mu, 0)) - colSums(aux)
}

spatial_value <- function(b, m, r = 1L) {
  b$spatial$value[b$spatial$measure == m & b$spatial$replicate == r]
}

## Closed forms

test_that("the whole population as the sample has no discrepancy", {
  # Oracle: closed form. With pik = 1 every estimate equals its total and
  # every cell holds only its own unit.
  set.seed(1)
  N <- 12
  spread <- cbind(runif(N), runif(N))
  aux <- cbind(a = rnorm(N), b = runif(N))
  b <- sample_balance(
    rep(1, N),
    sample = 1:N,
    aux = aux,
    spread = spread,
    measure = c("local", "voronoi")
  )
  expect_equal(b$aux$difference, c(0, 0), tolerance = 1e-12)
  expect_equal(spatial_value(b, "local"), 0, tolerance = 1e-12)
  expect_equal(spatial_value(b, "voronoi"), 0, tolerance = 1e-12)
})

test_that("six equally spaced units give the values computed by hand", {
  # Oracle: closed form. Units at 1..6, n = 2, pik = 1/3.
  # Sample {2, 5}: cells {1,2,3} and {4,5,6}, each reproducing its size
  # and its mean, so both measures are 0.
  # Sample {3, 4}: the same cells, so VO = 0. With centered x = -2.5..2.5,
  # d_3 = (0, 3) and d_4 = (0, -3), Q = diag(6, 17.5), so
  # LB = sqrt((9 / 17.5 + 9 / 17.5) / 6) = sqrt(6 / 35).
  x <- matrix(1:6)
  pik <- rep(1 / 3, 6)
  b25 <- sample_balance(
    pik,
    sample = c(2, 5),
    spread = x,
    measure = c("local", "voronoi")
  )
  expect_equal(spatial_value(b25, "local"), 0, tolerance = 1e-12)
  expect_equal(spatial_value(b25, "voronoi"), 0, tolerance = 1e-12)
  b34 <- sample_balance(
    pik,
    sample = c(3, 4),
    spread = x,
    measure = c("local", "voronoi")
  )
  expect_equal(spatial_value(b34, "local"), sqrt(6 / 35), tolerance = 1e-12)
  expect_equal(spatial_value(b34, "voronoi"), 0, tolerance = 1e-12)
})

test_that("a tie splits a unit between two cells", {
  # Oracle: closed form. Units at 1..6, sample {3, 5}: unit 4 is at
  # distance 1 from both sample units, so each cell holds half of it.
  # Cell sums of pik are 3 + 1/2 and 2 + 1/2 units of 1/3, so
  # VO = (1/2) * ((1 - 7/6)^2 + (1 - 5/6)^2) = 1/36.
  b <- sample_balance(
    rep(1 / 3, 6),
    sample = c(3, 5),
    spread = matrix(1:6),
    measure = "voronoi"
  )
  expect_equal(spatial_value(b, "voronoi"), 1 / 36, tolerance = 1e-12)
})

test_that("known totals are reproduced exactly", {
  # Oracle: closed form. A fixed-size design reproduces sum(pik) = n
  # through aux = pik, SRS reproduces N through aux = 1, and a WR design
  # reproduces n through aux = expected hits.
  set.seed(2)
  pik <- inclusion_prob(rgamma(30, 2), n = 6)
  s <- unequal_prob_wor(pik, method = "cps")
  b <- sample_balance(s, aux = cbind(pik = pik))
  expect_equal(b$aux$difference, 0, tolerance = 1e-12)

  srs <- equal_prob_wor(30, 6)
  b <- sample_balance(srs, aux = rep(1, 30))
  expect_equal(b$aux$estimate, 30, tolerance = 1e-12)

  hits <- expected_hits(rgamma(30, 2), n = 6)
  w <- unequal_prob_wr(hits, method = "multinomial")
  b <- sample_balance(w, aux = cbind(hits = hits))
  expect_equal(b$aux$difference, 0, tolerance = 1e-12)
})

## Definitional oracle sweep

test_that("measures equal the definitional oracle across frames", {
  # Oracle: the definitions above (full distance matrix), against the k-d
  # tree path. Frames cover continuous coordinates, integer grids (ties)
  # and repeated coordinates, d = 1 to 3, equal, unequal and zero pik.
  set.seed(20261126)
  frame <- function(kind, N, d) {
    switch(
      kind,
      uniform = matrix(runif(N * d), N, d),
      grid = {
        m <- ceiling(N^(1 / d))
        g <- as.matrix(expand.grid(rep(list(seq_len(m)), d)))
        g[seq_len(N), , drop = FALSE] * 1
      },
      repeated = {
        base <- matrix(round(runif(ceiling(N / 3) * d) * 4), ncol = d)
        base[sample.int(nrow(base), N, replace = TRUE), , drop = FALSE]
      }
    )
  }
  seen <- character()
  ties <- 0
  for (kind in c("uniform", "grid", "repeated")) {
    for (d in 1:3) {
      for (p_kind in c("equal", "unequal", "zero")) {
        N <- 45
        x <- frame(kind, N, d)
        pik <- rep(9 / N, N)
        if (p_kind != "equal") {
          z <- runif(N, 0.5, 2)
          pik <- 9 * z / sum(z)
        }
        if (p_kind == "zero") {
          pik[c(1, 2)] <- 0
        }
        aux <- cbind(u = rnorm(N), v = rgamma(N, 2))
        s <- sort(sample(which(pik > 0), 9))
        b <- sample_balance(
          pik,
          sample = s,
          aux = aux,
          spread = x,
          measure = c("local", "voronoi")
        )
        expect_equal(
          spatial_value(b, "local"),
          oracle_lb(pik, x, s),
          tolerance = 1e-12
        )
        expect_equal(
          spatial_value(b, "voronoi"),
          oracle_vo(pik, x, s),
          tolerance = 1e-12
        )
        counts <- tabulate(s, nbins = N)
        expect_equal(
          b$aux$difference,
          unname(oracle_aux(pik, aux, counts)),
          tolerance = 1e-12
        )
        ties <- ties + sum(rowSums(oracle_shares(x, s) > 0) > 1)
        seen <- c(seen, paste(kind, d, p_kind))
      }
    }
  }
  expect_setequal(
    seen,
    as.vector(outer(
      outer(c("uniform", "grid", "repeated"), 1:3, paste),
      c("equal", "unequal", "zero"),
      paste
    ))
  )
  # The sweep must reach shared units, or it does not test the tie rule
  expect_true(ties > 0)
})

test_that("two sample units at one point share their cell", {
  # Oracle: the definitions above, on a frame built so that two sampled
  # units have the same coordinates.
  x <- cbind(c(0, 0, 1, 2, 3, 3, 4, 5), c(0, 0, 1, 0, 1, 1, 0, 1))
  pik <- rep(0.5, 8)
  s <- c(1, 2, 5, 6)
  A <- oracle_shares(x, s)
  expect_true(any(A == 0.5))
  b <- sample_balance(
    pik,
    sample = s,
    spread = x,
    measure = c("local", "voronoi")
  )
  expect_equal(
    spatial_value(b, "local"),
    oracle_lb(pik, x, s),
    tolerance = 1e-12
  )
  expect_equal(
    spatial_value(b, "voronoi"),
    oracle_vo(pik, x, s),
    tolerance = 1e-12
  )
})

test_that("with-replacement hits enter the Hansen-Hurwitz estimate", {
  # Oracle: the definition, sum_k w_k x_k / mu_k. Unit 25 has about four
  # expected hits, so the counts, not only the units, are weighted.
  set.seed(3)
  hits <- expected_hits(c(rgamma(24, 2), 30), n = 8)
  w <- unequal_prob_wr(hits, method = "chromy", nrep = 3)
  aux <- cbind(a = rnorm(25))
  b <- sample_balance(w, aux = aux)
  for (r in 1:3) {
    expect_equal(
      b$aux$difference[b$aux$replicate == r],
      unname(oracle_aux(hits, aux, w$hits[, r])),
      tolerance = 1e-12
    )
  }
  expect_true(any(w$hits > 1))
})

## Invariants

test_that("values do not depend on the row order of the frame", {
  set.seed(4)
  N <- 60
  x <- cbind(runif(N), runif(N))
  pik <- inclusion_prob(rgamma(N, 2), n = 10)
  aux <- cbind(a = rnorm(N))
  s <- sort(sample.int(N, 10, prob = pik))
  b <- sample_balance(
    pik,
    sample = s,
    aux = aux,
    spread = x,
    measure = c("local", "voronoi")
  )
  perm <- sample.int(N)
  inv <- order(perm)
  bp <- sample_balance(
    pik[perm],
    sample = inv[s],
    aux = aux[perm, , drop = FALSE],
    spread = x[perm, ],
    measure = c("local", "voronoi")
  )
  expect_equal(bp$spatial$value, b$spatial$value, tolerance = 1e-12)
  expect_equal(bp$aux$difference, b$aux$difference, tolerance = 1e-12)
})

test_that("a common rescaling or a translation of spread changes nothing", {
  set.seed(5)
  N <- 50
  x <- cbind(runif(N), runif(N))
  pik <- rep(0.2, N)
  s <- sort(sample.int(N, 10))
  m <- c("local", "voronoi")
  b <- sample_balance(pik, sample = s, spread = x, measure = m)
  b2 <- sample_balance(pik, sample = s, spread = 7 * x + 3, measure = m)
  expect_equal(b2$spatial$value, b$spatial$value, tolerance = 1e-10)
  # Rescaling one column alone moves the cells, which the documentation
  # states. This frame shows it.
  b3 <- sample_balance(
    pik,
    sample = s,
    spread = cbind(x[, 1], 10 * x[, 2]),
    measure = m
  )
  expect_false(isTRUE(all.equal(b3$spatial$value, b$spatial$value)))
})

test_that("measures are nonnegative and replicates match single samples", {
  set.seed(6)
  N <- 80
  x <- cbind(runif(N), runif(N))
  pik <- inclusion_prob(rgamma(N, 2), n = 12)
  s <- balanced_wor(pik, spread = x, method = "lpm2", nrep = 4)
  aux <- cbind(a = rnorm(N))
  m <- c("local", "voronoi")
  b <- sample_balance(s, aux = aux, spread = x, measure = m)
  expect_true(all(b$spatial$value >= 0))
  expect_identical(b$nrep, 4L)
  for (r in 1:4) {
    one <- sample_balance(
      pik,
      sample = s$sample[, r],
      aux = aux,
      spread = x,
      measure = m
    )
    expect_equal(b$spatial$value[b$spatial$replicate == r], one$spatial$value)
    expect_equal(b$aux$estimate[b$aux$replicate == r], one$aux$estimate)
  }
})

## Sample shapes and object

test_that("random-size replicates are read, and an empty sample gives NA", {
  set.seed(7)
  N <- 30
  x <- matrix(runif(N))
  s <- equal_prob_wor(N, 5, method = "bernoulli", nrep = 3)
  b <- sample_balance(s, spread = x)
  expect_identical(b$nrep, 3L)
  expect_identical(nrow(b$spatial), 3L)

  e <- sample_balance(
    rep(0.1, N),
    sample = list(integer(0), c(2L, 9L)),
    spread = x,
    aux = rep(1, N)
  )
  expect_true(is.na(spatial_value(e, "local", 1L)))
  expect_false(is.na(spatial_value(e, "local", 2L)))
  expect_equal(e$aux$estimate[e$aux$replicate == 1L], 0)
})

test_that("parts not requested are zero-row data frames with all columns", {
  pik <- rep(0.5, 4)
  a <- sample_balance(pik, sample = c(1, 3), aux = cbind(z = 1:4))
  expect_identical(nrow(a$spatial), 0L)
  expect_named(a$spatial, c("replicate", "measure", "value"))
  sp <- sample_balance(pik, sample = c(1, 3), spread = matrix(1:4))
  expect_identical(nrow(sp$aux), 0L)
  expect_named(
    sp$aux,
    c("replicate", "variable", "estimate", "total", "difference", "relative")
  )
  expect_s3_class(sp, "sondage_balance")
  expect_identical(sp$N, 4L)
  expect_true(is.na(sp$method))
})

test_that("variables are labeled and relative is NA for an all-zero column", {
  pik <- rep(0.5, 4)
  b <- sample_balance(pik, sample = c(1, 3), aux = cbind(c(1, 2, 3, 4), 0))
  expect_identical(b$aux$variable, c("V1", "V2"))
  expect_true(is.na(b$aux$relative[2]))
  # relative divides by sum(abs(x)), so a total of 0 still gives a value
  b <- sample_balance(pik, sample = c(1, 3), aux = cbind(z = c(-1, 2, 1, -2)))
  expect_identical(b$aux$total, 0)
  expect_equal(b$aux$relative, b$aux$difference / 6)
})

test_that("print shows one replicate in full and several as a summary", {
  set.seed(8)
  N <- 40
  x <- cbind(runif(N), runif(N))
  pik <- rep(0.25, N)
  one <- sample_balance(
    balanced_wor(pik, spread = x, method = "lpm2"),
    aux = cbind(a = x[, 1]),
    spread = x
  )
  expect_output(
    print(one),
    "Sample balance \\(N=40, 1 replicate, method lpm2\\)"
  )
  expect_output(print(one), "Auxiliary totals")
  expect_output(print(one), "Spatial balance")
  many <- sample_balance(equal_prob_wor(N, 10, nrep = 3), spread = x)
  expect_output(print(many), "3 replicates")
  expect_output(print(many), "mean")
})

## Refusals

test_that("invalid input is refused", {
  pik <- rep(0.5, 4)
  x <- matrix(1:4)
  expect_error(sample_balance(pik, sample = c(1, 3)), "supply 'aux', 'spread'")
  expect_error(sample_balance(pik), "'sample' is required")
  expect_error(sample_balance("a", sample = 1), "design object or a numeric")
  expect_error(
    sample_balance(pik, sample = c(1, 3), spread = matrix(1:3)),
    "nrow"
  )
  expect_error(
    sample_balance(pik, sample = c(1, 3), aux = c(1, NA, 3, 4)),
    "NA"
  )
  expect_error(
    sample_balance(pik, sample = c(1, 5), spread = x),
    "between 1 and N"
  )
  expect_error(
    sample_balance(pik, sample = c(1, 1), spread = x),
    "must not repeat"
  )
  expect_error(
    sample_balance(pik, sample = c(1.5, 2), spread = x),
    "whole numbers"
  )
  # Beyond the integer range: refused as out of range, with no coercion
  expect_error(
    sample_balance(pik, sample = c(1, 2^31), spread = x),
    "between 1 and N",
    class = "sondage_error"
  )
  expect_error(
    sample_balance(c(0, 0.5, 0.5, 1), sample = c(1, 2), spread = x),
    "pik = 0"
  )
  expect_error(
    sample_balance(pik, sample = c(1, 3), spread = x, measure = "moran"),
    "'measure'"
  )
  expect_error(
    sample_balance(
      pik,
      sample = c(1, 3),
      spread = x,
      measure = c("local", "local")
    ),
    "'measure'"
  )
  expect_error(
    sample_balance(pik, sample = c(1, 3), spread = x, foo = 1),
    "unused argument"
  )
  s <- equal_prob_wor(4, 2)
  expect_error(sample_balance(s, sample = 1:2, spread = x), "unused argument")
})

test_that("the local measure refuses constant or collinear spread", {
  pik <- rep(0.5, 6)
  x <- cbind(a = 1:6, b = 2 * (1:6))
  expect_error(
    sample_balance(pik, sample = c(2, 5), spread = x),
    "linear combinations.*'b'"
  )
  expect_error(
    sample_balance(pik, sample = c(2, 5), spread = cbind(1:6, 3)),
    "constant"
  )
  # The Voronoi measure does not need Q
  b <- sample_balance(pik, sample = c(2, 5), spread = x, measure = "voronoi")
  expect_identical(nrow(b$spatial), 1L)
})

test_that("spread is refused for with-replacement designs", {
  hits <- expected_hits(1:6, n = 3)
  w <- unequal_prob_wr(hits, method = "multinomial")
  expect_error(
    sample_balance(w, spread = matrix(1:6)),
    "not supported for with-replacement"
  )
})

test_that("a hand-built design without its fields is refused", {
  bad <- structure(
    list(sample = 1:2, N = 4L, method = "srs"),
    class = c("equal_prob", "wor", "sondage_sample")
  )
  expect_error(sample_balance(bad, aux = 1:4), "no '\\$pik' element")
})

## A with-replacement design is validated as a without-replacement one is
##
## sample_balance.wor() checks pik and refuses a sampled unit with
## pik = 0. The with-replacement method read $prob and $n as they came:
## a hit on a unit of probability 0 gave an estimate of Inf.

test_that("sample_balance refuses an invalid with-replacement design", {
  set.seed(1)
  s <- unequal_prob_wr(c(0.5, 0.5, 1, 1), method = "chromy")
  expect_no_error(sample_balance(s, aux = 1:4))

  zero <- s
  zero$prob[s$sample[1]] <- 0
  expect_error(
    sample_balance(zero, aux = 1:4),
    "a unit with expected hits = 0",
    class = "sondage_error"
  )
  for (bad in list(
    c(NA, 0.5, 0.25, 0.25),
    c(-0.1, 0.6, 0.25, 0.25),
    c(Inf, 0, 0, 0),
    letters[1:4]
  )) {
    p <- s
    p$prob <- bad
    expect_error(
      sample_balance(p, aux = 1:4),
      "'\\$prob' must hold",
      class = "sondage_error"
    )
  }
  for (bad in list(0, -1, NA_real_, Inf, c(1, 2), "3")) {
    p <- s
    p$n <- bad
    expect_error(
      sample_balance(p, aux = 1:4),
      "'\\$n' must be",
      class = "sondage_error"
    )
  }
  # A unit of probability 0 with no hit is no obstacle
  p <- unequal_prob_wr(c(0, 1, 0.5, 0.5), method = "systematic_mr")
  expect_no_error(sample_balance(p, aux = 1:4))
})
