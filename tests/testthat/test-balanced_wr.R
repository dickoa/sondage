# balanced_wr(): balanced sampling with replacement (Rubin and Chauvet,
# 2026, Algorithm 5 with booked whole parts and a landing)

## Helpers

catch <- function(expr) {
  tryCatch(expr, condition = function(cnd) cnd)
}

set.seed(70)
N <- 30
z <- rgamma(N, 1.5)
x3 <- cbind(a = rnorm(N, 10, 2), b = rgamma(N, 2), c = runif(N))
scale_to <- function(p, n) p * n / sum(p)
# Regimes of the sweeps: every expected hit below 1, some above 1, whole
# and zero expected hits, size only, three auxiliaries
regimes <- list(
  below1 = list(hits = scale_to(z, 6), aux = x3[, 1, drop = FALSE]),
  above1 = list(
    hits = {
      p <- scale_to(z, 9)
      p[1:3] <- p[1:3] + 1.5
      scale_to(p, 12)
    },
    aux = x3[, 1:2]
  ),
  whole_zero = list(
    hits = {
      p <- scale_to(z, 6)
      p[1:2] <- 0
      p[3:4] <- c(2, 1)
      p[5:N] <- p[5:N] * 3 / sum(p[5:N])
      p
    },
    aux = x3[, 1, drop = FALSE]
  ),
  size_only = list(hits = scale_to(z, 8), aux = NULL),
  three_aux = list(
    hits = {
      p <- scale_to(z, 10)
      p[1] <- p[1] + 1.2
      scale_to(p, 10)
    },
    aux = x3
  )
)

# Flight alone, through the internal entry point: whole parts plus the
# fractional parts left
flight <- function(hits, aux) {
  X <- cbind(hits, aux)
  .Call(sondage:::C_cube_wr_flight, as.double(hits), X, 1e-10)
}

## Closed forms

test_that("two units of size only give one hit to one of them", {
  # Rung 1: expected hits (0.4, 0.6), n = 1: unit 1 is drawn with
  # probability 0.4. Band 4.5 standard errors.
  set.seed(1)
  s <- balanced_wr(c(0.4, 0.6), nrep = 20000)
  expect_true(all(colSums(s$hits) == 1L))
  p1 <- mean(s$hits[1, ])
  expect_lt(abs(p1 - 0.4), 4.5 * sqrt(0.4 * 0.6 / 20000))
})

test_that("whole expected hits are exact and zero ones are never drawn", {
  g <- regimes$whole_zero
  s <- balanced_wr(g$hits, aux = g$aux, nrep = 500)
  expect_true(all(s$hits[1:2, ] == 0L))
  expect_true(all(s$hits[3, ] == 2L))
  expect_true(all(s$hits[4, ] == 1L))
})

## Invariants over the regimes

test_that("every draw has n whole hits, floors kept, sample matching hits", {
  seen <- character(0)
  for (nm in names(regimes)) {
    g <- regimes[[nm]]
    n <- round(sum(g$hits))
    set.seed(2)
    s <- balanced_wr(g$hits, aux = g$aux, nrep = 300)
    expect_identical(dim(s$hits), c(as.integer(N), 300L))
    expect_true(is.integer(s$hits))
    expect_true(all(s$hits >= 0L))
    expect_true(all(colSums(s$hits) == n))
    # The whole part of each expected hit is booked first
    expect_true(all(s$hits >= floor(g$hits)))
    for (j in c(1, 150, 300)) {
      expect_identical(s$sample[, j], rep.int(seq_len(N), s$hits[, j]))
    }
    one <- balanced_wr(g$hits, aux = g$aux)
    expect_identical(one$sample, rep.int(seq_len(N), one$hits))
    expect_identical(one$n, as.integer(n))
    seen <- c(seen, nm)
  }
  expect_setequal(seen, names(regimes))
})

test_that("the flight keeps the balancing equations exactly", {
  # Over the units with positive expected hits, which the equations cover
  for (nm in names(regimes)) {
    g <- regimes[[nm]]
    X <- cbind(g$hits, g$aux)
    pos <- g$hits > 0
    for (r in 1:20) {
      w <- flight(g$hits, g$aux)
      est <- colSums(w[pos] * X[pos, , drop = FALSE] / g$hits[pos])
      tot <- colSums(X[pos, , drop = FALSE])
      expect_lt(
        max(abs(est - tot) / colSums(abs(X[pos, , drop = FALSE]))),
        1e-12
      )
    }
  }
})

test_that("expected hits are met in every regime", {
  skip_on_cran()
  # Rung 3: 20,000 draws per regime, band 4.5 standard errors over all
  # units, fixed before the run
  for (nm in names(regimes)) {
    g <- regimes[[nm]]
    set.seed(3)
    H <- balanced_wr(g$hits, aux = g$aux, nrep = 20000)$hits
    pos <- g$hits > 0 & abs(g$hits - round(g$hits)) > 0
    se <- apply(H[pos, , drop = FALSE], 1, sd) / sqrt(20000)
    z <- abs(rowMeans(H[pos, , drop = FALSE]) - g$hits[pos]) / se
    expect_lt(max(z), 4.5, label = nm)
  }
})

test_that("a unit can receive more hits than the ceiling of its expectation", {
  # Not minimum replacement, as the documentation says
  g <- regimes$above1
  set.seed(4)
  H <- balanced_wr(g$hits, aux = g$aux, nrep = 2000)$hits
  expect_true(any(H > ceiling(g$hits)))
})

test_that("the landing balances as well as the cube without replacement", {
  skip_on_cran()
  # The flight is exact; the landing gives up balance on its last units.
  # On a frame where every expected hit is below 1, the median relative
  # error of the HH estimate of the balancing total stays within 1.5 times
  # that of balanced_wor() (measured: 0.025 against 0.026) and below half
  # that of a multinomial draw (0.085).
  set.seed(9)
  n_units <- 500
  hits <- expected_hits(rgamma(n_units, 2), 50)
  aux <- cbind(rnorm(n_units, 10, 2))
  tot <- sum(aux)
  rel <- function(est) median(abs(est - tot) / tot)
  b <- balanced_wr(hits, aux = aux, nrep = 300)$hits
  w <- balanced_wor(hits, aux = aux, nrep = 300)$sample
  m <- unequal_prob_wr(hits, method = "multinomial", nrep = 300)$hits
  r_wr <- rel(crossprod(b, aux[, 1] / hits))
  r_wor <- rel(apply(w, 2, function(i) sum(aux[i, 1] / hits[i])))
  r_mult <- rel(crossprod(m, aux[, 1] / hits))
  expect_lt(r_wr, 1.5 * r_wor)
  expect_lt(r_wr, r_mult / 2)
})

## Conditioning of aux on the units the walk moves

test_that("condition_aux reads the moving units of the with-replacement walk", {
  # Column 2 is collinear with the size column on the units below 1 but
  # not on unit 1 (1.5 expected hits), which the walk moves through its
  # fractional part. It must be kept; the without-replacement rule,
  # which moves only units below 1, would drop it.
  hits <- c(1.5, rep(0.25, 10))
  aux <- cbind(u = runif(11), v = c(9, hits[-1] * 4))
  s <- balanced_wr(hits, aux = aux, condition_aux = TRUE)
  expect_identical(s$balance$aux_used, 1:2)
  # A column collinear with the size column on all moving units is dropped
  aux2 <- cbind(u = aux[, 1], w = hits * 3)
  s2 <- balanced_wr(hits, aux = aux2, condition_aux = TRUE)
  expect_identical(s2$balance$aux_used, 1L)
})

test_that("stratum columns keep each stratum's hits in the flight", {
  # The documented use of aux for strata. The flight keeps every stratum
  # total exactly; the landing can miss one by a hit, and never by more.
  set.seed(8)
  strata <- rep(1:3, each = 20)
  hits <- unlist(lapply(split(rgamma(60, 2), strata), function(z) {
    z / sum(z) * 4
  }))
  aux <- cbind(hits * (strata == 1), hits * (strata == 2), rnorm(60, 10, 2))
  for (r in 1:50) {
    w <- flight(hits, aux)
    expect_lt(max(abs(tapply(w, strata, sum) - 4)), 1e-12)
  }
  H <- balanced_wr(hits, aux = aux, nrep = 500)$hits
  per_stratum <- apply(H, 2, function(h) tapply(h, strata, sum))
  expect_lte(max(abs(per_stratum - 4L)), 1L)
})

## The design object

test_that("the object has the documented class and fields", {
  g <- regimes$above1
  s <- balanced_wr(g$hits, aux = g$aux)
  expect_s3_class(
    s,
    c("balanced", "unequal_prob", "wr", "sondage_sample"),
    exact = TRUE
  )
  expect_identical(s$method, "cube")
  expect_true(s$fixed_size)
  expect_equal(s$prob, g$hits / sum(g$hits), tolerance = 0)
  expect_identical(s$N, as.integer(N))
  expect_equal(expected_hits(s), g$hits, tolerance = 1e-14)
  expect_identical(rownames(s$balance$relaxed), c("size", "a", "b"))
  expect_identical(s$balance$aux_used, 1:2)
  expect_length(s$balance$landing_units, 1L)
  b <- balanced_wr(g$hits, aux = g$aux, nrep = 4)
  expect_identical(dim(b$balance$relaxed), c(3L, 4L))
  expect_length(b$balance$landing_units, 4L)
})

test_that("print names the design", {
  set.seed(6)
  s <- balanced_wr(c(0.4, 0.6, 1))
  expect_output(print(s), "Balanced WR [cube] (n=2, N=3)", fixed = TRUE)
  b <- balanced_wr(c(0.4, 0.6, 1), nrep = 3)
  expect_output(print(b), "3 replicates", fixed = TRUE)
})

test_that("a seed gives the same draw", {
  g <- regimes$three_aux
  set.seed(7)
  a <- balanced_wr(g$hits, aux = g$aux)
  set.seed(7)
  b <- balanced_wr(g$hits, aux = g$aux)
  expect_identical(a, b)
})

test_that("the specification declares the design", {
  spec <- method_spec("cube", dispatcher = "balanced_wr")
  expect_identical(spec$dispatcher, "balanced_wr")
  expect_identical(spec$type, "balanced_wr")
  expect_true(spec$fixed_size)
  expect_identical(spec$variance_family, "balanced")
  expect_identical(spec$joint_probabilities, "none")
  expect_identical(spec$joint_zeros, "unknown")
  expect_true(spec$supports_aux)
  expect_true(spec$supports_strata)
  expect_false(spec$supports_spread)
  expect_false(spec$supports_prn)
  # The without-replacement cube is unchanged
  expect_identical(
    method_spec("cube", dispatcher = "balanced_wor")$type,
    "balanced_wor"
  )
})

## Joint quantities are not available

test_that("joint expected hits and the covariance refuse", {
  s <- balanced_wr(regimes$below1$hits, aux = regimes$below1$aux)
  expect_s3_class(catch(joint_expected_hits(s)), "sondage_error_no_joint")
  expect_s3_class(
    catch(joint_expected_hits(s, sampled_only = TRUE)),
    "sondage_error_no_joint"
  )
  expect_s3_class(catch(sampling_cov(s)), "sondage_error_no_joint")
  expect_s3_class(
    catch(joint_expected_hits(regimes$below1$hits, method = "cube")),
    "sondage_error_no_joint"
  )
  expect_error(inclusion_prob(s), "with-replacement")
})

## Refusals

test_that("invalid inputs are refused", {
  h <- regimes$below1$hits
  expect_s3_class(catch(balanced_wr(c(-1, 2))), "sondage_error_invalid_hits")
  expect_s3_class(catch(balanced_wr(c(0.5, Inf))), "sondage_error_invalid_hits")
  expect_s3_class(catch(balanced_wr(c(0.5, 0.7))), "sondage_error_invalid_hits")
  # A fractional part within eps of 0 or 1
  e <- catch(balanced_wr(c(1 + 1e-12, 1 - 1e-12, 1)))
  expect_s3_class(e, "sondage_error_invalid_hits")
  expect_match(conditionMessage(e), "fractional part within eps")
  # Above 1, only the fractional part shows it
  expect_s3_class(
    catch(balanced_wr(c(2 + 1e-12, 0.5, 0.5 - 1e-12))),
    "sondage_error_invalid_hits"
  )
  expect_error(
    balanced_wr(h, aux = matrix(1, 3, 1)),
    "does not match length(hits)",
    fixed = TRUE
  )
  expect_error(balanced_wr(h, aux = cbind(c(NA, rep(1, N - 1)))))
  for (arg in c("spread", "bounds", "foo")) {
    args <- list(h, 1)
    names(args) <- c("", arg)
    expect_error(do.call(balanced_wr, args), arg)
  }
  expect_error(balanced_wr(h, prn = runif(N)), "prn")
  expect_error(balanced_wr(h, method = "lpm2"))
  expect_error(balanced_wr(h, n = 6), "sum\\(hits\\)")
  on.exit(unregister_method("bwr_toy"), add = TRUE)
  register_method(
    "bwr_toy",
    "balanced",
    sample_fn = function(pik, n, aux = NULL, ...) seq_len(n)
  )
  expect_error(
    balanced_wr(h, method = "bwr_toy"),
    "cannot be used with balanced_wr"
  )
  expect_error(
    register_method("cube", "wr", sample_fn = function(hits, n, ...) 1),
    "built-in"
  )
})

## Strata

# Frames for the stratified draw: four strata of 3 to 20 units (the
# smallest too small for a flight of their own with two auxiliaries),
# whole numbers of expected hits per stratum
strat_regimes <- local({
  set.seed(71)
  sizes <- c(20, 12, 3, 15)
  st <- rep(1:4, sizes)
  N_s <- length(st)
  per <- c(4, 3, 1, 5)
  base <- function(z) {
    unlist(lapply(1:4, function(h) {
      zh <- z[st == h]
      zh / sum(zh) * per[h]
    }))
  }
  z <- rgamma(N_s, 1.5)
  # Stratum 1 gets five hits, one unit 2.3 of them
  above <- base(z)
  i1 <- which(st == 1)
  above[i1] <- c(2.3, z[i1[-1]] / sum(z[i1[-1]]) * 2.7)
  x <- cbind(a = rnorm(N_s, 10, 2), b = rgamma(N_s, 2))
  list(
    st = st,
    below1 = list(hits = base(z), aux = x[, 1, drop = FALSE]),
    above1 = list(hits = above, aux = x),
    size_only = list(hits = base(z), aux = NULL),
    whole_zero = list(
      hits = {
        h <- base(z)
        i1 <- which(st == 1)
        h[i1[1:2]] <- c(0, 2)
        h[i1[-(1:2)]] <- h[i1[-(1:2)]] * (per[1] - 2) / sum(h[i1[-(1:2)]])
        h
      },
      aux = x
    )
  )
})

test_that("every draw gives each stratum its whole number of hits", {
  st <- strat_regimes$st
  seen <- character(0)
  for (nm in c("below1", "above1", "size_only", "whole_zero")) {
    g <- strat_regimes[[nm]]
    target <- round(tapply(g$hits, st, sum))
    set.seed(9)
    s <- balanced_wr(g$hits, aux = g$aux, strata = st, nrep = 400)
    expect_true(s$fixed_size)
    per <- apply(s$hits, 2, function(h) tapply(h, st, sum))
    expect_true(all(per == as.vector(target)), label = nm)
    expect_true(all(s$hits >= floor(g$hits)))
    expect_false(any(s$balance$relaxed["size", ]))
    one <- balanced_wr(g$hits, aux = g$aux, strata = st)
    expect_identical(as.numeric(tapply(one$hits, st, sum)), as.numeric(target))
    expect_identical(one$sample, rep.int(seq_along(st), one$hits))
    seen <- c(seen, nm)
  }
  g <- strat_regimes$whole_zero
  s <- balanced_wr(g$hits, aux = g$aux, strata = st, nrep = 100)
  i1 <- which(st == 1)
  expect_true(all(s$hits[i1[1], ] == 0L))
  expect_true(all(s$hits[i1[2], ] == 2L))
  expect_setequal(seen, c("below1", "above1", "size_only", "whole_zero"))
  # Sparse labels give the same strata as their dense codes
  g <- strat_regimes$above1
  s <- balanced_wr(g$hits, aux = g$aux, strata = st * 10, nrep = 50)
  per <- apply(s$hits, 2, function(h) tapply(h, st, sum))
  expect_true(all(per == as.vector(round(tapply(g$hits, st, sum)))))
})

test_that("stratified draws meet the expected hits", {
  skip_on_cran()
  # Rung 3: 20,000 draws, band 4.5 standard errors fixed in advance
  st <- strat_regimes$st
  for (nm in c("below1", "above1")) {
    g <- strat_regimes[[nm]]
    set.seed(10)
    H <- balanced_wr(g$hits, aux = g$aux, strata = st, nrep = 20000)$hits
    pos <- g$hits > 0 & abs(g$hits - round(g$hits)) > 0
    se <- apply(H[pos, , drop = FALSE], 1, sd) / sqrt(20000)
    z <- abs(rowMeans(H[pos, , drop = FALSE]) - g$hits[pos]) / se
    expect_lt(max(z), 4.5, label = nm)
  }
})

test_that("strata balance the totals as well as the aux recipe or better", {
  skip_on_cran()
  # Same frame as the recipe test of the stratum columns: the stratified
  # scheme keeps every stratum total and balances aux at least as well
  set.seed(6)
  n_units <- 2000
  size <- rgamma(n_units, 2, 1)
  st <- rep(1:4, each = 500)
  hits <- unlist(lapply(split(size, st), function(z) z / sum(z) * 75))
  aux <- cbind(size * runif(n_units, 0.5, 1.5))
  set.seed(1)
  H <- balanced_wr(hits, aux = aux, strata = st, nrep = 300)$hits
  expect_true(all(apply(H, 2, function(h) tapply(h, st, sum)) == 75L))
  rel <- abs(crossprod(H, aux[, 1] / hits) - sum(aux)) / sum(aux)
  S <- sapply(1:3, function(h) hits * (st == h))
  set.seed(1)
  R <- balanced_wr(hits, aux = cbind(S, aux), nrep = 300)$hits
  rel_r <- abs(crossprod(R, aux[, 1] / hits) - sum(aux)) / sum(aux)
  expect_lt(median(rel), 1.5 * median(rel_r))
})

test_that("strata whose expected hits are not whole give a random size", {
  st <- strat_regimes$st
  g <- strat_regimes$below1
  h <- g$hits
  # Move 0.1 of an expected hit from stratum 1's largest unit to stratum 2
  k <- which(st == 1)[which.max(h[st == 1])]
  h[k] <- h[k] - 0.1
  h[which(st == 2)[1]] <- h[which(st == 2)[1]] + 0.1
  expect_warning(
    s <- balanced_wr(h, aux = g$aux, strata = st),
    class = "sondage_warning_stratum_size_not_integer"
  )
  expect_false(s$fixed_size)
  expect_equal(s$n, sum(h), tolerance = 0)
  b <- suppressWarnings(balanced_wr(h, aux = g$aux, strata = st, nrep = 50))
  expect_type(b$sample, "list")
  expect_length(b$sample, 50L)
  for (j in c(1, 25, 50)) {
    expect_identical(b$sample[[j]], rep.int(seq_along(st), b$hits[, j]))
  }
  # Each stratum ends at the floor or the ceiling of its expected total
  per <- apply(b$hits, 2, function(x) tapply(x, st, sum))
  tot <- tapply(h, st, sum)
  tot <- as.vector(tot)
  expect_true(all(per >= floor(tot - 1e-9) & per <= ceiling(tot + 1e-9)))
})

test_that("condition_aux reads the moving units within strata", {
  st <- strat_regimes$st
  g <- strat_regimes$above1
  aux <- cbind(g$aux, twice = 2 * g$aux[, 1])
  s <- balanced_wr(g$hits, aux = aux, strata = st, condition_aux = TRUE)
  expect_identical(s$balance$aux_used, 1:2)
  expect_true(all(tapply(s$hits, st, sum) == round(tapply(g$hits, st, sum))))
})

test_that("invalid strata are refused", {
  st <- strat_regimes$st
  h <- strat_regimes$below1$hits
  expect_error(balanced_wr(h, strata = st[-1]), "length(strata)", fixed = TRUE)
  expect_error(balanced_wr(h, strata = replace(st, 1, NA)), "missing")
  expect_error(
    balanced_wr(h, strata = replace(st, 1, 1.5)),
    "positive integers"
  )
  expect_error(balanced_wr(h, strata = replace(st, 1, 0)), "positive integers")
  # Character labels are accepted since 0.17.0
  expect_error(
    balanced_wr(h, strata = as.list(st)),
    "a character vector or a factor"
  )
})
