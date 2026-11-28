# Exact joint expected hits of Chromy's randomized procedure

## Oracles that share no code with the C routine

# Hit chances along one processing order of fractional parts p, as the
# draw takes them: from state s = T - floor(V_prev), and the integer
# crossed. The walk ends at exactly sum(p), a whole number.
chromy_steps <- function(p) {
  K <- length(p)
  out <- matrix(0, K, 3, dimnames = list(NULL, c("p0", "p1", "d")))
  V <- cumsum(p)
  V[K] <- round(V[K])
  VIp <- 0
  VFp <- 0
  for (t in seq_len(K)) {
    VI <- floor(V[t])
    VF <- V[t] - VI
    ph <- if (VI == VIp) {
      c((VF - VFp) / (1 - VFp), 0)
    } else {
      c(1, if (VFp > 0) VF / VFp else 0)
    }
    out[t, ] <- c(ph, VI - VIp)
    VIp <- VI
    VFp <- VF
  }
  out
}

# E(I_k I_l) for one order by enumerating every path of the procedure
enumerate_order <- function(p) {
  st <- chromy_steps(p)
  K <- length(p)
  J <- matrix(0, K, K)
  walk <- function(t, s, prob, sel) {
    if (prob == 0) {
      return(invisible())
    }
    if (t > K) {
      J[sel, sel] <<- J[sel, sel] + prob
      return(invisible())
    }
    ph <- st[t, 1L + s]
    if (ph > 0) {
      walk(t + 1, s + 1 - st[t, "d"], prob * ph, c(sel, t))
    }
    if (ph < 1) walk(t + 1, s - st[t, "d"], prob * (1 - ph), sel)
  }
  walk(1, 0, 1, integer(0))
  J
}

# Whole and fractional parts as systematic_mr takes them: exact floors, a
# whole number kept whole within 64 ulp, fractional parts scaled to sum to
# what the whole parts leave, and a part scaled to 1 made whole
split_hits <- function(hits) {
  n <- round(sum(hits))
  x <- n * hits / sum(hits)
  r0 <- round(x)
  snap <- r0 >= 1 & abs(x - r0) <= 64 * .Machine$double.eps * x
  x[snap] <- r0[snap]
  f <- floor(x)
  r <- x - f
  repeat {
    left <- n - sum(f)
    if (left == 0) {
      r[] <- 0
      break
    }
    r[r > 0] <- r[r > 0] * left / sum(r[r > 0])
    up <- r >= 1
    if (!any(up)) {
      break
    }
    f[up] <- f[up] + 1
    r[up] <- 0
  }
  list(f = f, r = r)
}

# E(K_k K_l) of the randomized draw: whole parts with certainty, the start
# drawn with probability r_start / sum(r), as in the sampler's C code
enumerate_chromy <- function(hits) {
  sp <- split_hits(hits)
  f <- sp$f
  r <- sp$r
  a <- which(r > 0)
  N <- length(hits)
  JI <- matrix(0, N, N)
  for (s in seq_along(a)) {
    ord <- a[c(s:length(a), seq_len(s - 1))]
    JI[ord, ord] <- JI[ord, ord] + r[a[s]] / sum(r[a]) * enumerate_order(r[ord])
  }
  E <- outer(f, f) + outer(f, r) + outer(r, f) + JI
  diag(E) <- f^2 + 2 * f * r + r
  E
}

# Largest elementwise difference, since expect_equal() bounds the mean
expect_entries <- function(actual, expected, tol) {
  expect_identical(dim(actual), dim(expected))
  expect_lt(max(abs(unname(actual) - unname(expected))), tol)
}

## Agreement with the oracles

test_that("joint expected hits equal the enumeration of the procedure", {
  # Frames with whole parts, ties, dyadic sums and one fractional place
  set.seed(21)
  kinds <- character(0)
  for (r in 1:60) {
    N <- sample(2:8, 1)
    kind <- c("continuous", "whole parts", "dyadic", "equal")[r %% 4 + 1]
    hits <- switch(
      kind,
      continuous = expected_hits(rlnorm(N), sample(1:N, 1)),
      "whole parts" = {
        h <- runif(N) + sample(0:2, N, TRUE)
        h * max(1, round(sum(h))) / sum(h)
      },
      dyadic = {
        h <- sample(1:4, N, TRUE) / 4
        h * max(1, round(sum(h))) / sum(h)
      },
      equal = rep(sample(1:N, 1) / N, N)
    )
    s <- unequal_prob_wr(hits, method = "chromy")
    E <- enumerate_chromy(hits)
    J <- joint_expected_hits(s)
    expect_entries(J, E, 1e-12)
    idx <- which(s$hits > 0)
    expect_entries(
      joint_expected_hits(s, sampled_only = TRUE),
      E[idx, idx, drop = FALSE],
      1e-12
    )
    kinds <- c(kinds, kind)
  }
  expect_setequal(kinds, c("continuous", "whole parts", "dyadic", "equal"))
})

test_that("the worked example of Chauvet (2021) is reproduced", {
  # Section 5 of the preprint, N = 8 and n = 4, rounded to 3 decimals
  pik <- c(0.2, 0.4, 0.7, 0.4, 0.6, 0.6, 0.3, 0.8)
  paper <- rbind(
    c(0.200, 0.041, 0.133, 0.075, 0.116, 0.108, 0.046, 0.081),
    c(NA, 0.400, 0.171, 0.142, 0.224, 0.227, 0.099, 0.297),
    c(NA, NA, 0.700, 0.209, 0.410, 0.415, 0.207, 0.555),
    c(NA, NA, NA, 0.400, 0.118, 0.224, 0.113, 0.319),
    c(NA, NA, NA, NA, 0.600, 0.293, 0.165, 0.474),
    c(NA, NA, NA, NA, NA, 0.600, 0.065, 0.469),
    c(NA, NA, NA, NA, NA, NA, 0.300, 0.205),
    c(NA, NA, NA, NA, NA, NA, NA, 0.800)
  )
  J <- unname(joint_expected_hits(unequal_prob_wr(pik, method = "chromy")))
  keep <- !is.na(paper)
  expect_lt(max(abs(J[keep] - paper[keep])), 5e-4)
})

test_that("three units at 2/3 give every pair 1/3", {
  # Closed form: the three pairs are equivalent under rotation, and they
  # share n (n - 1) = 2
  J <- joint_expected_hits(unequal_prob_wr(rep(2 / 3, 3), method = "chromy"))
  expect_lt(max(abs(J[upper.tri(J)] - 1 / 3)), 1e-14)
  expect_lt(max(abs(diag(J) - 2 / 3)), 1e-14)
})

test_that("row sums equal n times the expected hits on every frame", {
  # Total hits are n on every draw, so sum_l E(K_k K_l) = n E(K_k). The
  # identity covers every entry, at sizes enumeration cannot reach.
  set.seed(22)
  sizes <- integer(0)
  for (r in 1:40) {
    N <- sample(c(10, 50, 300), 1)
    h <- rlnorm(N, 0, sample(c(0.3, 1.5), 1))
    if (r %% 3 == 0) {
      h <- round(h * 4) / 4 + 0.25
    }
    hits <- expected_hits(h, sample(1:(2 * N), 1))
    n <- round(sum(hits))
    J <- joint_expected_hits(unequal_prob_wr(hits, method = "chromy"))
    expect_lt(max(abs(rowSums(J) - n * hits) / (1 + n * hits)), 1e-10)
    sizes <- c(sizes, N)
  }
  expect_setequal(sizes, c(10, 50, 300))
})

test_that("the sampled-only matrix is the submatrix of the full one", {
  set.seed(23)
  hits <- expected_hits(rlnorm(400), 60)
  s <- unequal_prob_wr(hits, method = "chromy")
  idx <- which(s$hits > 0)
  expect_entries(
    joint_expected_hits(s, sampled_only = TRUE),
    joint_expected_hits(s)[idx, idx],
    1e-12
  )
})

test_that("draws of the sampler match the exact values", {
  skip_on_cran()
  # The draws do not go through the joint code. Band: 4.5 standard errors.
  set.seed(24)
  hits <- c(1.6, 0.3, 0.45, 2.2, 0.15, 0.7, 0.6)
  E <- joint_expected_hits(unequal_prob_wr(hits, method = "chromy"))
  R <- 2e5
  H <- unequal_prob_wr(hits, method = "chromy", nrep = R)$hits
  M <- tcrossprod(H) / R
  se <- sqrt(pmax(tcrossprod(H^2) / R - M^2, 0) / R)
  expect_true(all(abs(M - E) <= 4.5 * se + 1e-12))
})

## Zeros

test_that("one fractional place gives exact zeros, more gives none", {
  # Fractional parts summing to 1: a single unit is drawn among them, so
  # those pairs are never hit together
  hits <- c(1.25, 0.25, 0.25, 2.25)
  J <- joint_expected_hits(unequal_prob_wr(hits, method = "chromy"))
  expect_identical(J[2, 3], 0)
  expect_lt(abs(J[1, 2] - 0.25), 1e-14)
  # With at least two places, every pair below one expected hit is
  # positive (Chauvet, 2021, for the randomized procedure)
  set.seed(25)
  checked <- 0L
  for (r in 1:300) {
    N <- sample(6:30, 1)
    # sample.int, since sample(2:2, 1) would draw from 1:2
    n <- 1L + sample.int(N %/% 3 - 1L, 1)
    hits <- expected_hits(rlnorm(N, 0, sample(c(0.3, 1, 2.5), 1)), n)
    if (any(hits >= 1)) {
      next
    }
    J <- joint_expected_hits(unequal_prob_wr(hits, method = "chromy"))
    expect_gt(min(J[upper.tri(J)]), 0)
    checked <- checked + 1L
  }
  expect_gte(checked, 150L)
})

## Arguments

test_that("nsim is refused, since the exact matrix does not read it", {
  hits <- expected_hits(c(3, 1, 4, 1, 5, 9, 2, 6), 3)
  s <- unequal_prob_wr(hits, method = "chromy")
  # It was accepted and ignored, while an eps given to an exact method is
  # refused
  expect_error(joint_expected_hits(s, nsim = 5L), "'nsim' has no effect")
  # The draw stream is not used
  set.seed(1)
  joint_expected_hits(s)
  after <- runif(1)
  set.seed(1)
  expect_identical(runif(1), after)
})

## No fractional part is dropped

test_that("a fractional part far below 1e-9 is kept", {
  # The sampler once dropped fractional parts up to 1e-9, so a unit at
  # 5e-10 was never drawn and a unit at 2 + 5e-10 always got 2
  hits <- c(5e-10, 1 - 5e-10, 2 + 3e-12, 1.5 - 3e-12, 0.5)
  s <- unequal_prob_wr(hits, method = "chromy")
  J <- joint_expected_hits(s)
  expect_entries(J, enumerate_chromy(hits), 1e-12)
  # Below one expected hit, E(K^2) = E(K)
  expect_lt(abs(J[1, 1] - 5e-10) / 5e-10, 1e-6)
  # E(K^2) of the unit at 2 + 3e-12 is 4 + 5 * 3e-12
  expect_gt(J[3, 3], 4)
  expect_lt(max(abs(rowSums(J) - 5 * hits)), 1e-12)
})

test_that("a fractional part of 1e-3 is drawn at its rate", {
  skip_on_cran()
  # 2e5 draws: about 200 hits expected, band of 4.5 standard errors
  hits <- c(2 + 1e-3, 0.999, 1.5, 0.5)
  set.seed(26)
  H <- unequal_prob_wr(hits, method = "chromy", nrep = 2e5)$hits
  expect_true(all(H[1, ] %in% 2:3))
  extra <- mean(H[1, ] == 3)
  expect_lt(abs(extra - 1e-3), 4.5 * sqrt(1e-3 * (1 - 1e-3) / 2e5))
})

test_that("a whole number a few ulps low stays whole", {
  # n * prob can bring 2 back as 2 - 2 ulp, which the split snaps to 2
  hits <- c(2 - 4 * .Machine$double.eps, 0.5, 0.5 + 4 * .Machine$double.eps)
  s <- unequal_prob_wr(hits, method = "chromy", nrep = 50)
  expect_true(all(s$hits[1, ] == 2))
})
