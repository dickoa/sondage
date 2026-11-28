# The high-entropy marginal defect is checked on both routes of
# joint_inclusion_prob(), from the same row sums

## Helpers

catch <- function(expr) {
  tryCatch(expr, condition = function(cnd) cnd)
}

he_matrix <- function(pik, eps = 1e-6) {
  .Call(sondage:::C_high_entropy_jip, as.double(pik), as.double(eps))
}

# Row sums of the high-entropy matrix for some rows, written from the
# definition one row at a time. It shares no code with .he_row_sums() and
# needs no N x N matrix.
direct_row_sums <- function(pik, rows, eps = 1e-6) {
  cert <- pik >= 1 - eps
  valid <- pik > eps & pik < 1 - eps
  n <- sum(pik[valid])
  pairs <- sum(valid) >= 2 && n > 1 + eps
  if (pairs) {
    den <- n - (2 * n - 1) / (n - 1) * pik + sum(pik[valid]^2) / (n - 1)
    den[abs(den) < 1e-15] <- 1e-15
    ck <- (n - 1) / den
  }
  vapply(
    rows,
    function(i) {
      if (cert[i]) {
        return(sum(pmin(pik[i], pik)))
      }
      r <- pik[i] + sum(pmin(pik[i], pik[cert]))
      if (valid[i] && pairs) {
        for (j in setdiff(which(valid), i)) {
          f <- pik[i] * pik[j] * (ck[i] + ck[j]) / 2
          r <- r + min(max(f, 0), pik[i], pik[j])
        }
      }
      r
    },
    numeric(1)
  )
}

# Skewed n = 2 frame with a defect of about 6.9% of n
skewed <- c(
  0.190194,
  0.702073,
  0.168549,
  0.026420,
  0.441842,
  0.304860,
  0.109806,
  0.056256
)

## Row sums without the matrix

test_that("row sums match the definition, before the lower lift", {
  # Oracle: the row sums written from the definition, which share no code
  # with .he_row_sums(). They are those of the C matrix before its last
  # step, the lift to pi_i + pi_j - 1 (tested below). The counts show the
  # sweep
  # reached every branch: the pole, both clamps, certainty, tiny units
  # and ties. Unit k lies past the pole only when the other valid units
  # sum to less than 1, so every fourth frame puts a unit within eps of 1,
  # leaves a valid sum of 1.04 and adds one large unit.
  set.seed(3)
  reached <- c(pole = 0L, low = 0L, up = 0L, cert = 0L, tiny = 0L, ties = 0L)
  for (r in 1:400) {
    N <- sample(3:60, 1)
    n <- sample(c(2, 2, 3, 4, 8), 1)
    if (n >= N) {
      next
    }
    x <- rlnorm(N, 0, sample(c(0.2, 1, 2, 3), 1))
    if (r %% 3 == 0) {
      x <- rep(x[1:3], length.out = N)
    }
    pik <- inclusion_prob(x, n)
    if (r %% 5 == 0) {
      pik[sample(N, 1)] <- 1e-9
    }
    eps <- sample(c(1e-6, 1e-3, 0.05), 1)
    if (r %% 4 == 0) {
      big <- runif(1, 0.3, 0.8)
      rest <- runif(sample(3:6, 1), 0.5, 1)
      pik <- c(0.985, big, (1.04 - big) * rest / sum(rest))
      eps <- 0.02
    }
    expect_equal(
      .he_row_sums(pik, eps),
      direct_row_sums(pik, seq_along(pik), eps),
      tolerance = 1e-12
    )
    valid <- pik > eps & pik < 1 - eps
    nv <- sum(pik[valid])
    if (sum(valid) >= 2 && nv > 1 + eps) {
      p <- pik[valid]
      den <- nv - (2 * nv - 1) / (nv - 1) * p + sum(p^2) / (nv - 1)
      ck <- (nv - 1) / den
      f <- outer(p, p) * outer(ck, ck, "+") / 2
      diag(f) <- NA
      reached["pole"] <- reached["pole"] + any(den < 0)
      reached["low"] <- reached["low"] + any(f < 0, na.rm = TRUE)
      reached["up"] <- reached["up"] +
        any(f > outer(p, p, pmin), na.rm = TRUE)
      reached["ties"] <- reached["ties"] + (anyDuplicated(p) > 0)
    }
    reached["cert"] <- reached["cert"] + any(pik >= 1 - eps)
    reached["tiny"] <- reached["tiny"] + any(pik <= eps)
  }
  expect_true(all(reached >= 5L), info = paste(names(reached), reached))
})

test_that("a unit at the pole is summed as the C code patches it", {
  # Unit k's denominator times (n - 1) is S^2 - S + SS over the other
  # valid units, whatever pik[k] is. Others at (1/3, 1/3) make it zero,
  # so the C code replaces it by 1e-15, which can flip its sign.
  den <- function(p) {
    n <- sum(p)
    n - (2 * n - 1) / (n - 1) * p + sum(p^2) / (n - 1)
  }
  signs <- character(0)
  for (pik in list(
    c(1 / 3, 1 / 3, 0.4),
    c(1 / 3, 1 / 3, 0.5),
    c(1 / 3, 1 / 3, 0.9),
    c(1 / 3, 1 / 3, 0.5, 1e-9, 1)
  )) {
    d <- den(pik[pik > 1e-6 & pik < 1 - 1e-6])
    expect_lt(min(abs(d)), 1e-15)
    signs <- c(signs, as.character(sign(d[which.min(abs(d))])))
    expect_equal(
      .he_row_sums(pik, 1e-6),
      direct_row_sums(pik, seq_along(pik)),
      tolerance = 1e-12
    )
  }
  # A negative patched denominator is among the cases
  expect_true("-1" %in% signs)
})

test_that("row sums at large N match the direct sum on sampled rows", {
  set.seed(6)
  pik <- inclusion_prob(rlnorm(20000, 0, 2), 2)
  rows <- c(which.max(pik), sample(20000, 30))
  expect_equal(
    .he_row_sums(pik, 1e-6)[rows],
    direct_row_sums(pik, rows),
    tolerance = 1e-10
  )
  expect_equal(
    direct_row_sums(skewed, 1:8),
    rowSums(he_matrix(skewed)),
    tolerance = 1e-12
  )
})

## The lift to the Frechet lower bound

test_that("each pair is the clamped formula, raised to pi_i + pi_j - 1", {
  # Oracle: the pair from its definition. The formula gives 0.488 for the
  # pair (1, 4) of c(0.9, 0.8, 0.7, 0.6), where no design can go below
  # 0.9 + 0.6 - 1 = 0.5, and 0.494 for the pair (2, 3).
  # The clamped formula of a pair, before the lift
  pre <- function(pik, i, j, eps = 1e-6) {
    valid <- pik > eps & pik < 1 - eps
    n <- sum(pik[valid])
    ck <- (n - 1) /
      (n - (2 * n - 1) / (n - 1) * pik + sum(pik[valid]^2) / (n - 1))
    f <- pik[i] * pik[j] * (ck[i] + ck[j]) / 2
    min(max(f, 0), pik[i], pik[j])
  }
  lifted <- 0L
  set.seed(8)
  frames <- c(
    list(c(0.9, 0.8, 0.7, 0.6)),
    lapply(1:30, function(r) {
      N <- sample(6:40, 1)
      inclusion_prob(runif(N, 1, 2), round(0.75 * N))
    })
  )
  for (pik in frames) {
    N <- length(pik)
    J <- he_matrix(pik)
    want <- J
    for (i in 1:N) {
      for (j in 1:N) {
        if (i != j) {
          v <- pre(pik, i, j)
          lo <- pik[i] + pik[j] - 1
          lifted <- lifted + (v < lo)
          want[i, j] <- max(v, lo)
        }
      }
    }
    expect_equal(J, want, tolerance = 1e-14)
    s <- sample(N, min(N, 5))
    expect_equal(
      sondage:::.he_jip_sampled(pik, s, 1e-6),
      J[s, s],
      tolerance = 1e-14
    )
  }
  # The frames reach the lift, not only the other clamps
  expect_gt(lifted, 10L)
  expect_gt(lifted, 0L)
  J <- he_matrix(c(0.9, 0.8, 0.7, 0.6))
  expect_equal(J[1, 4], 0.5)
  expect_equal(J[2, 3], 0.5)
  expect_identical(he_jip(c(0.9, 0.8, 0.7, 0.6)), J)
})

## The two routes warn on the same designs

test_that("the sampled-only route warns exactly when the full route does", {
  set.seed(7)
  warned <- 0L
  quiet <- 0L
  for (r in 1:120) {
    N <- sample(c(6, 10, 25, 60), 1)
    n <- sample(2:4, 1)
    pik <- inclusion_prob(rlnorm(N, 0, sample(c(0.5, 1.5, 2.5), 1)), n)
    # sps, not brewer: Brewer's method with two draws has exact joint
    # probabilities; sps keeps the approximation at every n
    s <- unequal_prob_wor(pik, method = "sps")
    full <- catch(joint_inclusion_prob(s))
    full_warns <- inherits(full, "sondage_warning_high_entropy_defect")
    for (k in 1:3) {
      s <- unequal_prob_wor(pik, method = "sps")
      sub <- catch(joint_inclusion_prob(s, sampled_only = TRUE))
      expect_identical(
        inherits(sub, "sondage_warning_high_entropy_defect"),
        full_warns
      )
      if (full_warns) {
        expect_equal(sub$defect, full$defect, tolerance = 1e-12)
      }
    }
    if (full_warns) warned <- warned + 1L else quiet <- quiet + 1L
  }
  expect_gte(warned, 5L)
  expect_gte(quiet, 5L)
})

test_that("every high-entropy method warns on the sampled-only route", {
  # Brewer's method with two draws, as here, has exact joint
  # probabilities and nothing to warn about; with three draws or more no
  # frame searched reached the 5% defect, so it is covered by the silent
  # exact route
  set.seed(1)
  b <- unequal_prob_wor(skewed, method = "brewer")
  expect_no_warning(joint_inclusion_prob(b, sampled_only = TRUE))
  expect_no_warning(joint_inclusion_prob(b))
  covered <- "brewer"
  for (m in c("sps", "pareto", "cube")) {
    set.seed(1)
    s <- if (m == "cube") {
      balanced_wor(skewed)
    } else {
      unequal_prob_wor(skewed, method = m)
    }
    w <- catch(joint_inclusion_prob(s, sampled_only = TRUE))
    expect_s3_class(w, "sondage_warning_high_entropy_defect")
    expect_equal(
      w$defect,
      max(abs(rowSums(he_matrix(skewed)) - 2 * skewed)),
      tolerance = 1e-12
    )
    covered <- c(covered, m)
  }
  expect_setequal(covered, sondage:::.he_jip_methods)
})

test_that("exact methods and single draws do not warn", {
  set.seed(1)
  s <- unequal_prob_wor(skewed, method = "cps")
  expect_no_warning(joint_inclusion_prob(s, sampled_only = TRUE))
  one <- skewed / 2
  s <- unequal_prob_wor(one, method = "brewer")
  expect_no_warning(joint_inclusion_prob(s, sampled_only = TRUE))
})
