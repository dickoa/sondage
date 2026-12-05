## Joint inclusion probabilities on frames with units near certainty
##
## The sum tolerance lets sum(pik) fall short of a whole number by more
## than 1 - pik for a unit near 1. Brewer's two-draw formula then divided
## by zero or a negative number (NaN for rep(1 - 2e-12, 2)), and the
## closed forms of Sampford left the Frechet bounds by the size of the
## residue (-8e-12 on c(1 - 1e-12, 1 - 1e-11, 2e-12)).

near_certain_frames <- list(
  two = rep(1 - 2e-12, 2),
  three = c(1 - 1e-12, 1 - 1e-11, 2e-12),
  exact2 = c(1 - 2^-40, 1 - 2^-36, 2^-40 + 2^-36),
  floor2 = c(1 - 2^-53, 0.25, 0.75, 2^-53),
  four = c(1 - 1e-13, 1 - 1e-13, 0.5, 0.5 + 2e-13),
  cert = c(1, 1 - 2e-12, 1 - 2e-12),
  n3 = c(1 - 1e-12, 1 - 1e-12, 1 - 1e-12, 3e-12),
  n3b = c(1 - 1e-12, 1 - 1e-12, 0.4, 0.3, 0.3 - 5e-12),
  n4b = c(1 - 1e-12, 1 - 1e-12, 1 - 1e-12, 0.25, 0.25, 0.25, 0.25 - 6e-12),
  n4c = c(1 - 1e-11, 1 - 2e-11, 0.5, 0.5, 0.2, 0.8 - 1e-11)
)

## Every route, the high-entropy approximation included, stays inside
## the Frechet bounds of its diagonal. An exact joint carries the
## marginals its design realizes, within the residue of the sum (below
## 1e-10 here) or the calibration tolerance of pik; an approximate or
## independent one carries pik itself.
expect_valid_joint <- function(J, p, label, realized = FALSE) {
  od <- row(J) != col(J)
  d <- unname(diag(J))
  lo <- pmax(0, outer(d, d, "+") - 1)
  hi <- outer(d, d, pmin)
  # A few ulps for products such as Poisson's p_i p_j
  tol <- 4 * .Machine$double.eps
  expect_true(all(is.finite(J)), label = label)
  expect_identical(unname(J), unname(t(J)), label = label)
  if (realized) {
    expect_true(all(d >= 0 & d <= 1), label = label)
    expect_lt(max(abs(d - unname(p))), 1e-9, label = label)
  } else {
    expect_identical(d, unname(p), label = label)
  }
  expect_true(all(J[od] >= 0), label = label)
  expect_true(all(J[od] <= hi[od] + tol), label = label)
  expect_true(all(J[od] >= lo[od] - tol), label = label)
}

test_that("every WOR joint is finite and inside its bounds near certainty", {
  methods <- c(
    "brewer",
    "cps",
    "sampford",
    "systematic",
    "sps",
    "pareto",
    "poisson"
  )
  checked <- character(0)
  exact <- character(0)
  for (m in methods) {
    for (f in names(near_certain_frames)) {
      p <- near_certain_frames[[f]]
      r <- rev(seq_along(p))
      key <- paste(m, f)
      # Brewer's joint is exact with two draws among the units below 1,
      # and by enumeration on a small frame with more
      real <- m %in%
        c("cps", "sampford", "systematic") ||
        (m == "brewer" && sondage:::.brewer_exact_route(p) != "none")
      if (real) {
        exact <- c(exact, key)
      }
      expect_valid_joint(
        suppressWarnings(joint_inclusion_prob(p, method = m)),
        p,
        paste(key, "full"),
        real
      )
      expect_valid_joint(
        suppressWarnings(joint_inclusion_prob(p, method = m, sample = r)),
        p[r],
        paste(key, "sample"),
        real
      )
      set.seed(1)
      # CPS reports the gap the sum residue leaves on frames such as
      # 'three' (a correct warning, its own test is elsewhere)
      s <- withCallingHandlers(
        unequal_prob_wor(p, method = m),
        sondage_warning_cps_calibration = function(w) {
          invokeRestart("muffleWarning")
        }
      )
      expect_valid_joint(
        suppressWarnings(joint_inclusion_prob(s)),
        p,
        paste(key, "design"),
        real
      )
      sel <- s$sample
      expect_valid_joint(
        suppressWarnings(joint_inclusion_prob(s, sampled_only = TRUE)),
        p[sel],
        paste(key, "sampled_only"),
        real
      )
      checked <- c(checked, key)
    }
  }
  expect_setequal(
    checked,
    as.vector(outer(methods, names(near_certain_frames), paste))
  )
  # Every frame here is small enough for Brewer's exact joint
  expect_true(all(paste("brewer", names(near_certain_frames)) %in% exact))
})

## Rung 2 oracle for Brewer's two-draw procedure, written from Brewer
## (1963) with draw probabilities p_k = pi_k / 2: the first draw takes k
## with chance proportional to p_k (1 - p_k) / (1 - 2 p_k), the second
## takes l with chance p_l / (1 - p_k). Summing over the two orders gives
## pi_kl. The divisor 1 - 2 p_k is floored at 1e-15 / 2, the floor the
## sampler applies to n - 2 pi_k, so that a frame reaching it gives the
## law of the draw.
brewer_two_oracle <- function(pik) {
  p <- pik / 2
  first <- p * (1 - p) / pmax(1 - 2 * p, 1e-15 / 2)
  first <- first / sum(first)
  N <- length(p)
  J <- matrix(0, N, N)
  for (k in seq_len(N)) {
    for (l in seq_len(N)) {
      if (k != l) {
        J[k, l] <- first[k] * p[l] / (1 - p[k]) + first[l] * p[k] / (1 - p[l])
      }
    }
  }
  # Two units are drawn, so a unit's probability is the sum of its pairs
  diag(J) <- rowSums(J)
  J
}

test_that("Brewer's two-draw joint matches the enumeration of both orders", {
  # The oracle on a closed-form case: two units of 1 / 2 among four
  # equal units give 1 / 6 for every pair
  expect_equal(brewer_two_oracle(rep(0.5, 4))[1, 2], 1 / 6)
  set.seed(12)
  frames <- c(
    lapply(1:20, function(i) inclusion_prob(rgamma(sample(3:12, 1), 2), 2)),
    list(near_certain_frames$exact2, near_certain_frames$floor2)
  )
  for (i in seq_along(frames)) {
    p <- frames[[i]]
    J <- joint_inclusion_prob(p, method = "brewer")
    expect_equal(J, brewer_two_oracle(p), tolerance = 1e-12, info = i)
  }
  # The pair (2, 3) of floor2 is about 5e-16, set by the floor. The
  # whole-matrix comparison above cannot see it, and expect_equal()
  # compares values this small in absolute terms, so take the ratio
  p <- near_certain_frames$floor2
  ratio <- joint_inclusion_prob(p, method = "brewer")[2, 3] /
    brewer_two_oracle(p)[2, 3]
  expect_lt(abs(ratio - 1), 1e-8)
})

test_that("the review frames give no NaN and no negative entry", {
  for (p in list(
    rep(1 - 2e-12, 2),
    c(1, 1 - 2e-12, 1 - 2e-12),
    c(1 - 1e-12, 1 - 1e-11, 2e-12)
  )) {
    for (m in c("brewer", "sampford")) {
      J <- joint_inclusion_prob(p, method = m)
      expect_false(anyNA(J), label = m)
      expect_gte(min(J), 0, label = m)
    }
  }
})

test_that("names and a permuted frame carry through the two-draw joint", {
  p <- c(a = 0.3, b = 0.9, c = 0.5, d = 0.3)
  J <- joint_inclusion_prob(p, method = "brewer")
  o <- c(3, 1, 4, 2)
  Jp <- joint_inclusion_prob(p[o], method = "brewer")
  expect_equal(unname(Jp), unname(J[o, o]), tolerance = 1e-14)
  Js <- joint_inclusion_prob(p, method = "brewer", sample = c(4, 2))
  expect_equal(unname(Js), unname(J[c(4, 2), c(4, 2)]), tolerance = 0)
})

## Exact joints stay at or below 1
##
## The exact joints carry the marginals their design realizes on the
## diagonal. On frames with several units one or a few ulp below 1, the
## sums over the samples of CPS, Sampford and Brewer rounded to
## 1 + 2^-52, and sampling_cov() returned variances of -2.2e-16.
##
## Whether a given frame rounds above 1 depends on the platform (fused
## multiply-add, the width of long double). The first test injects the
## excess, so it reaches the cap everywhere. The second holds the bounds
## on frames that exceeded 1 on x86_64 without fused multiply-add.

# A joint function whose first diagonal entry is one ulp above 1. The
# CPS helper also checks the draws, which are vectors and pass unchanged
one_ulp_above <- function(name) {
  f <- get(name, envir = asNamespace("sondage"))
  function(...) {
    J <- f(...)
    if (is.matrix(J)) {
      J[1, 1] <- 1 + 2^-52
    }
    J
  }
}

test_that("a built-in joint one ulp above 1 is capped at 1", {
  local_mocked_bindings(
    .cps_check_calibration = one_ulp_above(".cps_check_calibration"),
    .brewer_two_jip = one_ulp_above(".brewer_two_jip"),
    .package = "sondage"
  )
  p <- c(0.9, 0.6, 0.5)
  seen <- character(0)
  for (method in c("cps", "brewer")) {
    s <- unequal_prob_wor(p, method)
    for (J in list(
      joint_inclusion_prob(s),
      joint_inclusion_prob(s, sampled_only = TRUE),
      joint_inclusion_prob(p, method = method)
    )) {
      expect_identical(J[1, 1], 1, label = method)
      expect_lte(max(J), 1, label = method)
    }
    expect_gte(min(diag(sampling_cov(s))), 0, label = method)
    seen <- c(seen, method)
  }
  expect_setequal(seen, c("cps", "brewer"))
})

test_that("exact joints stay at or below 1 near certainty", {
  frames <- list(
    cps = c(1 - c(5, 5, 1, 8, 6) * 2^-53, 3 / 8 + 25 * 2^-53, 5 / 8),
    sampford = c(
      0x1.ffffffffffffbp-1,
      0x1.ffffffffffff4p-1,
      0x1.ffffffffffff7p-1,
      0x1.fffffffffffffp-1,
      0x1.34d0f8f18bdccp-2,
      0x1.659783873a0f9p-1,
      0x1.fffffffffffffp-1,
      0x1.ffffffffffffbp-1
    ),
    brewer = c(1 - 2 * 2^-53, 5 * 2^-53, 1 - 10 * 2^-53, 1 - 2^-53, 1 - 2^-53)
  )
  seen <- character(0)
  for (method in names(frames)) {
    p <- frames[[method]]
    J <- joint_inclusion_prob(unequal_prob_wor(p, method))
    expect_lte(max(J), 1)
    expect_gte(min(diag(sampling_cov(unequal_prob_wor(p, method)))), 0)
    expect_lte(max(joint_inclusion_prob(p, method = method)), 1)
    s <- unequal_prob_wor(p, method)
    expect_lte(max(joint_inclusion_prob(s, sampled_only = TRUE)), 1)
    seen <- c(seen, method)
  }
  expect_setequal(seen, c("cps", "sampford", "brewer"))
})
