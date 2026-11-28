# Brewer's method: exact joint probabilities when two draws remain after
# the units at pik = 1, the high-entropy approximation otherwise

## Oracle

test_that("two draws give Sampford's joint probabilities", {
  # Brewer (1975, p. 170): at n = 2 the joint probabilities of Brewer
  # (1963) and Sampford (1967) are identical; sondage's Sampford joint is
  # exact and computed by another route
  set.seed(4)
  checked <- 0L
  for (r in 1:80) {
    N <- sample(3:80, 1)
    pik <- inclusion_prob(rgamma(N, runif(1, 0.3, 3)), 2)
    if (r %% 4 == 0) pik <- c(pik, 1, 0, 1)[sample(N + 3)]
    if (sum(pik > 0 & pik < 1) < 2) next
    s <- unequal_prob_wor(pik, method = "brewer")
    expect_no_warning(J <- joint_inclusion_prob(s))
    S <- joint_inclusion_prob(pik, method = "sampford")
    expect_equal(unname(J), unname(S), tolerance = 1e-12)
    expect_identical(unname(joint_inclusion_prob(s, sampled_only = TRUE)),
                     unname(J[s$sample, s$sample]))
    expect_identical(unname(joint_inclusion_prob(pik, method = "brewer")),
                     unname(J))
    checked <- checked + 1L
  }
  expect_gt(checked, 70L)
})

## Draws

test_that("the two-draw matrix matches Brewer's draws", {
  # A six-unit frame with one unit at 0.98, where the high-entropy
  # approximation was 710% off on the pair (5, 6) and warned; the exact
  # matrix needs no warning
  pik <- c(0.98, 0.3, 0.3, 0.2, 0.12, 0.1)
  expect_no_warning(J <- joint_inclusion_prob(pik, method = "brewer"))
  set.seed(9)
  s <- unequal_prob_wor(pik, method = "brewer", nrep = 100000)
  M <- apply(s$sample, 2, tabulate, nbins = 6)
  freq <- tcrossprod(M) / 100000
  off <- upper.tri(J)
  se <- sqrt(J[off] * (1 - J[off]) / 100000)
  expect_lt(max(abs(freq[off] - J[off]) / se), 4.5)
  # Positive Sen-Yates-Grundy weights, as at n = 2 in general
  expect_true(all((outer(pik, pik) - J)[off] > 0))
})

## Three draws or more

test_that("three draws or more keep the high-entropy approximation", {
  # Table 1 of Brewer (1975): n = 3, where the exact matrix needs every
  # sample of one unit from the other four
  pik <- 3 * c(0.08, 0.10, 0.12, 0.15, 0.22, 0.33)
  expect_no_warning(J <- joint_inclusion_prob(pik, method = "brewer"))
  expect_identical(unname(J), unname(he_jip(pik)))
  # The help's example: pair (1, 2) is 0.0333 in the paper and 0.0440 in
  # the approximation, 32% off, while the defect stays under 5% of n
  expect_lt(abs(J[1, 2] - 0.0440), 5e-5)
  expect_gt(J[1, 2] / 0.0333 - 1, 0.3)
  expect_lt(max(abs(rowSums(J) - 3 * pik)) / 3, 0.05)
  expect_identical(method_spec("brewer", "unequal_prob_wor")$joint_probabilities,
                   "approximate")
})

## The contract of method_spec()

test_that("Brewer's joint is exact exactly when the documented rule holds", {
  # ?method_spec: exact when round(sum(pik[pik > 0 & pik < 1])) == 2, units
  # at exactly 1 removed, eps playing no part. Exact is checked against
  # Sampford's joint (equal at n = 2), approximate against he_jip()
  rule <- function(pik) round(sum(pik[pik > 0 & pik < 1])) == 2
  frames <- list(
    two = c(0.3, 0.5, 0.7, 0.5),
    two_with_certain = c(1, 0.3, 0.5, 0.7, 0.5, 1),
    two_with_zero = c(0, 0.3, 0.5, 0.7, 0.5),
    # 0.96 lies within eps = 0.1 of 1 but is not removed
    two_near_one = c(0.96, 0.24, 0.4, 0.4),
    three = c(0.3, 0.5, 0.7, 0.5, 0.6, 0.4),
    # a unit at 1 leaves three draws
    three_with_certain = c(1, 0.3, 0.5, 0.7, 0.5, 0.6, 0.4),
    one = c(0.2, 0.3, 0.5)
  )
  seen <- c(exact = 0L, approximate = 0L)
  for (nm in names(frames)) {
    pik <- frames[[nm]]
    for (eps in c(1e-6, 0.1)) {
      J <- suppressWarnings(joint_inclusion_prob(pik, method = "brewer",
                                                 eps = eps))
      if (rule(pik)) {
        expect_equal(unname(J),
                     unname(joint_inclusion_prob(pik, method = "sampford")),
                     tolerance = 1e-12, label = nm)
        seen["exact"] <- seen["exact"] + 1L
      } else {
        expect_identical(unname(J), unname(he_jip(pik, eps = eps)),
                         label = nm)
        seen["approximate"] <- seen["approximate"] + 1L
      }
    }
  }
  expect_identical(unname(seen), c(8L, 6L))
  # The field states the general case
  expect_identical(method_spec("brewer")$joint_probabilities, "approximate")
})
