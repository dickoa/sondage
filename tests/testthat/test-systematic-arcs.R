# Systematic WOR joints come from the arcs of the draw: pik scaled to sum
# to the whole number of draws, the last arc pinned at that number

test_that("a pair the draw never selects together has joint 0", {
  # sum(pik) = 1 + 5e-11: the draw always takes one unit, while raw
  # cumulative sums gave units 1 and 3 a joint probability of 5e-11
  pk <- c(0.2, 0.3, 0.5 + 5e-11)
  J <- joint_inclusion_prob(unequal_prob_wor(pk, method = "systematic"))
  expect_identical(J[1, 3], 0)
  expect_identical(J[1, 2], 0)
  set.seed(1)
  S <- unequal_prob_wor(pk, method = "systematic", nrep = 2000)$sample
  expect_identical(length(S), 2000L)
})

test_that("abutting first and last arcs give an exact zero", {
  # The last arc ends at exactly n, which is 0 on the circle, so the
  # first and last units of a walk where they abut never occur together;
  # a running sum that missed n by an ulp left 1e-15 there
  checked <- 0L
  set.seed(7)
  for (r in 1:60) {
    N <- sample(5:40, 1)
    n <- sample(1:(N - 1), 1)
    pik <- inclusion_prob(rgamma(N, 2), n)
    if (any(pik >= 1)) {
      next
    }
    J <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))
    # Units 1 and N abut across 0 whenever unit 1's arc starts at 0
    if (pik[1] + pik[N] <= 1) {
      expect_identical(J[1, N], 0)
      checked <- checked + 1L
    }
  }
  expect_gt(checked, 20L)
})

test_that("joints match the draw frequencies and the sampled-only route", {
  set.seed(11)
  pik <- inclusion_prob(rgamma(9, 1), 3)
  s <- unequal_prob_wor(pik, method = "systematic", nrep = 40000)
  M <- apply(s$sample, 2, tabulate, nbins = 9)
  freq <- tcrossprod(M) / 40000
  J <- joint_inclusion_prob(unequal_prob_wor(pik, method = "systematic"))
  se <- sqrt(J * (1 - J) / 40000)
  off <- row(J) != col(J)
  expect_lt(max(abs(freq[off] - J[off]) / pmax(se[off], 1e-12)), 4.5)
  # A pair with joint 0 is never drawn together
  expect_true(all(freq[J == 0] == 0))
  one <- unequal_prob_wor(pik, method = "systematic")
  expect_identical(
    unname(joint_inclusion_prob(one, sampled_only = TRUE)),
    unname(J[one$sample, one$sample])
  )
})
