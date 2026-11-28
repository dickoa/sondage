# The cube flight on a rank-deficient window. Columns constant in x / pik
# within groups (pik * (strata == h), or 0/1 dummies with equal pik) let a
# rounding residue pass as a pivot; the null vector then had entries near
# 1e16, both steps fell below the tolerance, and the flight retried the
# same window until its iteration limit. These seeds failed before the
# null vector was rescaled on such a stall.

stall_frame <- function() {
  set.seed(6)
  N <- 2000
  size <- rgamma(N, 2, 1)
  aux <- cbind(size * runif(N, 0.5, 1.5), runif(N))
  st <- rep(1:4, each = 500)
  pik <- inclusion_prob(size, 300)
  hits <- expected_hits(size, 300)
  list(
    pik = pik,
    hits = hits,
    st = st,
    X_wor = cbind(sapply(1:3, function(h) pik * (st == h)), aux),
    X_wr = cbind(sapply(1:3, function(h) hits * (st == h)), aux)
  )
}

test_that("the seeds that stalled now draw and stay balanced", {
  f <- stall_frame()
  for (seed in c(67, 77, 134, 167, 390)) {
    set.seed(seed)
    s <- balanced_wor(f$pik, aux = f$X_wor)
    expect_length(s$sample, 300L)
  }
  for (seed in c(260, 320, 348)) {
    set.seed(seed)
    s <- balanced_wr(f$hits, aux = f$X_wr)
    expect_identical(sum(s$hits), 300L)
  }
})

test_that("a batch on the same frame completes", {
  skip_on_cran()
  f <- stall_frame()
  set.seed(1)
  b <- balanced_wor(f$pik, aux = f$X_wor, nrep = 200)
  expect_identical(dim(b$sample), c(300L, 200L))
  set.seed(1)
  w <- balanced_wr(f$hits, aux = f$X_wr, nrep = 200)
  expect_true(all(colSums(w$hits) == 300L))
})
