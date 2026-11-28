# A cube design of random size has no joint probabilities: the
# high-entropy matrix assumes a fixed size

## Frames

# Strata with takes 0.5 and 1.5: the landing draws each take, so the size
# is random
pik_rs <- rep(0.5, 4)
strata_rs <- c(1, 2, 2, 2)

## Refusal

test_that("joint probabilities of a random-size cube design are refused", {
  set.seed(1)
  s <- suppressWarnings(balanced_wor(pik_rs, strata = strata_rs))
  expect_false(s$fixed_size)
  for (f in list(
    function() joint_inclusion_prob(s),
    function() joint_inclusion_prob(s, sampled_only = TRUE),
    function() sampling_cov(s),
    function() sampling_cov(s, weighted = TRUE)
  )) {
    e <- tryCatch(f(), error = function(e) e)
    expect_s3_class(e, "sondage_error_no_joint")
    expect_identical(e$method, "cube")
    expect_identical(e$quantity, "joint_inclusion_prob")
    expect_match(conditionMessage(e), "random size")
  }
  b <- suppressWarnings(balanced_wor(pik_rs, strata = strata_rs, nrep = 3))
  expect_error(joint_inclusion_prob(b), class = "sondage_error_no_joint")
})

test_that("the design refused does have a random size", {
  # Before the refusal, sampling_cov() summed to 0, the fixed-size
  # identity, while the size varies
  set.seed(2)
  b <- suppressWarnings(balanced_wor(pik_rs, strata = strata_rs, nrep = 4000))
  sizes <- lengths(b$sample)
  expect_gt(var(sizes), 0.4)
  expect_lt(abs(mean(sizes) - 2), 4.5 * sd(sizes) / sqrt(4000))
})

test_that("fixed-size cube designs keep their approximation", {
  set.seed(3)
  s <- balanced_wor(rep(0.5, 8), strata = rep(1:2, each = 4))
  expect_true(s$fixed_size)
  J <- joint_inclusion_prob(s)
  expect_identical(dim(J), c(8L, 8L))
  u <- balanced_wor(rep(0.5, 8), aux = cbind(1:8))
  expect_identical(joint_inclusion_prob(u), joint_inclusion_prob(s))
})

test_that("the refusal comes before the dense-size guard", {
  # N above the dense limit: the quantity is unavailable at any size, so
  # the error names that, not the size
  N <- 10002
  pik <- rep(0.5, N)
  st <- c(1L, rep(2L, N - 1))
  set.seed(4)
  s <- suppressWarnings(balanced_wor(pik, strata = st))
  expect_false(s$fixed_size)
  expect_error(joint_inclusion_prob(s), class = "sondage_error_no_joint")
})

## Designs without joints, on frames above the dense limit

test_that("a design with no joint quantity says so at any N", {
  # The dense-size error suggested a smaller query, though the quantity
  # does not exist at any size
  set.seed(5)
  pik <- c(rep(0.01, 10000), 1)
  lp <- balanced_wor(pik, spread = cbind(runif(length(pik))), method = "lpm2")
  e <- tryCatch(joint_inclusion_prob(lp), error = function(e) e)
  expect_s3_class(e, "sondage_error_no_joint")
  expect_identical(e$method, "lpm2")
  wr <- balanced_wr(c(rep(0.5, 10000), 1))
  e <- tryCatch(joint_expected_hits(wr), error = function(e) e)
  expect_s3_class(e, "sondage_error_no_joint")
  expect_identical(e$quantity, "joint_expected_hits")
  expect_error(sampling_cov(wr), class = "sondage_error_no_joint")
  register_method("rs_no_joint", "wor",
                  sample_fn = function(pik, n, ...) seq_len(n))
  on.exit(unregister_method("rs_no_joint"), add = TRUE)
  rg <- unequal_prob_wor(c(rep(0.5, 10000), 1, 0), method = "rs_no_joint")
  expect_error(joint_inclusion_prob(rg), class = "sondage_error_no_joint")
  # A design with joints still gets the size error
  big <- unequal_prob_wor(rep(0.01, 10100), method = "brewer")
  expect_error(joint_inclusion_prob(big),
               class = "sondage_error_dense_too_large")
})
