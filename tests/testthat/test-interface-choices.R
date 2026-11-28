## Interface choices of the 0.16.0 review (C2 to C7)

test_that("expected_hits() refuses a fractional n", {
  # Every with-replacement sampler refuses a sum(hits) that is not whole,
  # so the result of a fractional n could not be drawn from
  expect_error(expected_hits(c(5, 10, 20, 40), 2.5), "not close to an integer",
               class = "sondage_error")
  expect_equal(sum(expected_hits(c(5, 10, 20, 40), 3)), 3)
  # inclusion_prob() keeps a fractional n, the expected size of a
  # random-size design
  expect_equal(sum(inclusion_prob(rep(1, 10), 2.6)), 2.6)
})

test_that("an abbreviation warns, and a registered name cannot make one", {
  e <- expect_warning(unequal_prob_wor(c(0.5, 0.5), method = "brew"),
                      class = "sondage_warning_partial_match")
  expect_identical(e$argument, "method")
  expect_identical(e$value, "brew")
  expect_identical(e$match, "brewer")
  # A full name gives no warning
  expect_no_warning(unequal_prob_wor(c(0.5, 0.5), method = "brewer"))
  # A name that starts a built-in name took over the calls that
  # abbreviated it, since registered names are looked up first
  for (nm in c("sys", "s", "multi", "cub")) {
    expect_error(
      register_method(nm, "wor", function(pik, n, ...) seq_len(n)),
      "start of the built-in", info = nm
    )
    expect_false(is_registered_method(nm))
  }
  on.exit(unregister_method("systematic2"))
  expect_no_error(register_method("systematic2", "wor",
                                  function(pik, n, ...) seq_len(n)))
})

test_that("he_jip() and hajek_jip() take 'sample', and 'sample_idx' too", {
  pik <- c(0.2, 0.3, 0.5, 0.4, 0.6)
  for (f in list(he_jip, hajek_jip)) {
    a <- f(pik, sample = c(4, 1))
    expect_identical(a, f(pik, sample_idx = c(4, 1)))
    expect_identical(a, f(pik, c(4, 1)))
    expect_error(f(pik, sample = 1:2, sample_idx = 1:2), "not both")
  }
  # Still a joint_fn: the dispatchers pass sample_idx
  on.exit(unregister_method("he_fn"))
  register_method("he_fn", "wor", function(pik, n, ...) seq_len(n),
                  joint_fn = he_jip)
  s <- unequal_prob_wor(pik, method = "he_fn")
  expect_identical(unname(joint_inclusion_prob(s, sampled_only = TRUE)),
                   unname(he_jip(pik, sample = s$sample)))
})

test_that("an eps the method does not use is refused", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  set.seed(1)
  exact <- list(cps = unequal_prob_wor(pik, method = "cps"),
                sampford = unequal_prob_wor(pik, method = "sampford"),
                systematic = unequal_prob_wor(pik, method = "systematic"),
                poisson = unequal_prob_wor(pik, method = "poisson"),
                srs = equal_prob_wor(4, 2))
  for (nm in names(exact)) {
    s <- exact[[nm]]
    expect_error(joint_inclusion_prob(s, eps = 0.2), "no effect",
                 info = nm)
    expect_error(sampling_cov(s, eps = 0.2), "no effect", info = nm)
    expect_no_error(joint_inclusion_prob(s))
  }
  expect_error(joint_inclusion_prob(pik, method = "cps", eps = 0.2),
               "no effect")
  expect_no_error(joint_inclusion_prob(pik, method = "cps"))
  # The high-entropy methods read it
  p6 <- c(0.2, 0.4, 0.6, 0.8, 0.5, 0.5)
  s <- unequal_prob_wor(p6, method = "sps")
  expect_no_error(suppressWarnings(sampling_cov(s, eps = 0.25)))
  expect_no_error(suppressWarnings(joint_inclusion_prob(p6, method = "pareto",
                                                        eps = 0.25)))
})

test_that("balanced_wr() arguments line up with balanced_wor()", {
  wor <- names(formals(balanced_wor))
  wr <- names(formals(balanced_wr))
  expect_identical(wr[-1], wor[-1])
  expect_error(balanced_wr(rep(0.5, 4), spread = cbind(1:4)),
               "'spread' is not supported")
  expect_error(balanced_wr(rep(0.5, 4), bounds = list()),
               "'bounds' is not supported")
  set.seed(2)
  expect_identical(balanced_wr(rep(0.5, 4), cbind(1:4), NULL, NULL, NULL,
                               "cube")$method, "cube")
})

## Arguments a joint does not read
##
## eps given to an exact method is refused, but not for Brewer, and nsim
## is accepted by every built-in with-replacement method.

test_that("eps stays accepted for Brewer whatever the draws left", {
  # The joint is exact with two draws left and does not read eps, but the
  # method does in general, and the number of draws left depends on pik:
  # one eps passed to every stratum must not fail on some of them
  for (pik in list(c(0.2, 0.4, 0.6, 0.8), c(1, 0.2, 0.4, 0.6, 0.8),
                   c(0.5, 0.5, 0.5, 0.75, 0.75))) {
    expect_no_error(joint_inclusion_prob(pik, method = "brewer", eps = 0.05))
  }
})

test_that("nsim is validated and has no effect on a built-in method", {
  # No built-in joint is simulated. A refusal was tried and withdrawn:
  # samplyr passes nsim with every method, as callers written for the
  # simulated Chromy joint do
  hits <- c(0.5, 0.75, 0.75)
  seen <- character(0)
  for (method in c("chromy", "multinomial", "systematic_mr")) {
    s <- unequal_prob_wr(hits, method = method)
    J <- joint_expected_hits(s)
    expect_identical(joint_expected_hits(s, nsim = 100L), J)
    expect_identical(joint_expected_hits(hits, method = method, nsim = 100L),
                     joint_expected_hits(hits, method = method))
    expect_identical(sampling_cov(s, nsim = 100L), sampling_cov(s))
    expect_error(joint_expected_hits(s, nsim = 0), "positive integer")
    seen <- c(seen, method)
  }
  expect_setequal(seen, c("chromy", "multinomial", "systematic_mr"))
})
