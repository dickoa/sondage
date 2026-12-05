## Interface choices of the 0.17.0 review (C2 to C7)

test_that("expected_hits() refuses a fractional n", {
  # Every with-replacement sampler refuses a sum(hits) that is not whole,
  # so the result of a fractional n could not be drawn from
  expect_error(
    expected_hits(c(5, 10, 20, 40), 2.5),
    "not close to an integer",
    class = "sondage_error"
  )
  expect_equal(sum(expected_hits(c(5, 10, 20, 40), 3)), 3)
  # inclusion_prob() keeps a fractional n, the expected size of a
  # random-size design
  expect_equal(sum(inclusion_prob(rep(1, 10), 2.6)), 2.6)
})

test_that("an abbreviation warns, and a registered name cannot make one", {
  e <- expect_warning(
    unequal_prob_wor(c(0.5, 0.5), method = "brew"),
    class = "sondage_warning_partial_match"
  )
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
      "start of the built-in",
      info = nm
    )
    expect_false(is_registered_method(nm))
  }
  on.exit(unregister_method("systematic2"))
  expect_no_error(register_method("systematic2", "wor", function(pik, n, ...) {
    seq_len(n)
  }))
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
  register_method(
    "he_fn",
    "wor",
    function(pik, n, ...) seq_len(n),
    joint_fn = he_jip
  )
  s <- unequal_prob_wor(pik, method = "he_fn")
  expect_identical(
    unname(joint_inclusion_prob(s, sampled_only = TRUE)),
    unname(he_jip(pik, sample = s$sample))
  )
})

test_that("an eps the method does not use is refused", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  set.seed(1)
  exact <- list(
    cps = unequal_prob_wor(pik, method = "cps"),
    sampford = unequal_prob_wor(pik, method = "sampford"),
    systematic = unequal_prob_wor(pik, method = "systematic"),
    poisson = unequal_prob_wor(pik, method = "poisson"),
    srs = equal_prob_wor(4, 2)
  )
  for (nm in names(exact)) {
    s <- exact[[nm]]
    expect_error(joint_inclusion_prob(s, eps = 0.2), "no effect", info = nm)
    expect_error(sampling_cov(s, eps = 0.2), "no effect", info = nm)
    expect_no_error(joint_inclusion_prob(s))
  }
  expect_error(
    joint_inclusion_prob(pik, method = "cps", eps = 0.2),
    "no effect"
  )
  expect_no_error(joint_inclusion_prob(pik, method = "cps"))
  # The high-entropy methods read it
  p6 <- c(0.2, 0.4, 0.6, 0.8, 0.5, 0.5)
  s <- unequal_prob_wor(p6, method = "sps")
  expect_no_error(suppressWarnings(sampling_cov(s, eps = 0.25)))
  expect_no_error(suppressWarnings(joint_inclusion_prob(
    p6,
    method = "pareto",
    eps = 0.25
  )))
})

test_that("balanced_wr() arguments line up with balanced_wor()", {
  wor <- names(formals(balanced_wor))
  wr <- names(formals(balanced_wr))
  expect_identical(wr[-1], wor[-1])
  expect_error(
    balanced_wr(rep(0.5, 4), spread = cbind(1:4)),
    "'spread' is not supported"
  )
  expect_error(
    balanced_wr(rep(0.5, 4), bounds = list()),
    "'bounds' is not supported"
  )
  set.seed(2)
  expect_identical(
    balanced_wr(rep(0.5, 4), cbind(1:4), NULL, NULL, NULL, "cube")$method,
    "cube"
  )
})

## An argument a method does not read is refused
##
## eps given to an exact method is refused. nsim was accepted by every
## built-in with-replacement method, none of which simulates.

test_that("eps stays accepted for Brewer whatever the draws left", {
  # The joint is exact with two draws left and does not read eps, but the
  # method does in general, and the number of draws left depends on pik:
  # one eps passed to every stratum must not fail on some of them
  for (pik in list(
    c(0.2, 0.4, 0.6, 0.8),
    c(1, 0.2, 0.4, 0.6, 0.8),
    c(0.5, 0.5, 0.5, 0.75, 0.75)
  )) {
    expect_no_error(joint_inclusion_prob(pik, method = "brewer", eps = 0.05))
  }
})

test_that("nsim is refused where no joint_fn reads it", {
  hits <- c(0.5, 0.75, 0.75)
  seen <- character(0)
  for (method in c("chromy", "multinomial", "systematic_mr")) {
    s <- unequal_prob_wr(hits, method = method)
    expect_error(
      joint_expected_hits(s, nsim = 100L),
      "'nsim' has no effect",
      class = "sondage_error"
    )
    expect_error(
      joint_expected_hits(s, sampled_only = TRUE, nsim = 100L),
      "'nsim' has no effect"
    )
    expect_error(
      joint_expected_hits(hits, method = method, nsim = 100L),
      "'nsim' has no effect"
    )
    expect_error(sampling_cov(s, nsim = 100L), "'nsim' has no effect")
    # NULL is a value given, not the default
    expect_error(joint_expected_hits(s, nsim = NULL), "'nsim'")
    expect_error(
      joint_expected_hits(hits, method = method, nsim = NULL),
      "'nsim'"
    )
    expect_error(sampling_cov(s, nsim = NULL), "'nsim'")
    expect_no_error(joint_expected_hits(s))
    # An invalid nsim is reported as such first
    expect_error(joint_expected_hits(s, nsim = 0), "positive integer")
    seen <- c(seen, method)
  }
  s <- equal_prob_wr(5, 2)
  expect_error(joint_expected_hits(s, nsim = 100L), "'nsim' has no effect")
  expect_setequal(seen, c("chromy", "multinomial", "systematic_mr"))

  # A registered joint_fn receives nsim when it declares it, and the
  # argument is refused when it does not
  got <- new.env()
  # The multinomial moments, which pass the checks on a registered joint
  moments <- function(hits, sample_idx) {
    n <- sum(hits)
    p <- hits / n
    J <- n * (n - 1) * outer(p, p)
    diag(J) <- n * p * (1 - p) + (n * p)^2
    if (is.null(sample_idx)) J else J[sample_idx, sample_idx, drop = FALSE]
  }
  jf <- function(hits, sample_idx = NULL, nsim = 10000L) {
    got$nsim <- nsim
    moments(hits, sample_idx)
  }
  register_method(
    "ic_wr_nsim",
    "wr",
    sample_fn = function(hits, n, ...) 1L,
    joint_fn = jf
  )
  on.exit(unregister_method("ic_wr_nsim"), add = TRUE)
  joint_expected_hits(hits, method = "ic_wr_nsim", nsim = 12L)
  expect_identical(got$nsim, 12L)
  register_method(
    "ic_wr_plain",
    "wr",
    sample_fn = function(hits, n, ...) 1L,
    joint_fn = function(hits, sample_idx = NULL) {
      moments(hits, sample_idx)
    }
  )
  on.exit(unregister_method("ic_wr_plain"), add = TRUE)
  expect_error(
    joint_expected_hits(hits, method = "ic_wr_plain", nsim = 12L),
    "whose joint_fn takes no 'nsim'"
  )
  expect_no_error(joint_expected_hits(hits, method = "ic_wr_plain"))
})
