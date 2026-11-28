# joint_inclusion_prob() and joint_expected_hits() on a numeric vector,
# without a design object

## Helpers

catch <- function(expr) {
  tryCatch(expr, condition = function(cnd) cnd)
}

pik <- inclusion_prob(c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3), 4)
hits <- expected_hits(c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3), 6)
units <- c(7L, 2L, 9L, 4L)

## The numeric route computes what the design route does

test_that("every WOR method with joints gives the design route's matrix", {
  # The design route draws with the dispatcher; the numeric route never
  # draws. Both must give the same full matrix, and the submatrix must be
  # the full matrix's rows and columns in the order asked for.
  covered <- character(0)
  designs <- list(
    cps = unequal_prob_wor(pik, method = "cps"),
    sampford = unequal_prob_wor(pik, method = "sampford"),
    brewer = unequal_prob_wor(pik, method = "brewer"),
    systematic = unequal_prob_wor(pik, method = "systematic"),
    poisson = unequal_prob_wor(pik, method = "poisson"),
    sps = unequal_prob_wor(pik, method = "sps"),
    pareto = unequal_prob_wor(pik, method = "pareto"),
    cube = balanced_wor(pik)
  )
  for (m in names(designs)) {
    J <- suppressWarnings(joint_inclusion_prob(designs[[m]]))
    expect_identical(
      suppressWarnings(joint_inclusion_prob(pik, method = m)),
      J
    )
    Js <- suppressWarnings(joint_inclusion_prob(
      pik,
      method = m,
      sample = units
    ))
    expect_identical(unname(Js), unname(J[units, units]))
    expect_identical(colnames(Js), as.character(units))
    covered <- c(covered, m)
  }
  # Equal-probability methods, against their own dispatcher
  for (m in c("srs", "systematic", "bernoulli")) {
    d <- equal_prob_wor(10, 4, method = m)
    J <- joint_inclusion_prob(d)
    expect_equal(joint_inclusion_prob(d$pik, method = m), J, tolerance = 0)
    expect_identical(
      unname(joint_inclusion_prob(d$pik, method = m, sample = units)),
      unname(J[units, units])
    )
    covered <- c(covered, paste("ep", m))
  }
  expect_setequal(
    covered,
    c(
      "cps",
      "sampford",
      "brewer",
      "systematic",
      "poisson",
      "sps",
      "pareto",
      "cube",
      "ep srs",
      "ep systematic",
      "ep bernoulli"
    )
  )
})

test_that("every WR method gives the design route's matrix", {
  covered <- character(0)
  for (m in c("chromy", "multinomial", "systematic_mr")) {
    J <- joint_expected_hits(unequal_prob_wr(hits, method = m))
    expect_identical(joint_expected_hits(hits, method = m), J)
    Js <- joint_expected_hits(hits, method = m, sample = units)
    expect_identical(unname(Js), unname(J[units, units]))
    expect_identical(colnames(Js), as.character(units))
    covered <- c(covered, m)
  }
  d <- equal_prob_wr(10, 6)
  J <- joint_expected_hits(d)
  h <- rep(0.6, 10)
  expect_equal(joint_expected_hits(h, method = "srs"), J, tolerance = 1e-15)
  covered <- c(covered, "ep srs")
  expect_setequal(
    covered,
    c("chromy", "multinomial", "systematic_mr", "ep srs")
  )
})

test_that("the submatrix follows the order of sample, with names", {
  named <- setNames(pik, letters[1:10])
  J <- joint_inclusion_prob(named, method = "cps")
  Js <- joint_inclusion_prob(named, method = "cps", sample = units)
  expect_identical(Js, J[units, units])
  expect_identical(rownames(Js), letters[units])
  # One unit and no unit
  expect_identical(
    dim(joint_inclusion_prob(pik, method = "cps", sample = 3)),
    c(1L, 1L)
  )
  expect_identical(
    dim(joint_inclusion_prob(pik, method = "cps", sample = integer(0))),
    c(0L, 0L)
  )
  hn <- setNames(hits, letters[1:10])
  Jh <- joint_expected_hits(hn, method = "chromy", sample = units)
  expect_identical(rownames(Jh), letters[units])
})

test_that("a large frame needs sample, as the design route does", {
  set.seed(1)
  big <- inclusion_prob(rlnorm(20000), 3)
  e <- catch(joint_inclusion_prob(big, method = "brewer"))
  expect_s3_class(e, "sondage_error_dense_too_large")
  J <- joint_inclusion_prob(big, method = "brewer", sample = c(10, 5, 2))
  expect_identical(dim(J), c(3L, 3L))
})

test_that("the high-entropy defect warning reaches the numeric route", {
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
  # sps, not brewer: Brewer's method with two draws has exact joint
  # probabilities, and these frames sum to 2; sps keeps the approximation
  expect_warning(
    joint_inclusion_prob(skewed, method = "sps"),
    class = "sondage_warning_high_entropy_defect"
  )
  expect_warning(
    joint_inclusion_prob(skewed, method = "sps", sample = 2:3),
    class = "sondage_warning_high_entropy_defect"
  )
})

## Registered methods

test_that("registered methods route through their joint_fn", {
  on.exit(
    {
      for (m in grep("^jn_", registered_methods(), value = TRUE)) {
        unregister_method(m)
      }
    },
    add = TRUE
  )
  seen <- new.env()
  register_method(
    "jn_wor",
    "wor",
    sample_fn = function(pik, n, ...) seq_len(n),
    joint_fn = function(pik, sample_idx = NULL, ...) {
      seen$idx <- sample_idx
      he_jip(pik, sample_idx)
    }
  )
  J <- joint_inclusion_prob(pik, method = "jn_wor")
  expect_identical(unname(J), unname(he_jip(pik)))
  Js <- joint_inclusion_prob(pik, method = "jn_wor", sample = units)
  expect_identical(seen$idx, sort(units))
  expect_identical(unname(Js), unname(he_jip(pik)[units, units]))
  register_method(
    "jn_wr",
    "wr",
    variance_family = "wr",
    sample_fn = function(hits, n, ...) sample.int(length(hits), n, TRUE),
    joint_fn = function(hits, sample_idx = NULL, nsim = 1L, ...) {
      seen$nsim <- nsim
      n <- sum(hits)
      p <- hits / n
      J <- n * (n - 1) * outer(p, p)
      diag(J) <- n * p * (1 - p) + (n * p)^2
      if (is.null(sample_idx)) J else J[sample_idx, sample_idx]
    }
  )
  Jw <- joint_expected_hits(hits, method = "jn_wr", sample = units, nsim = 7L)
  expect_identical(seen$nsim, 7L)
  expect_equal(
    unname(Jw),
    unname(joint_expected_hits(hits, method = "multinomial")[units, units]),
    tolerance = 1e-14
  )
  register_method(
    "jn_bal",
    "balanced",
    sample_fn = function(pik, n, aux = NULL, ...) seq_len(n),
    joint_fn = function(pik, sample_idx = NULL, ...) he_jip(pik, sample_idx)
  )
  expect_identical(
    dim(joint_inclusion_prob(pik, method = "jn_bal", sample = 1:2)),
    c(2L, 2L)
  )
  # A registered method of the other family is refused
  expect_error(
    joint_expected_hits(hits, method = "jn_wor"),
    "registered as type 'wor'; use joint_inclusion_prob"
  )
  expect_error(
    joint_inclusion_prob(pik, method = "jn_wr"),
    "registered as type 'wr'; use joint_expected_hits"
  )
})

## Refusals

test_that("the numeric route refuses what it cannot compute", {
  expect_error(joint_inclusion_prob(pik), "'method' is required")
  expect_error(joint_expected_hits(hits), "'method' is required")
  expect_error(
    joint_inclusion_prob(pik, method = "chromy"),
    "not without replacement; use joint_expected_hits"
  )
  expect_error(
    joint_expected_hits(hits, method = "cps"),
    "not with replacement; use joint_inclusion_prob"
  )
  expect_s3_class(
    catch(joint_inclusion_prob(pik, method = "nope")),
    "sondage_error_unknown_method"
  )
  expect_s3_class(
    catch(joint_inclusion_prob(pik, method = "lpm2")),
    "sondage_error_no_joint"
  )
  expect_error(
    joint_inclusion_prob("a", method = "cps"),
    "or a numeric vector of inclusion probabilities"
  )
  expect_error(
    joint_expected_hits(matrix(1, 2, 2), method = "chromy"),
    "or a numeric vector of expected hits"
  )
  # Equal-probability methods read one chance
  expect_error(
    joint_inclusion_prob(pik, method = "srs"),
    "equal-probability method"
  )
  expect_error(
    joint_inclusion_prob(pik, method = "bernoulli"),
    "equal-probability method"
  )
  expect_error(
    joint_expected_hits(hits, method = "srs"),
    "equal-probability method"
  )
  # Invalid inputs carry the classes of the dispatchers
  expect_s3_class(
    catch(joint_inclusion_prob(c(0.5, 0.7), method = "cps")),
    "sondage_error_invalid_pik"
  )
  expect_s3_class(
    catch(joint_expected_hits(c(0.5, 0.7), method = "chromy")),
    "sondage_error_invalid_hits"
  )
  # A random-size method takes a non-whole sum
  expect_identical(
    dim(joint_inclusion_prob(c(0.5, 0.7), method = "poisson")),
    c(2L, 2L)
  )
  for (bad in list(
    c(1, 1),
    c(0, 2),
    c(2, NA),
    c(1.5, 2),
    11,
    "1",
    matrix(1:2)
  )) {
    expect_error(
      joint_inclusion_prob(pik, method = "cps", sample = bad),
      "'sample' must hold distinct unit indices"
    )
    expect_error(
      joint_expected_hits(hits, method = "chromy", sample = bad),
      "'sample' must hold distinct unit indices"
    )
  }
  # Arguments of the generics are still checked
  expect_error(
    joint_expected_hits(hits, method = "chromy", nsim = 0),
    "'nsim' must be a positive integer"
  )
  expect_error(joint_inclusion_prob(pik, method = "cps", foo = 1))
})

## The refusal of a method with no joint does not depend on N
##
## joint_expected_hits(x, method = "cube") built a design without the
## class "balanced", so the cube was not recognized as a method with no
## joint and, above N = 10,000, the dense-size refusal came first.

test_that("the numeric route gives one condition class at any N", {
  cls <- function(expr) {
    tryCatch(
      {
        expr
        "value"
      },
      sondage_error = function(e) class(e)[1L]
    )
  }
  seen <- character(0)
  routes <- list(
    wor = list(
      fn = joint_inclusion_prob,
      value = 0.5,
      methods = c(names(sondage:::.wor_specs), names(sondage:::.balanced_specs))
    ),
    wr = list(
      fn = joint_expected_hits,
      value = 0.5,
      methods = c(
        names(sondage:::.wr_specs),
        names(sondage:::.balanced_wr_specs)
      )
    )
  )
  for (r in names(routes)) {
    for (m in routes[[r]]$methods) {
      small <- cls(routes[[r]]$fn(rep(0.5, 100), method = m))
      large <- cls(routes[[r]]$fn(rep(0.5, 10002), method = m))
      # A method with a joint is refused for its size above 10,000 units;
      # a method without one is refused as such at both sizes
      expect_identical(
        large,
        if (small == "value") "sondage_error_dense_too_large" else small,
        label = paste(r, m)
      )
      seen <- c(seen, paste(r, m, small))
    }
  }
  expect_setequal(
    seen,
    c(
      "wor cps value",
      "wor brewer value",
      "wor systematic value",
      "wor poisson value",
      "wor sps value",
      "wor pareto value",
      "wor sampford value",
      "wor cube value",
      "wor lpm2 sondage_error_no_joint",
      "wor scps sondage_error_no_joint",
      "wr chromy value",
      "wr multinomial value",
      "wr systematic_mr value",
      "wr cube sondage_error_no_joint"
    )
  )
})
