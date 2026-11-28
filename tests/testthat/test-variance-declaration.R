# What a method declares about its variance: the class of the design
# (variance_family), how its joint quantities are computed
# (joint_probabilities), and whether a pair can have a zero joint
# quantity (joint_zeros)

## Helpers

off_diag <- function(J) J[upper.tri(J)]

# Indicator matrix (N x R) of the units in each replicate
inclusion_matrix <- function(sample, N) {
  draws <- if (is.list(sample)) sample else split(sample, col(sample))
  I <- matrix(0, N, length(draws))
  for (r in seq_along(draws)) {
    I[draws[[r]], r] <- 1
  }
  I
}

# Every joint quantity against draw frequencies: within five Monte Carlo
# standard errors, and exactly 0 where the frequency is 0 for a joint of 0
expect_joint_matches_draws <- function(J, Y, label, extra_se = 0) {
  R <- ncol(Y)
  moment <- tcrossprod(Y) / R
  second <- tcrossprod(Y^2) / R
  se <- sqrt(pmax(second - moment^2, 0) / R)
  gap <- abs(moment - unclass(J))
  expect_true(all(gap <= 5 * sqrt(se^2 + extra_se^2) + 1e-12), info = label)
  expect_true(all(moment[unclass(J) == 0] == 0), info = label)
}

## Built-in declarations

test_that("every built-in declares its design class and joint quantities", {
  rows <- list(
    c("equal_prob_wor", "srs", "srs", "exact", "none"),
    c("equal_prob_wor", "systematic", "systematic", "exact", "possible"),
    c("equal_prob_wor", "bernoulli", "poisson", "exact", "none"),
    c("equal_prob_wr", "srs", "wr", "exact", "none"),
    c("unequal_prob_wor", "cps", "pps_brewer", "exact", "none"),
    c("unequal_prob_wor", "sampford", "pps_brewer", "exact", "none"),
    c("unequal_prob_wor", "brewer", "pps_brewer", "approximate", "none"),
    c("unequal_prob_wor", "systematic", "systematic", "exact", "possible"),
    c("unequal_prob_wor", "poisson", "poisson", "exact", "none"),
    c("unequal_prob_wor", "sps", "pps_brewer", "approximate", "none"),
    c("unequal_prob_wor", "pareto", "pps_brewer", "approximate", "none"),
    # Chromy moved from simulated and unknown when its joint expected hits
    # became exact (closed form of the randomized procedure)
    c("unequal_prob_wr", "chromy", "pmr", "exact", "none"),
    c("unequal_prob_wr", "multinomial", "wr", "exact", "none"),
    c("unequal_prob_wr", "systematic_mr", "pmr", "exact", "possible"),
    c("balanced_wor", "cube", "balanced", "approximate", "unknown"),
    c("balanced_wor", "lpm2", "spatial", "none", "unknown"),
    c("balanced_wor", "scps", "spatial", "none", "unknown"),
    # With replacement: balanced design class, no joints in this version
    c("balanced_wr", "cube", "balanced", "none", "unknown")
  )
  expected <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
  names(expected) <- c(
    "dispatcher",
    "method",
    "variance_family",
    "joint_probabilities",
    "joint_zeros"
  )
  # The table covers every built-in, so a new one without a row fails
  builtins <- unlist(lapply(
    names(sondage:::.dispatcher_specs),
    function(d) paste(d, names(sondage:::.dispatcher_specs[[d]]))
  ))
  expect_setequal(paste(expected$dispatcher, expected$method), builtins)
  reported <- do.call(
    rbind,
    lapply(seq_len(nrow(expected)), function(i) {
      spec <- method_spec(expected$method[[i]], expected$dispatcher[[i]])
      data.frame(
        dispatcher = spec$dispatcher,
        method = expected$method[[i]],
        variance_family = spec$variance_family,
        joint_probabilities = spec$joint_probabilities,
        joint_zeros = spec$joint_zeros,
        stringsAsFactors = FALSE
      )
    })
  )
  expect_identical(reported, expected)
})

test_that("a method without joint quantities refuses them", {
  # "none" must match the joint generics, not only the label
  set.seed(1)
  pik <- rep(0.25, 16)
  xy <- as.matrix(expand.grid(1:4, 1:4))
  for (m in c("lpm2", "scps")) {
    s <- balanced_wor(pik, spread = xy, method = m)
    expect_error(joint_inclusion_prob(s), class = "sondage_error_no_joint")
  }
})

## Registration rules

# Written from the rules of the declaration, not from register_method():
# whether a registration with these settings is accepted
accepts <- function(type, family, fixed, aux, spread) {
  if (type == "wr" && !fixed) {
    return(FALSE)
  }
  if (is.null(family)) {
    return(TRUE)
  }
  by_type <- list(
    wor = c("srs", "pps_brewer", "poisson", "systematic", "unsupported"),
    wr = c("wr", "pmr", "unsupported"),
    balanced = c("pps_brewer", "balanced", "spatial", "unsupported")
  )
  if (!(family %in% by_type[[type]])) {
    return(FALSE)
  }
  if (family %in% c("srs", "pps_brewer", "systematic", "balanced") && !fixed) {
    return(FALSE)
  }
  if (family == "poisson" && fixed) {
    return(FALSE)
  }
  # Defaults for type "balanced": supports_aux TRUE, supports_spread FALSE
  aux <- if (is.null(aux)) TRUE else aux
  spread <- if (is.null(spread)) FALSE else spread
  if (family == "balanced" && !aux) {
    return(FALSE)
  }
  if (family == "spatial" && !spread) {
    return(FALSE)
  }
  TRUE
}

test_that("each type admits only the families that can describe it", {
  families <- c(list(NULL), as.list(sondage:::.variance_families))
  flags <- list(NULL, TRUE, FALSE)
  cases <- list()
  for (type in c("wor", "wr", "balanced")) {
    for (family in families) {
      for (fixed in c(TRUE, FALSE)) {
        aux_set <- if (type == "balanced") flags else list(NULL)
        for (aux in aux_set) {
          for (spread in aux_set) {
            cases[[length(cases) + 1L]] <- list(
              type = type,
              family = family,
              fixed = fixed,
              aux = aux,
              spread = spread
            )
          }
        }
      }
    }
  }
  # 10 family values; wor and wr try 2 sizes, balanced 2 sizes x 9 flags
  expect_length(cases, 220L)
  accepted <- 0L
  for (cs in cases) {
    label <- paste(
      cs$type,
      format(cs$family),
      cs$fixed,
      format(cs$aux),
      format(cs$spread)
    )
    expected <- accepts(cs$type, cs$family, cs$fixed, cs$aux, cs$spread)
    args <- list(
      "vd_case",
      type = cs$type,
      sample_fn = function(...) 1L,
      fixed_size = cs$fixed,
      variance_family = cs$family,
      supports_aux = cs$aux,
      supports_spread = cs$spread
    )
    res <- tryCatch(do.call(register_method, args), error = function(e) e)
    if (expected) {
      expect_null(res, label = label)
      expect_identical(
        method_spec("vd_case")$variance_family,
        cs$family,
        label = label
      )
      unregister_method("vd_case")
      accepted <- accepted + 1L
    } else {
      expect_s3_class(res, "sondage_error")
      expect_false(is_registered_method("vd_case"), label = label)
    }
  }
  # wor 5 + 3, wr 4, balanced 36 fixed + 21 random size
  expect_identical(accepted, 69L)
})

test_that("joint_probabilities follows joint_fn", {
  sample_fn <- function(...) 1L
  joint_fn <- function(pik, sample_idx = NULL, ...) diag(length(pik))
  on.exit(
    for (m in grep("^vd_", registered_methods(), value = TRUE)) {
      unregister_method(m)
    },
    add = TRUE
  )

  # Without joint_fn, only "none", which is also the default
  register_method("vd_a", "wor", sample_fn)
  expect_identical(method_spec("vd_a")$joint_probabilities, "none")
  register_method("vd_b", "wor", sample_fn, joint_probabilities = "none")
  expect_identical(method_spec("vd_b")$joint_probabilities, "none")
  for (v in c("exact", "approximate", "simulated")) {
    expect_error(
      register_method("vd_c", "wor", sample_fn, joint_probabilities = v),
      sprintf("joint_probabilities \"%s\" requires a 'joint_fn'", v),
      fixed = TRUE
    )
  }
  # With joint_fn, NULL stays undeclared and "none" contradicts it
  register_method("vd_d", "wor", sample_fn, joint_fn = joint_fn)
  spec <- method_spec("vd_d")
  expect_true("joint_probabilities" %in% names(spec))
  expect_null(spec$joint_probabilities)
  for (v in c("exact", "approximate", "simulated")) {
    nm <- paste0("vd_", v)
    register_method(
      nm,
      "wor",
      sample_fn,
      joint_fn = joint_fn,
      joint_probabilities = v
    )
    expect_identical(method_spec(nm)$joint_probabilities, v)
  }
  expect_error(
    register_method(
      "vd_e",
      "wor",
      sample_fn,
      joint_fn = joint_fn,
      joint_probabilities = "none"
    ),
    "declares no joint quantities"
  )
  # Declarations are exact strings, without partial matching
  for (bad in list("exa", "maybe", 1, NA_character_, c("exact", "none"))) {
    expect_error(
      register_method(
        "vd_f",
        "wor",
        sample_fn,
        joint_fn = joint_fn,
        joint_probabilities = bad
      ),
      "'joint_probabilities' must be NULL or one of"
    )
  }
  expect_false(is_registered_method("vd_c"))
  expect_false(is_registered_method("vd_e"))
  expect_false(is_registered_method("vd_f"))
})

test_that("joint_zeros defaults to unknown and round trips", {
  sample_fn <- function(...) 1L
  on.exit(
    for (m in grep("^vd_", registered_methods(), value = TRUE)) {
      unregister_method(m)
    },
    add = TRUE
  )
  register_method("vd_z0", "wr", sample_fn)
  expect_identical(method_spec("vd_z0")$joint_zeros, "unknown")
  for (v in c("none", "possible", "unknown")) {
    nm <- paste0("vd_z_", v)
    register_method(nm, "wr", sample_fn, joint_zeros = v)
    expect_identical(method_spec(nm)$joint_zeros, v)
  }
  for (bad in list("poss", TRUE, NA_character_, c("none", "possible"))) {
    expect_error(
      register_method("vd_z1", "wr", sample_fn, joint_zeros = bad),
      "'joint_zeros' must be NULL or one of"
    )
  }
  expect_false(is_registered_method("vd_z1"))
})

test_that("the new arguments come after the existing ones", {
  # Positional calls written for earlier versions keep their meaning
  args <- names(formals(register_method))
  expect_identical(
    args[seq_len(length(args) - 2L)],
    c(
      "name",
      "type",
      "sample_fn",
      "joint_fn",
      "fixed_size",
      "variance_family",
      "supports_prn",
      "supports_aux",
      "supports_strata",
      "supports_spread",
      "probabilities"
    )
  )
  expect_identical(
    utils::tail(args, 2L),
    c("joint_probabilities", "joint_zeros")
  )
})

## Zero joint quantities

declared <- function(field, value) {
  out <- list()
  for (d in names(sondage:::.dispatcher_specs)) {
    for (m in names(sondage:::.dispatcher_specs[[d]])) {
      if (identical(method_spec(m, d)[[field]], value)) {
        out[[length(out) + 1L]] <- c(d, m)
      }
    }
  }
  vapply(out, paste, character(1), collapse = " ")
}

# One draw of the method on a frame, with expected hits or pik `p`
draw_once <- function(key, p) {
  d <- strsplit(key, " ")[[1L]]
  N <- length(p)
  n <- round(sum(p))
  switch(
    d[[1L]],
    equal_prob_wor = equal_prob_wor(N, n, method = d[[2L]]),
    equal_prob_wr = equal_prob_wr(N, n),
    unequal_prob_wor = unequal_prob_wor(p, method = d[[2L]]),
    unequal_prob_wr = unequal_prob_wr(p, method = d[[2L]])
  )
}

joint_of <- function(s) {
  if (inherits(s, "wr")) joint_expected_hits(s) else joint_inclusion_prob(s)
}

test_that("methods declaring no zeros have none beyond the forced ones", {
  none <- declared("joint_zeros", "none")
  expect_setequal(
    none,
    c(
      "equal_prob_wor srs",
      "equal_prob_wor bernoulli",
      "equal_prob_wr srs",
      "unequal_prob_wor cps",
      "unequal_prob_wor sampford",
      "unequal_prob_wor brewer",
      "unequal_prob_wor poisson",
      "unequal_prob_wor sps",
      "unequal_prob_wor pareto",
      "unequal_prob_wr multinomial",
      "unequal_prob_wr chromy"
    )
  )
  set.seed(20261126)
  checked <- setNames(integer(length(none)), none)
  for (r in 1:150) {
    N <- sample(4:12, 1)
    n <- sample(2:(N - 1), 1)
    pik <- inclusion_prob(rexp(N), n = n)
    random <- pik < 1
    # At least two places left for the units below certainty
    if (n - sum(!random) < 2L || sum(random) < 3L) {
      next
    }
    for (key in none) {
      p <- if (startsWith(key, "equal_prob")) rep(n / N, N) else pik
      keep <- if (startsWith(key, "equal_prob")) rep(TRUE, N) else random
      s <- tryCatch(draw_once(key, p), error = function(e) NULL)
      if (is.null(s)) {
        next
      }
      J <- suppressWarnings(joint_of(s))[keep, keep]
      expect_true(all(off_diag(J) > 0), info = key)
      checked[[key]] <- checked[[key]] + 1L
    }
  }
  # Every method was checked on many frames, not skipped
  expect_true(all(checked >= 50L), info = paste(names(checked)[checked < 50]))
})

test_that("zeros forced by the sample size are present in every design", {
  # So the size qualifier of joint_zeros is needed
  pik1 <- inclusion_prob(1:5, n = 1)
  for (m in c("cps", "brewer", "sps", "pareto")) {
    J <- suppressWarnings(joint_inclusion_prob(unequal_prob_wor(
      pik1,
      method = m
    )))
    expect_true(all(off_diag(J) == 0), info = m)
  }
  expect_true(all(off_diag(joint_inclusion_prob(equal_prob_wor(5, 1))) == 0))
  # One place left after two certainty units: units 3 to 5 exclude each other
  pik <- c(1, 1, 0.5, 0.25, 0.25)
  for (m in c("cps", "brewer")) {
    J <- suppressWarnings(joint_inclusion_prob(unequal_prob_wor(
      pik,
      method = m
    )))
    expect_true(all(off_diag(J[3:5, 3:5]) == 0), info = m)
  }
})

test_that("high-entropy designs co-select every pair of a skewed frame", {
  # The no-zero declaration of Brewer, SPS, Pareto and Sampford is about
  # the design, so it is checked on draws, not on the approximation
  pik <- inclusion_prob(c(0.2, 1, 3, 6, 9, 14), n = 2)
  N <- length(pik)
  set.seed(7)
  for (m in c("brewer", "sps", "pareto", "sampford")) {
    S <- unequal_prob_wor(pik, method = m, nrep = 2e5)$sample
    lo <- pmin(S[1, ], S[2, ])
    hi <- pmax(S[1, ], S[2, ])
    counts <- tabulate((lo - 1L) * N + hi, nbins = N * N)
    pairs <- outer(seq_len(N), seq_len(N), function(i, j) (i - 1L) * N + j)
    expect_true(all(counts[pairs[upper.tri(pairs)]] > 0), info = m)
  }
})

test_that("methods declaring possible zeros have one on a constructed frame", {
  possible <- declared("joint_zeros", "possible")
  expect_setequal(
    possible,
    c(
      "equal_prob_wor systematic",
      "unequal_prob_wor systematic",
      "unequal_prob_wr systematic_mr"
    )
  )
  # Four units of 0.5 and two places: no zero is forced by the size
  J <- joint_inclusion_prob(equal_prob_wor(4, 2, method = "systematic"))
  expect_identical(J[1, 2], 0)
  J <- joint_inclusion_prob(unequal_prob_wor(
    rep(0.5, 4),
    method = "systematic"
  ))
  expect_identical(J[1, 2], 0)
  J <- joint_expected_hits(unequal_prob_wr(
    rep(0.5, 4),
    method = "systematic_mr"
  ))
  expect_identical(J[1, 2], 0)
})

## Exact joint quantities against draws

test_that("joint quantities declared exact match draw frequencies", {
  skip_on_cran()
  exact <- declared("joint_probabilities", "exact")
  expect_setequal(
    exact,
    c(
      "equal_prob_wor srs",
      "equal_prob_wor systematic",
      "equal_prob_wor bernoulli",
      "equal_prob_wr srs",
      "unequal_prob_wor cps",
      "unequal_prob_wor sampford",
      "unequal_prob_wor systematic",
      "unequal_prob_wor poisson",
      "unequal_prob_wr multinomial",
      "unequal_prob_wr systematic_mr",
      "unequal_prob_wr chromy"
    )
  )
  # The draws do not go through the joint code, so they are an
  # independent oracle for it
  R <- 40000L
  set.seed(11)
  pik <- c(0.15, 0.35, 0.5, 0.6, 0.8, 0.6)
  hits <- c(0.4, 1.3, 0.7, 2.1, 0.5)
  for (key in exact) {
    d <- strsplit(key, " ")[[1L]]
    s <- switch(
      d[[1L]],
      equal_prob_wor = equal_prob_wor(7, 3, method = d[[2L]], nrep = R),
      equal_prob_wr = equal_prob_wr(5, 3, nrep = R),
      unequal_prob_wor = unequal_prob_wor(pik, method = d[[2L]], nrep = R),
      unequal_prob_wr = unequal_prob_wr(hits, method = d[[2L]], nrep = R)
    )
    J <- joint_of(s)
    Y <- if (inherits(s, "wr")) s$hits else inclusion_matrix(s$sample, s$N)
    expect_joint_matches_draws(J, Y, key)
  }
})

test_that("no built-in method declares simulated joint quantities", {
  # Chromy was the only one, until its joint expected hits became exact
  expect_length(declared("joint_probabilities", "simulated"), 0L)
})
