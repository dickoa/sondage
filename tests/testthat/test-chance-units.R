# A registered sample never holds a unit of zero chance, and a WOR or
# balanced sample holds every unit with pik exactly 1: refused for an
# "exact" method, warned for the other tiers

## Helpers

catch <- function(expr) {
  tryCatch(expr, condition = function(cnd) cnd)
}

# Fixed samplers: the returned indices are the whole behavior under test
returns <- function(idx) {
  force(idx)
  function(pik, n, ...) idx
}

reg <- function(name, type, sample_fn, ...) {
  register_method(name, type = type, sample_fn = sample_fn, ...)
}

draw_with <- function(type, chance, name, ...) {
  switch(
    type,
    wor = unequal_prob_wor(chance, method = name, ...),
    wr = unequal_prob_wr(chance, method = name, ...),
    balanced = balanced_wor(chance, method = name, ...)
  )
}

## A unit of zero chance is refused for every type

test_that("a selected zero-chance unit is refused, naming the units", {
  # Units 2 and 5 are at 0, unit 1 at 1, n = 3
  pik <- c(1, 0, 0.5, 0.5, 0, 0.5, 0.5)
  hits <- c(1, 0, 0.5, 0.5, 0, 0.5, 0.5)
  seen <- character(0)
  for (type in c("wor", "wr", "balanced")) {
    for (prob in c("exact", "approximate", "unknown")) {
      name <- paste0("cu_zero_", type, "_", prob)
      args <- list(name, type, returns(c(1, 5, 2)), probabilities = prob)
      if (type == "wr") {
        args$variance_family <- "wr"
      }
      do.call(reg, args)
      e <- catch(draw_with(type, if (type == "wr") hits else pik, name))
      expect_s3_class(e, c("sondage_error_invalid_sample", "sondage_error"))
      expect_identical(e$method, name)
      expect_identical(e$units, c(2L, 5L))
      label <- if (type == "wr") {
        "zero expected hits"
      } else {
        "zero inclusion probability"
      }
      expect_match(
        conditionMessage(e),
        sprintf("2 units with %s (units 2, 5)", label),
        fixed = TRUE
      )
      seen <- c(seen, name)
    }
  }
  expect_length(seen, 9L)
})

test_that("a WR unit of zero hits drawn twice is named once", {
  reg("cu_zero_wr_rep", "wr", returns(c(2, 2, 1)), variance_family = "wr")
  e <- catch(unequal_prob_wr(c(1, 0, 1, 1), method = "cu_zero_wr_rep"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$units, 2L)
  expect_match(
    conditionMessage(e),
    "1 unit with zero expected hits (unit 2)",
    fixed = TRUE
  )
})

test_that("a random-size method is refused for a zero-chance unit too", {
  reg("cu_zero_rand", "wor", returns(c(1, 2)), fixed_size = FALSE)
  e <- catch(unequal_prob_wor(c(1, 0, 0.5, 0.5), method = "cu_zero_rand"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$units, 2L)
})

## A missed certainty unit

test_that("an exact method that misses a certainty unit is refused", {
  pik <- c(1, 0.5, 0.5, 1, 0.5, 0.5)
  for (type in c("wor", "balanced")) {
    name <- paste0("cu_cert_exact_", type)
    reg(name, type, returns(c(2, 3, 5, 6)), probabilities = "exact")
    e <- catch(draw_with(type, pik, name))
    expect_s3_class(e, "sondage_error_invalid_sample")
    expect_identical(e$method, name)
    expect_identical(e$units, c(1L, 4L))
    expect_match(
      conditionMessage(e),
      "without 2 units whose inclusion probability is 1 (units 1, 4)",
      fixed = TRUE
    )
  }
  # Random size: an exact method still selects every unit at 1
  reg(
    "cu_cert_exact_rand",
    "wor",
    returns(2L),
    fixed_size = FALSE,
    probabilities = "exact"
  )
  e <- catch(unequal_prob_wor(c(1, 0.5, 0.5), method = "cu_cert_exact_rand"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$units, 1L)
})

test_that("an approximate method warns once and returns the sample", {
  pik <- c(1, 0.5, 0.5, 1, 0.5, 0.5)
  for (type in c("wor", "balanced")) {
    for (prob in "approximate") {
      name <- paste0("cu_cert_", prob, "_", type)
      reg(name, type, returns(c(1, 2, 3, 5)), probabilities = prob)
      expect_warning(
        s <- draw_with(type, pik, name),
        class = "sondage_warning_certainty_missed"
      )
      expect_identical(s$sample, c(1L, 2L, 3L, 5L))
      w <- catch(draw_with(type, pik, name))
      expect_identical(w$method, name)
      expect_identical(w$units, 4L)
      expect_identical(w$replicates, 1L)
      expect_identical(w$nrep, 1L)
      expect_match(
        conditionMessage(w),
        "left out 1 unit whose inclusion probability is 1 (unit 4)",
        fixed = TRUE
      )
    }
  }
})

test_that("an unknown method is not checked for certainty units", {
  # pik is a weight only for such a method; successive sampling with
  # prob = pik leaves a unit at 1 out in most draws, as designed
  pik <- c(1, 0.5, 0.5, 1, 0.5, 0.5)
  for (type in c("wor", "balanced")) {
    name <- paste0("cu_cert_unknown_", type)
    reg(name, type, returns(c(1, 2, 3, 5)), probabilities = "unknown")
    expect_no_condition(s <- draw_with(type, pik, name))
    expect_identical(s$sample, c(1L, 2L, 3L, 5L))
    expect_no_condition(draw_with(type, pik, name, nrep = 3))
  }
  # The zero-chance refusal still applies
  reg("cu_unknown_zero", "wor", returns(c(1, 2)))
  e <- tryCatch(
    unequal_prob_wor(c(0.5, 0, 0.5, 1), method = "cu_unknown_zero"),
    error = function(e) e
  )
  expect_s3_class(e, "sondage_error_invalid_sample")
})

test_that("a batch warns once with the replicates that missed", {
  # Replicates 2 and 4 of 5 leave out unit 1, replicate 4 also unit 4
  for (type in c("wor", "balanced")) {
    calls <- 0L
    name <- paste0("cu_cert_batch_", type)
    reg(
      name,
      type,
      function(pik, n, ...) {
        calls <<- calls + 1L
        switch(
          as.character(calls),
          "2" = c(2, 3, 4, 5),
          "4" = c(2, 3, 5, 6),
          c(1, 2, 4, 5)
        )
      },
      probabilities = "approximate"
    )
    pik <- c(1, 0.5, 0.5, 1, 0.5, 0.5)
    ws <- list()
    s <- withCallingHandlers(
      draw_with(type, pik, name, nrep = 5),
      warning = function(w) {
        ws[[length(ws) + 1L]] <<- w
        invokeRestart("muffleWarning")
      }
    )
    expect_length(ws, 1L)
    w <- ws[[1L]]
    expect_s3_class(w, "sondage_warning_certainty_missed")
    expect_identical(w$units, c(1L, 4L))
    expect_identical(w$replicates, 2L)
    expect_identical(w$nrep, 5L)
    expect_match(conditionMessage(w), "in 2 of 5 replicates", fixed = TRUE)
    expect_identical(dim(s$sample), c(4L, 5L))
  }
})

test_that("a WR method has no certainty rule", {
  # Expected hits of 1 do not force a hit, as multinomial draws show
  reg(
    "cu_wr_one",
    "wr",
    returns(c(2, 3)),
    variance_family = "wr",
    probabilities = "exact"
  )
  expect_no_condition(
    unequal_prob_wr(c(1, 0.5, 0.5), method = "cu_wr_one")
  )
})

test_that("only pik exactly 1 makes a certainty unit", {
  # sondage treats only exact 0 and exact 1 as resolved. A unit one ulp
  # below 1 is a random unit, and a method may leave it out.
  near <- 1 - 2^-52
  expect_lt(near, 1)
  reg("cu_near", "wor", returns(c(2, 3)), probabilities = "exact")
  pik <- c(near, 0.5, 0.5 + 2^-52)
  expect_no_condition(unequal_prob_wor(pik, method = "cu_near"))
  # And a unit just above 0 may be selected
  reg("cu_tiny", "wor", returns(c(1, 4)), probabilities = "exact")
  expect_no_condition(
    unequal_prob_wor(c(1e-300, 0.5, 0.5, 1), method = "cu_tiny")
  )
})

test_that("a sample that meets both rules passes without a condition", {
  pik <- c(1, 0, 0.5, 0.5, 1, 0.5, 0.5)
  for (type in c("wor", "balanced")) {
    for (prob in c("exact", "approximate", "unknown")) {
      name <- paste0("cu_ok_", type, "_", prob)
      reg(name, type, returns(c(1, 3, 5, 7)), probabilities = prob)
      expect_no_condition(s <- draw_with(type, pik, name, nrep = 3))
      expect_identical(s$sample[, 2], c(1L, 3L, 5L, 7L))
    }
  }
})

test_that("more than five units are summarized in the message", {
  # Random size, so the sample can leave out seven units at 1
  pik <- c(rep(0.5, 4), rep(1, 7))
  reg(
    "cu_many",
    "wor",
    returns(1:4),
    fixed_size = FALSE,
    probabilities = "exact"
  )
  e <- catch(unequal_prob_wor(pik, method = "cu_many"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$units, 5:11)
  expect_match(
    conditionMessage(e),
    "(units 5, 6, 7, 8, 9 and 2 more)",
    fixed = TRUE
  )
})

## Which refusal wins

test_that("a zero unit wins over a missed take, which wins over certainty", {
  strata <- rep(1:2, each = 4)
  pik <- c(1, 0, 0.5, 0.5, 0.5, 0.5, 0, 1)
  # Takes are 2 and 2. Units 1, 2, 3, 5 give 3 and 1, include unit 2 at 0
  # and leave out unit 8 at 1
  reg(
    "cu_order",
    "balanced",
    returns(c(1, 2, 3, 5)),
    supports_strata = TRUE,
    probabilities = "exact"
  )
  e <- catch(balanced_wor(pik, strata = strata, method = "cu_order"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$units, 2L)
  # Without the zero unit: the stratum take is reported, not certainty
  reg(
    "cu_order2",
    "balanced",
    returns(c(1, 3, 4, 5)),
    supports_strata = TRUE,
    probabilities = "exact"
  )
  e <- catch(balanced_wor(pik, strata = strata, method = "cu_order2"))
  expect_identical(e$strata, c("1", "2"))
  expect_null(e$units)
})

## The built-ins already meet both rules

test_that("built-in methods never select zero units and keep certainty units", {
  # Invariant of every design: a unit at 0 is never selected and a WOR unit
  # at 1 always is. The pinned set shows which built-ins the sweep covered.
  set.seed(12)
  pik <- c(1, 0, inclusion_prob(runif(10, 1, 9), 4), 1, 0)
  hits <- c(0, 2, 0, inclusion_prob(runif(9, 1, 9), 3))
  xy <- matrix(runif(2 * length(pik)), ncol = 2)
  covered <- character(0)
  for (m in c(
    "cps",
    "brewer",
    "systematic",
    "poisson",
    "sps",
    "pareto",
    "sampford"
  )) {
    s <- unequal_prob_wor(pik, method = m, nrep = 30)
    sam <- if (is.list(s$sample)) {
      s$sample
    } else {
      split(s$sample, col(s$sample))
    }
    for (x in sam) {
      expect_false(any(pik[x] == 0))
      expect_true(all(which(pik == 1) %in% x))
    }
    covered <- c(covered, m)
  }
  for (m in c("cube", "lpm2", "scps")) {
    for (r in 1:30) {
      x <- if (m == "cube") {
        balanced_wor(pik)$sample
      } else {
        balanced_wor(pik, spread = xy, method = m)$sample
      }
      expect_false(any(pik[x] == 0))
      expect_true(all(which(pik == 1) %in% x))
    }
    covered <- c(covered, m)
  }
  for (m in c("chromy", "multinomial", "systematic_mr")) {
    s <- unequal_prob_wr(hits, method = m, nrep = 30)
    for (j in seq_len(ncol(s$sample))) {
      expect_false(any(hits[s$sample[, j]] == 0))
    }
    covered <- c(covered, m)
  }
  expect_setequal(
    covered,
    c(
      "cps",
      "brewer",
      "systematic",
      "poisson",
      "sps",
      "pareto",
      "sampford",
      "cube",
      "lpm2",
      "scps",
      "chromy",
      "multinomial",
      "systematic_mr"
    )
  )
})

## Cleanup

for (m in grep("^cu_", registered_methods(), value = TRUE)) {
  unregister_method(m)
}
