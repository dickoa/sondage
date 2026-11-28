# Registered balanced methods given strata must select each stratum's take,
# and every invalid registered sample carries sondage_error_invalid_sample

## Helpers

catch <- function(expr) {
  tryCatch(expr, condition = function(cnd) cnd)
}

# The take of each stratum, from the definition, keyed by the caller's label
takes_of <- function(pik, strata) {
  take <- tapply(pik, strata, sum)
  setNames(as.integer(round(take)), names(take))
}

# A fixed-size sampler that ignores strata: the right total, any split
first_n <- function(pik, n, aux = NULL, strata = NULL, ...) seq_len(n)

# A fixed-size sampler that draws each stratum's take by SRS. It reads
# only pik and strata, so it shares no code with the dispatcher's check.
per_stratum <- function(pik, n, aux = NULL, strata = NULL, ...) {
  if (is.null(strata)) {
    return(sample.int(length(pik), n))
  }
  unlist(
    lapply(split(seq_along(pik), strata), function(units) {
      units[sample.int(length(units), round(sum(pik[units])))]
    }),
    use.names = FALSE
  )
}

reg <- function(name, sample_fn, ...) {
  register_method(
    name,
    type = "balanced",
    sample_fn = sample_fn,
    supports_strata = TRUE,
    ...
  )
}

## A sample that misses its takes is refused

test_that("a right total with a wrong split is refused with the strata", {
  reg("st_first", first_n)
  # Labels sparse and interleaved, so dense codes and labels differ
  strata <- rep(c(7, 3), times = 4)
  pik <- rep(0.5, 8)
  # first_n picks units 1 to 4: two in stratum 7, two in stratum 3, so
  # this frame is valid and the check must not fire on it
  expect_no_error(balanced_wor(pik, strata = strata, method = "st_first"))

  strata <- rep(c(7, 3), each = 4)
  e <- catch(balanced_wor(pik, strata = strata, method = "st_first"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  take <- takes_of(pik, strata)
  got <- table(factor(strata[1:4], levels = names(take)))
  off <- names(take)[as.vector(got) != take]
  expect_identical(e$method, "st_first")
  expect_identical(e$strata, off)
  expect_identical(e$strata, c("3", "7"))
  expect_identical(e$expected, unname(take[off]))
  expect_identical(e$realized, as.integer(got[off]))
  expect_match(conditionMessage(e), "stratum 3: 0, expected 2", fixed = TRUE)
  expect_match(conditionMessage(e), "stratum 7: 4, expected 2", fixed = TRUE)
})

test_that("unequal pik give each stratum its rounded sum as take", {
  reg("st_first_u", first_n)
  pik <- c(0.9, 0.6, 0.5, 0.25, 0.75, 0.2, 0.3, 0.5)
  strata <- rep(c(2, 5), each = 4)
  # Stratum sums 2.25 and 1.75 are not whole, so the size is demoted
  expect_warning(
    s <- balanced_wor(pik, strata = strata, method = "st_first_u"),
    class = "sondage_warning_stratum_size_not_integer"
  )
  expect_false(s$fixed_size)

  pik <- c(0.9, 0.6, 0.25, 0.25, 0.75, 0.2, 0.3, 0.75)
  e <- catch(balanced_wor(pik, strata = strata, method = "st_first_u"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$expected, unname(takes_of(pik, strata)))
  expect_identical(e$realized, c(4L, 0L))
})

test_that("only the strata that miss their take are reported", {
  reg("st_first_mid", first_n)
  # first_n picks units 1 to 6: 4, 2 and 0 against takes of 2 each, so
  # the middle stratum is on its take
  strata <- rep(c(5, 8, 9), each = 4)
  e <- catch(balanced_wor(
    rep(0.5, 12),
    strata = strata,
    method = "st_first_mid"
  ))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$strata, c("5", "9"))
  expect_identical(e$expected, c(2L, 2L))
  expect_identical(e$realized, c(4L, 0L))
  expect_no_match(conditionMessage(e), "stratum 8", fixed = TRUE)
})

test_that("a stratum sum just below a whole number takes the whole number", {
  # Ten units at 0.1 sum to 1 - 1.1e-16 in double arithmetic, which the
  # tolerance accepts as whole. The take is 1, so a floor would refuse a
  # valid sample.
  reg("st_ok_tenth", per_stratum)
  pik <- rep(0.1, 20)
  strata <- rep(1:2, each = 10)
  expect_lt(Reduce(`+`, pik[1:10]), 1)
  set.seed(4)
  s <- balanced_wor(pik, strata = strata, method = "st_ok_tenth")
  expect_identical(tabulate(strata[s$sample], 2), c(1L, 1L))
})

test_that("more than five strata off are summarized in the message", {
  reg("st_first_many", first_n)
  strata <- rep(1:8, each = 4)
  pik <- rep(0.5, 32)
  e <- catch(balanced_wor(pik, strata = strata, method = "st_first_many"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(e$strata, as.character(1:8))
  expect_identical(e$realized, rep(c(4L, 0L), each = 4))
  expect_match(conditionMessage(e), "in 8 strata", fixed = TRUE)
  expect_match(conditionMessage(e), "and 3 more", fixed = TRUE)
  expect_no_match(conditionMessage(e), "stratum 6:", fixed = TRUE)
})

test_that("a wrong total is reported before the split", {
  reg("st_short", function(pik, n, aux = NULL, strata = NULL, ...) 1:3)
  strata <- rep(1:2, each = 4)
  e <- catch(balanced_wor(rep(0.5, 8), strata = strata, method = "st_short"))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_match(conditionMessage(e), "3 sample indices; expected 4")
  expect_null(e$strata)
})

test_that("every replicate is checked", {
  calls <- 0L
  reg("st_third", function(pik, n, aux = NULL, strata = NULL, ...) {
    calls <<- calls + 1L
    if (calls == 3L) first_n(pik, n) else per_stratum(pik, n, strata = strata)
  })
  strata <- rep(1:2, each = 4)
  e <- catch(balanced_wor(
    rep(0.5, 8),
    strata = strata,
    method = "st_third",
    nrep = 5
  ))
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_identical(calls, 3L)
})

## Valid draws pass unchanged

test_that("a sampler that meets the takes passes, one draw and a batch", {
  reg("st_ok", per_stratum)
  set.seed(3)
  pik <- c(0.9, 0.6, 0.25, 0.25, 0.75, 0.2, 0.3, 0.75, rep(0.5, 6))
  strata <- rep(c(4, 9, 2), c(4, 4, 6))
  take <- takes_of(pik, strata)
  s <- balanced_wor(pik, strata = strata, method = "st_ok")
  expect_true(s$fixed_size)
  expect_identical(c(table(strata[s$sample])), take)
  b <- balanced_wor(pik, strata = strata, method = "st_ok", nrep = 4)
  for (j in seq_len(4)) {
    expect_identical(c(table(strata[b$sample[, j]])), take)
  }
  # Without strata there is nothing per stratum to check
  expect_no_error(balanced_wor(pik, method = "st_ok"))
})

test_that("a random-size method is not held to the takes", {
  reg(
    "st_random",
    function(pik, n, aux = NULL, strata = NULL, ...) 1:2,
    fixed_size = FALSE
  )
  strata <- rep(1:2, each = 4)
  s <- balanced_wor(rep(0.5, 8), strata = strata, method = "st_random")
  expect_identical(s$sample, 1:2)
})

test_that("the vignette's stratified cube meets the takes", {
  skip_if_not_installed("sampling")
  reg("st_bs", function(pik, n, aux = NULL, strata = NULL, ...) {
    X <- if (is.null(aux)) matrix(pik, ncol = 1) else cbind(pik, aux)
    which(
      sampling::balancedstratification(X, strata, pik, comment = FALSE) == 1
    )
  })
  set.seed(5)
  for (r in 1:20) {
    strata <- rep(c(6, 1, 3), c(5, 7, 6))
    pik <- unlist(lapply(c(5, 7, 6), function(m) {
      inclusion_prob(runif(m, 1, 9), sample(1:(m - 1), 1))
    }))
    x <- matrix(runif(18), ncol = 1)
    s <- balanced_wor(pik, aux = x, strata = strata, method = "st_bs")
    expect_identical(c(table(strata[s$sample])), takes_of(pik, strata))
  }
})

## The built-in stratified cube meets the same rule

test_that("the built-in stratified cube selects each stratum's take", {
  # Oracle: the take from the definition, round(sum(pik)) per stratum.
  # A random frame keeps only whole stratum sums; the pinned count shows
  # that the sweep checked frames.
  set.seed(8)
  checked <- 0L
  for (r in 1:60) {
    H <- sample(2:5, 1)
    sizes <- sample(3:12, H, replace = TRUE)
    strata <- rep(sample(100, H), sizes)
    pik <- unlist(lapply(sizes, function(m) {
      inclusion_prob(runif(m, 1, 9), sample(1:(m - 1), 1))
    }))
    x <- matrix(runif(length(pik)), ncol = 1)
    take <- takes_of(pik, strata)
    s <- balanced_wor(pik, aux = x, strata = strata)
    expect_identical(c(table(strata[s$sample]))[names(take)], take)
    b <- balanced_wor(pik, aux = x, strata = strata, nrep = 3)
    for (j in 1:3) {
      expect_identical(c(table(strata[b$sample[, j]]))[names(take)], take)
    }
    checked <- checked + 1L
  }
  expect_identical(checked, 60L)
})

## The class covers every invalid registered sample

test_that("each invalid return carries the class and the method", {
  bad <- list(
    not_numeric = function(...) letters[1:2],
    non_finite = function(...) c(1, NA),
    non_integer = function(...) c(1, 2.5),
    out_of_range = function(...) c(1, 99),
    duplicate = function(...) c(1, 1),
    wrong_total = function(...) 1
  )
  pik <- rep(0.5, 4)
  seen <- character(0)
  for (type in c("wor", "wr", "balanced")) {
    for (case in names(bad)) {
      if (type == "wr" && case == "duplicate") {
        next
      }
      name <- paste0("st_", type, "_", case)
      args <- list(name, type = type, sample_fn = bad[[case]])
      if (type == "wr") {
        args$variance_family <- "wr"
      }
      do.call(register_method, args)
      e <- catch(switch(
        type,
        wor = unequal_prob_wor(pik, method = name),
        wr = unequal_prob_wr(c(1, 1, 0, 0), method = name),
        balanced = balanced_wor(pik, method = name)
      ))
      expect_s3_class(e, c("sondage_error_invalid_sample", "sondage_error"))
      expect_identical(e$method, name)
      seen <- c(seen, name)
    }
  }
  expect_length(seen, 17L)
})

## The stratum-size warning names the caller's labels

test_that("non-whole stratum sums are reported with the caller's labels", {
  pik <- rep(c(0.35, 0.55), c(10, 10))
  strata <- rep(c(30, 7), each = 10)
  w <- catch(balanced_wor(pik, strata = strata))
  expect_s3_class(w, "sondage_warning_stratum_size_not_integer")
  expect_identical(w$strata, c("7", "30"))
  reg("st_ok_w", per_stratum)
  w <- catch(balanced_wor(pik, strata = strata, method = "st_ok_w"))
  expect_s3_class(w, "sondage_warning_stratum_size_not_integer")
  expect_identical(w$strata, c("7", "30"))
  # A double label above 1e5 keeps its integer spelling
  w <- catch(balanced_wor(pik, strata = rep(c(1e6, 2), each = 10)))
  expect_identical(w$strata, c("2", "1000000"))
})

## Cleanup

for (m in grep("^st_", registered_methods(), value = TRUE)) {
  unregister_method(m)
}
