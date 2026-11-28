# Classed conditions: base classes on every condition, specific classes
# with their fields, and the inventory that keeps them tested

## Helpers

catch <- function(expr) {
  tryCatch(expr, condition = function(cnd) cnd)
}

# Every call in a function body whose function is the symbol `name`
calls_to <- function(expr, name) {
  found <- 0L
  walk <- function(e) {
    if (is.call(e)) {
      fn <- e[[1L]]
      if (is.symbol(fn) && identical(as.character(fn), name)) {
        found <<- found + 1L
      }
      # An empty argument (as in x[, 1]) is the empty symbol, which must
      # not be evaluated
      for (i in seq_along(e)) {
        if (!identical(e[[i]], quote(expr = ))) walk(e[[i]])
      }
    } else if (is.function(e)) {
      walk(body(e))
    }
  }
  walk(expr)
  found
}

namespace_functions <- function() {
  ns <- asNamespace("sondage")
  objs <- mget(ls(ns, all.names = TRUE), envir = ns)
  Filter(is.function, objs)
}

## Every condition is classed

test_that("no package function calls stop() or warning() directly", {
  # Every condition goes through .abort() or .warn(), so it carries the
  # sondage classes. The walk reads the installed functions, not the
  # sources, so it also runs under R CMD check.
  fns <- namespace_functions()
  direct <- vapply(
    fns,
    function(f) calls_to(body(f), "stop") + calls_to(body(f), "warning"),
    integer(1)
  )
  expect_identical(names(direct)[direct > 0L], character(0))
  # The walk must see the helpers' callers, or it checks nothing
  uses <- sum(vapply(fns, function(f) calls_to(body(f), ".abort"), integer(1)))
  expect_gt(uses, 100L)
})

test_that("errors and warnings carry the base classes", {
  e <- catch(unequal_prob_wor(c(0.5, 0.5), method = "nope"))
  expect_s3_class(e, c("sondage_error", "sondage_condition", "error"))
  w <- catch(inclusion_prob(c(-1, 2, 3), n = 1))
  expect_s3_class(w, c("sondage_warning", "sondage_condition", "warning"))
  # An error with no specific class still carries the base ones
  e <- catch(equal_prob_wor(10, 3, nrep = 0))
  expect_identical(
    class(e)[c(length(class(e)) - 3L, length(class(e)) - 2L)],
    c("sondage_error", "sondage_condition")
  )
  # The call is never reported, as with call. = FALSE before
  expect_null(conditionCall(e))
})

## Specific classes and their fields

test_that("an unknown method names the method", {
  e <- catch(unequal_prob_wor(c(0.5, 0.5), method = "nope"))
  expect_s3_class(e, "sondage_error_unknown_method")
  expect_identical(e$method, "nope")
  e <- catch(balanced_wor(c(0.5, 0.5), method = "nope"))
  expect_s3_class(e, "sondage_error_unknown_method")
  # .match_choice() serves other arguments without that class
  e <- catch(register_method("m1", type = "nope", sample_fn = function(...) 1))
  expect_s3_class(e, "sondage_error")
  expect_false(inherits(e, "sondage_error_unknown_method"))
})

test_that("a method without joint probabilities names method and quantity", {
  set.seed(1)
  s <- balanced_wor(rep(0.25, 16), spread = as.matrix(expand.grid(1:4, 1:4)),
                    method = "lpm2")
  e <- catch(joint_inclusion_prob(s))
  expect_s3_class(e, "sondage_error_no_joint")
  expect_identical(e$method, "lpm2")
  expect_identical(e$quantity, "joint_inclusion_prob")
})

test_that("dense matrices above the size guard report size and bytes", {
  s <- equal_prob_wor(10001L, 2L)
  e <- catch(joint_inclusion_prob(s))
  expect_s3_class(e, "sondage_error_dense_too_large")
  expect_identical(e$size, 10001L)
  expect_equal(e$bytes, 10001^2 * 8)
  w <- unequal_prob_wr(rep(2 / 10001, 10001), method = "multinomial")
  e <- catch(joint_expected_hits(w))
  expect_s3_class(e, "sondage_error_dense_too_large")
  expect_identical(e$size, 10001L)
})

test_that("invalid pik and hits have their own classes", {
  expect_error(unequal_prob_wor(c(0.5, 1.2)),
               class = "sondage_error_invalid_pik")
  expect_error(unequal_prob_wor(c(0.5, 0.6), method = "cps"),
               class = "sondage_error_invalid_pik")
  expect_error(unequal_prob_wor(c(0.5, NA)),
               class = "sondage_error_invalid_pik")
  expect_error(balanced_wor(c(1e-12, 0.5, 0.5 - 1e-12)),
               class = "sondage_error_invalid_pik")
  expect_error(unequal_prob_wr(c(-1, 2)), class = "sondage_error_invalid_hits")
  expect_error(unequal_prob_wr(c(0.5, 0.6)),
               class = "sondage_error_invalid_hits")
  # prn shares the vector validator without the pik class
  e <- catch(unequal_prob_wor(c(0.5, 0.5), method = "poisson", prn = "a"))
  expect_false(inherits(e, "sondage_error_invalid_pik"))
})

test_that("relaxed bounds report how many were relaxed", {
  # Groups {1,2}, {2,3}, {1,3} with exact count 1 each have no integer
  # solution alongside n = 2, so the landing must relax a bound.
  pik <- rep(0.5, 4)
  B <- cbind(c(1, 1, 0, 0), c(0, 1, 1, 0), c(1, 0, 1, 0))
  bounds <- list(B = B, lower = c(1, 1, 1), upper = c(1, 1, 1))
  set.seed(11)
  w <- catch(balanced_wor(pik, bounds = bounds))
  expect_s3_class(w, "sondage_warning_bounds_relaxed")
  expect_true(w$relaxed >= 1L)
  set.seed(13)
  w <- catch(balanced_wor(pik, bounds = bounds, nrep = 20))
  expect_s3_class(w, "sondage_warning_bounds_relaxed")
  expect_identical(w$nrep, 20L)
  expect_true(w$replicates >= 1L && w$replicates <= 20L)
})

test_that("non-whole stratum sums name the strata", {
  pik <- rep(c(0.35, 0.55), c(10, 10))
  w <- catch(balanced_wor(pik, strata = rep(1:2, each = 10)))
  expect_s3_class(w, "sondage_warning_stratum_size_not_integer")
  expect_identical(w$strata, c("1", "2"))
})

test_that("a large high-entropy marginal defect reports the defect", {
  # Skewed pik with n = 2 gives a defect of about 6.9% of n
  pik <- c(0.190194, 0.702073, 0.168549, 0.026420, 0.441842, 0.304860,
           0.109806, 0.056256)
  # sps, not brewer: Brewer's method with two draws has exact joint
  # probabilities; sps keeps the approximation
  s <- unequal_prob_wor(pik, method = "sps")
  w <- catch(joint_inclusion_prob(s))
  expect_s3_class(w, "sondage_warning_high_entropy_defect")
  expect_gt(w$defect / 2, 0.05)
})

test_that("zero joint quantities in a weighted covariance are classed", {
  set.seed(2)
  s <- unequal_prob_wor(inclusion_prob(c(1, 2, 3, 4, 5, 6), n = 2),
                        method = "systematic")
  expect_warning(sampling_cov(s, weighted = TRUE),
                 class = "sondage_warning_zero_joint")
  # Units 1 and 2 share the first interval, so they are never hit together
  w <- unequal_prob_wr(rep(0.5, 4), method = "systematic_mr")
  expect_warning(sampling_cov(w, weighted = TRUE),
                 class = "sondage_warning_zero_joint")
})

test_that("a singular spread names its columns", {
  x <- cbind(a = 1:6, b = 2 * (1:6))
  e <- catch(sample_balance(rep(0.5, 6), sample = c(2, 5), spread = x))
  expect_s3_class(e, "sondage_error_singular_spread")
  expect_identical(e$columns, "'b'")
})

## Inventory

test_that("every condition class in the package is named in a test", {
  # A class nobody tests is a contract nobody checks. The classes are read
  # from the installed functions, the names from every test file.
  text <- unlist(lapply(namespace_functions(), function(f) deparse(f)))
  classes <- unique(regmatches(
    text,
    gregexpr("sondage_(error|warning)_[a-z_]+", text)
  ))
  classes <- sort(unique(unlist(classes)))
  expect_gte(length(classes), 10L)
  tests <- list.files(test_path(), pattern = "^test-.*[.]R$", full.names = TRUE)
  test_text <- paste(unlist(lapply(tests, readLines)), collapse = "\n")
  untested <- classes[!vapply(
    classes,
    function(cl) grepl(sprintf('"%s"', cl), test_text, fixed = TRUE),
    logical(1)
  )]
  expect_identical(untested, character(0))
})
