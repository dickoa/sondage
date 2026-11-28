## Strata given as labels
##
## `strata` takes positive whole numbers, a character vector or a factor.
## The labels only group the units: a draw depends on which units share a
## stratum and on the order of the codes, which is that of the numbers,
## of the factor levels, or of a radix sort of the character labels.

pik8 <- rep(0.5, 8)
aux8 <- cbind(c(1, 3, 2, 5, 4, 8, 6, 7))
region <- c("North", "North", "South", "South", "East", "East", "West",
            "West")

test_that("character and factor strata draw as their integer codes do", {
  # By hand, codes in radix order of the labels: East 1, North 2, South 3,
  # West 4
  codes <- c(2L, 2L, 3L, 3L, 1L, 1L, 4L, 4L)
  expect_identical(sondage:::.check_strata(region, 8L), codes)
  expect_identical(sondage:::.strata_labels(region),
                   c("East", "North", "South", "West"))
  seen <- character(0)
  draws <- list(
    wor = function(st, nrep) {
      balanced_wor(pik8, aux = aux8, strata = st, nrep = nrep)$sample
    },
    wr = function(st, nrep) {
      balanced_wr(pik8, aux = aux8, strata = st, nrep = nrep)$hits
    }
  )
  for (nm in names(draws)) {
    for (nrep in c(1L, 3L)) {
      set.seed(4)
      ref <- draws[[nm]](codes, nrep)
      set.seed(4)
      expect_identical(draws[[nm]](region, nrep), ref)
      set.seed(4)
      expect_identical(draws[[nm]](factor(region), nrep), ref)
      seen <- c(seen, paste(nm, nrep))
    }
  }
  expect_setequal(seen, c("wor 1", "wor 3", "wr 1", "wr 3"))
  # One unit per stratum pair in every draw
  set.seed(1)
  s <- balanced_wor(pik8, aux = aux8, strata = region)
  expect_identical(as.vector(table(region[s$sample])), rep(1L, 4L))
})

test_that("a factor is coded in the order of its levels, unused ones dropped", {
  f <- factor(region, levels = c("West", "South", "North", "East", "Centre"))
  # By hand: West 1, South 2, North 3, East 4; "Centre" has no unit
  expect_identical(sondage:::.check_strata(f, 8L),
                   c(3L, 3L, 2L, 2L, 4L, 4L, 1L, 1L))
  expect_identical(sondage:::.strata_labels(f),
                   c("West", "South", "North", "East"))
  set.seed(2)
  a <- balanced_wor(pik8, aux = aux8, strata = f)$sample
  set.seed(2)
  b <- balanced_wor(pik8, aux = aux8,
                    strata = c(3, 3, 2, 2, 4, 4, 1, 1))$sample
  expect_identical(a, b)
})

test_that("numeric strata are coded and drawn as before", {
  # Codes in increasing order of the numbers, whatever the gaps
  expect_identical(sondage:::.check_strata(c(40, 40, 10, 10, 30, 30, 20, 20),
                                           8L),
                   c(4L, 4L, 1L, 1L, 3L, 3L, 2L, 2L))
  expect_identical(sondage:::.strata_labels(c(40, 40, 10, 10)), c("10", "40"))
  # Labels that look like numbers are labels: "10" sorts before "2"
  expect_identical(sondage:::.check_strata(c("2", "10", "2", "10"), 4L),
                   c(2L, 1L, 2L, 1L))
})

test_that("warnings and conditions name the strata as the caller wrote them", {
  pik <- rep(0.3, 10)
  st <- rep(c("a", "b"), each = 5)
  w <- expect_warning(
    balanced_wor(pik, strata = st),
    class = "sondage_warning_stratum_size_not_integer"
  )
  expect_identical(w$strata, c("a", "b"))
  expect_match(conditionMessage(w), "for stratum a, b")
  w <- expect_warning(
    balanced_wr(pik, strata = factor(st, levels = c("b", "a"))),
    class = "sondage_warning_stratum_size_not_integer"
  )
  expect_identical(w$strata, c("b", "a"))
  # A whole stratum beside two that are not: only those two are named
  w <- expect_warning(
    balanced_wor(c(rep(0.4, 5), rep(0.3, 10)),
                 strata = rep(c("whole", "half1", "half2"), each = 5)),
    class = "sondage_warning_stratum_size_not_integer"
  )
  expect_identical(w$strata, c("half1", "half2"))
})

test_that("invalid strata are refused, whatever their type", {
  bad <- list(
    na_chr = c("a", NA, "b", "b", "a", "a", "b", "b"),
    na_fct = factor(c("a", NA, "b", "b", "a", "a", "b", "b")),
    short = c("a", "b"),
    logical = rep(c(TRUE, FALSE), 4),
    list = as.list(region),
    matrix = matrix(region, ncol = 1),
    zero = rep(0:3, each = 2),
    fraction = rep(c(1, 2.5, 3, 4), each = 2)
  )
  pattern <- c(
    na_chr = "missing values in 'strata'",
    na_fct = "missing values in 'strata'",
    short = "does not match N",
    logical = "a character vector or a factor",
    list = "a character vector or a factor",
    matrix = "a character vector or a factor",
    zero = "must be positive integers",
    fraction = "must be positive integers"
  )
  seen <- character(0)
  for (nm in names(bad)) {
    expect_error(balanced_wor(pik8, strata = bad[[nm]]), pattern[[nm]],
                 class = "sondage_error")
    expect_error(balanced_wr(pik8, strata = bad[[nm]]), pattern[[nm]],
                 class = "sondage_error")
    seen <- c(seen, nm)
  }
  expect_setequal(seen, names(bad))
})

test_that("a registered method receives dense codes for labelled strata", {
  got <- new.env()
  register_method(
    "lab_strata", type = "balanced_wor", supports_strata = TRUE,
    sample_fn = function(pik, n = NULL, aux = NULL, strata = NULL, ...) {
      got$strata <- strata
      # One unit per stratum: the first of each
      which(!duplicated(strata))
    }
  )
  on.exit(unregister_method("lab_strata"), add = TRUE)
  s <- balanced_wor(pik8, strata = region, method = "lab_strata")
  expect_identical(got$strata, c(2L, 2L, 3L, 3L, 1L, 1L, 4L, 4L))
  expect_identical(s$sample, c(1L, 3L, 5L, 7L))
  # A method that misses a take is told which stratum, by its label
  register_method(
    "lab_miss", type = "balanced_wor", supports_strata = TRUE,
    sample_fn = function(pik, n = NULL, aux = NULL, strata = NULL, ...) {
      c(1L, 2L, 3L, 5L)
    }
  )
  on.exit(unregister_method("lab_miss"), add = TRUE)
  e <- tryCatch(balanced_wor(pik8, strata = region, method = "lab_miss"),
                error = function(e) e)
  expect_s3_class(e, "sondage_error_invalid_sample")
  expect_true(all(c("North", "West") %in% e$strata))
})
