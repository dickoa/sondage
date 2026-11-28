## The CPS calibration warning
##
## It reported the absolute error of the unit furthest from its own
## tolerance as the bound on the realized probabilities: 7.48e-17 on the
## frame below, whose largest error is 5.16e-8 on another unit. It was
## raised from C without a class. The C code now returns a diagnostic and
## R warns with sondage_warning_cps_calibration.

## Rung 2 oracle: the law of the stored odds, enumerated over all samples
cps_law_inclusion <- function(d) {
  N <- length(d$w)
  m <- d$n_work
  S <- utils::combn(N, m)
  lw <- colSums(matrix(log(d$w)[S], nrow = m))
  pr <- exp(lw - max(lw))
  pr <- pr / sum(pr)
  # In the complement, the unit is drawn when the working sample leaves
  # it out: summed directly, since 1 - inc keeps no digit of a value
  # near 2^-52 where sum() accumulates in 64 bits (arm64)
  vapply(
    seq_len(N),
    function(i) {
      has <- colSums(S == i) > 0
      sum(pr[if (d$use_complement == 1L) !has else has])
    },
    1
  )
}

# Case 865 of the review sweep, to 17 digits
review_frame <- as.double(c(
  "1.0937509177606842e-09",
  "8.9756129408465309e-12",
  "2.1200565606305265e-07",
  "7.5466562578880303e-06",
  "9.4855261815558167e-01",
  "3.1196171338578804e-01",
  "7.3947790869398966e-01",
  "7.4761229176772733e-17"
))

test_that("the warning reports the largest absolute error of the design", {
  w <- NULL
  d <- withCallingHandlers(
    sondage:::.cps_check_calibration(.Call(
      sondage:::C_cps_design,
      review_frame
    )),
    sondage_warning_cps_calibration = function(cnd) {
      w <<- cnd
      invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(w, "sondage_warning_cps_calibration")
  expect_null(attr(d, "cps_calibration"))
  err <- abs(cps_law_inclusion(d) - review_frame)
  expect_identical(w$max_unit, which.max(err))
  expect_lt(abs(w$max_error / max(err) - 1), 1e-6)
  # The unit furthest from its own (relative) tolerance is another one,
  # whose absolute error is far smaller
  expect_identical(w$worst_unit, 8L)
  expect_true(w$worst_relative)
  expect_lt(w$worst_error, 1e-15)
  expect_match(
    conditionMessage(w),
    "differ from pik by up to 5.16e-08 \\(unit 6\\)"
  )
})

test_that("every CPS route raises the classed warning once", {
  routes <- list(
    draw = function() unequal_prob_wor(review_frame, method = "cps"),
    batch = function() unequal_prob_wor(review_frame, method = "cps", nrep = 3),
    joint = function() joint_inclusion_prob(review_frame, method = "cps"),
    joint_sample = function() {
      joint_inclusion_prob(review_frame, method = "cps", sample = c(6, 1))
    }
  )
  errors <- numeric(0)
  for (nm in names(routes)) {
    cnds <- list()
    res <- withCallingHandlers(
      routes[[nm]](),
      warning = function(cnd) {
        cnds[[length(cnds) + 1L]] <<- cnd
        invokeRestart("muffleWarning")
      }
    )
    expect_length(cnds, 1L)
    expect_s3_class(cnds[[1L]], "sondage_warning_cps_calibration")
    if (startsWith(nm, "joint")) {
      expect_match(conditionMessage(cnds[[1L]]), "^joint_inclusion_prob: ")
      expect_null(attr(res, "cps_calibration"))
    } else {
      expect_null(attr(res$sample, "cps_calibration"))
    }
    errors[nm] <- cnds[[1L]]$max_error
  }
  expect_setequal(names(errors), names(routes))
  # One calibration, so one diagnostic
  expect_identical(unname(errors), rep(errors[[1]], 4))
})

test_that("a one-draw design reports the gap its odds leave", {
  # The complement has one draw, and the working target 1 - 5e-17 rounds
  # to 1, so the odds cannot carry the target. The law of the odds gives
  # unit 1 an inclusion probability of 2^-52 / (1 + 2^-52).
  pik <- c(5e-17, 1 - 2^-53, 1 - 2^-53)
  w <- expect_warning(
    unequal_prob_wor(pik, method = "cps"),
    class = "sondage_warning_cps_calibration"
  )
  gap <- 2^-52 / (1 + 2^-52) - 5e-17
  expect_identical(w$max_unit, 1L)
  expect_lt(abs(w$max_error / gap - 1), 1e-6)
  d <- .Call(sondage:::C_cps_design, pik)
  expect_lt(abs(abs(cps_law_inclusion(d)[1] - pik[1]) / gap - 1), 1e-6)
})

test_that("converged odds meet every target within its tolerance", {
  # The calibration returns the odds one update after the first state
  # that passes, once they pass too; earlier versions returned them
  # unchecked. Rung 2: the enumerated law of the returned odds.
  set.seed(31)
  checked <- 0L
  for (r in 1:80) {
    N <- sample(4:9, 1)
    n <- sample(2:(N - 2), 1)
    pik <- inclusion_prob(rlnorm(N, 0, sample(c(0.5, 1), 1)), n)
    if (r %% 4 == 0) {
      pik[1] <- pik[1] * 1e-5
      pik <- pik * n / sum(pik)
    }
    if (any(pik >= 1)) {
      next
    }
    d <- .Call(sondage:::C_cps_design, pik)
    if (!is.null(attr(d, "cps_calibration"))) {
      next
    }
    inc <- cps_law_inclusion(d)
    small <- pik < 1e-3
    high <- pik > 1 - 1e-3
    mid <- !small & !high
    expect_lt(max(abs(inc[mid] - pik[mid]), 0), 1e-9 * (1 + 1e-6))
    expect_lt(max(abs(inc[small] / pik[small] - 1), 0), 1e-6 * (1 + 1e-6))
    expect_lt(
      max(abs((1 - inc[high]) / (1 - pik[high]) - 1), 0),
      1e-6 * (1 + 1e-6)
    )
    checked <- checked + 1L
  }
  expect_gt(checked, 25L)
})
