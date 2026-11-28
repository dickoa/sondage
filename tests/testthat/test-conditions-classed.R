## Conditions from R are classed
##
## ?sondage_conditions states that every condition raised from R carries
## a class. These calls gave R's raw "unused argument", a raw coercion
## warning, an error from C or from as.matrix(), or a plain sondage_error
## where a specific class is documented. Each case names the class it must
## raise; the set of cases is pinned.

big <- rep(2 / 10001, 10001)
pik <- c(0.2, 0.4, 0.6, 0.8)
h <- c(0.5, 1.5, 1)

classed_cases <- list(
  he_jip_dense = list(quote(he_jip(big)), "sondage_error_dense_too_large"),
  hajek_jip_dense = list(quote(hajek_jip(big)),
                         "sondage_error_dense_too_large"),
  ep_wor_dots = list(quote(equal_prob_wor(10, 3, foo = 1)), "sondage_error"),
  ep_wor_sys_dots = list(quote(equal_prob_wor(10, 3, method = "systematic",
                                              foo = 1)), "sondage_error"),
  ep_wor_bern_dots = list(quote(equal_prob_wor(10, 3, method = "bernoulli",
                                               foo = 1)), "sondage_error"),
  ep_wor_batch_dots = list(quote(equal_prob_wor(10, 3, nrep = 2, foo = 1)),
                           "sondage_error"),
  ep_wr_dots = list(quote(equal_prob_wr(10, 3, foo = 1)), "sondage_error"),
  ep_wr_batch_dots = list(quote(equal_prob_wr(10, 3, nrep = 2, foo = 1)),
                          "sondage_error"),
  up_wor_dots = list(quote(unequal_prob_wor(pik, method = "cps", foo = 1)),
                     "sondage_error"),
  up_wr_dots = list(quote(unequal_prob_wr(h, method = "chromy", foo = 1)),
                    "sondage_error"),
  up_wr_batch_dots = list(quote(unequal_prob_wr(h, method = "chromy",
                                                nrep = 2, foo = 1)),
                          "sondage_error"),
  balance_inf_sample = list(quote(sample_balance(rep(0.5, 12),
                                                 sample = c(1, Inf),
                                                 aux = 1:12)),
                            "sondage_error"),
  hits_empty = list(quote(expected_hits(numeric(0), 1)), "sondage_error"),
  neighbors_null = list(quote(spread_neighbors(NULL, 1:2)), "sondage_error"),
  pik_too_few_positive = list(quote(inclusion_prob(c(1, 2, 0), 3)),
                              "sondage_error"),
  joint_two_methods = list(quote(joint_inclusion_prob(pik, method = c("cps",
                                                      "brewer"))),
                           "sondage_error_unknown_method"),
  hits_two_methods = list(quote(joint_expected_hits(h, method = c("chromy",
                                                    "multinomial"))),
                          "sondage_error_unknown_method"),
  joint_numeric_method = list(quote(joint_inclusion_prob(pik, method = 3)),
                              "sondage_error_unknown_method")
)

test_that("each case raises its class, with no raw warning on the way", {
  checked <- character(0)
  for (nm in names(classed_cases)) {
    case <- classed_cases[[nm]]
    warned <- list()
    err <- tryCatch(
      withCallingHandlers(
        eval(case[[1L]]),
        warning = function(w) {
          warned[[length(warned) + 1L]] <<- w
          invokeRestart("muffleWarning")
        }
      ),
      error = identity
    )
    expect_s3_class(err, case[[2L]])
    expect_s3_class(err, "sondage_error")
    for (w in warned) expect_s3_class(w, "sondage_warning")
    checked <- c(checked, nm)
  }
  expect_setequal(checked, names(classed_cases))
})

test_that("the dense refusal of the approximations carries its fields", {
  e <- tryCatch(he_jip(big), error = identity)
  expect_identical(e$size, 10001L)
  expect_identical(e$bytes, 10001^2 * 8)
  # The submatrix route refuses 10,001 sampled units the same way
  e <- tryCatch(hajek_jip(big, sample_idx = 1:10001), error = identity)
  expect_s3_class(e, "sondage_error_dense_too_large")
  expect_identical(e$size, 10001L)
})

test_that("the fixes refuse no valid call", {
  # eps is still caught by its own message on both WOR routes
  expect_error(unequal_prob_wor(pik, method = "cps", eps = 1e-6),
               class = "sondage_error")
  # A data frame of coordinates is still a valid spread
  nb <- spread_neighbors(data.frame(x = c(0, 1, 4)), 1:3, k = 1)
  expect_identical(nb$neighbor, c(2L, 1L, 2L))
  # Zero sizes stay valid while enough units are positive
  expect_identical(inclusion_prob(c(1, 2, 0), 2), c(1, 1, 0))
  expect_identical(inclusion_prob(c(0, 0), 0), c(0, 0))
  # A registered method still receives its extra arguments
  on.exit(unregister_method("cls_dots"))
  seen <- NULL
  register_method("cls_dots", "wor", function(pik, n, prn = NULL, ...) {
    seen <<- list(...)
    seq_len(n)
  })
  unequal_prob_wor(pik, method = "cls_dots", extra = 7)
  expect_identical(seen$extra, 7)
  # sampling_cov() names every dispatcher, balanced_wr() included
  expect_error(sampling_cov(1:3), "balanced_wr\\(\\)")
})
