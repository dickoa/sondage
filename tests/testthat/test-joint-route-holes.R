## Arguments that reached a joint computation they should not have
##
## A pik = or hits = in '...' replaced the marginals a registered
## joint_fn receives; sampled_only = TRUE on a numeric vector gave a 0 x 0
## matrix or an error about the design's $sample; and a registered
## balanced method demoted to a random size by its strata returned the
## joint matrix of a fixed-size design, which the built-in cube refuses.

prod_joint <- function(pik, sample_idx = NULL, ...) {
  J <- outer(pik, pik)
  diag(J) <- pik
  if (!is.null(sample_idx)) J <- J[sample_idx, sample_idx, drop = FALSE]
  J
}

test_that("a registered joint_fn never receives marginals from '...'", {
  on.exit({
    unregister_method("hole_wor")
    unregister_method("hole_wr")
    unregister_method("hole_p")
  })
  register_method("hole_wor", "wor",
                  function(pik, n = NULL, prn = NULL, ...) {
                    sort(sample.int(length(pik), n, prob = pik))
                  },
                  joint_fn = prod_joint)
  register_method("hole_wr", "wr",
                  function(hits, n, prn = NULL, ...) {
                    sort(sample.int(length(hits), n, replace = TRUE,
                                    prob = hits))
                  },
                  joint_fn = function(hits, sample_idx = NULL, ...) {
                    prod_joint(hits, sample_idx)
                  })
  # A first formal with another name is refused under that name
  register_method("hole_p", "wor",
                  function(pik, n = NULL, prn = NULL, ...) {
                    sort(sample.int(length(pik), n, prob = pik))
                  },
                  joint_fn = function(p, sample_idx = NULL, ...) {
                    prod_joint(p, sample_idx)
                  })
  pik <- c(0.2, 0.4, 0.6, 0.8)
  h <- c(0.5, 1.5, 1)
  set.seed(1)
  s <- unequal_prob_wor(pik, method = "hole_wor")
  set.seed(1)
  w <- unequal_prob_wr(h, method = "hole_wr")
  set.seed(1)
  sp <- unequal_prob_wor(pik, method = "hole_p")
  cases <- list(
    wor = function() joint_inclusion_prob(s, pik = rep(0.5, 4)),
    wor_sampled = function() {
      joint_inclusion_prob(s, sampled_only = TRUE, pik = rep(0.5, 4))
    },
    cov = function() sampling_cov(s, pik = rep(0.5, 4)),
    numeric = function() {
      joint_inclusion_prob(pik, method = "hole_wor", pik = rep(0.5, 4))
    },
    wr = function() joint_expected_hits(w, hits = c(1, 1, 1)),
    wr_cov = function() sampling_cov(w, hits = c(1, 1, 1)),
    other_name = function() joint_inclusion_prob(sp, p = rep(0.5, 4))
  )
  for (nm in names(cases)) {
    expect_error(cases[[nm]](), "unused argument in '...'",
                 class = "sondage_error", info = nm)
  }
  # The same refusal as the built-in methods
  cps <- unequal_prob_wor(pik, method = "cps")
  e1 <- tryCatch(joint_inclusion_prob(cps, pik = pik), error = identity)
  e2 <- tryCatch(joint_inclusion_prob(s, pik = pik), error = identity)
  expect_identical(class(e2), class(e1))
  expect_identical(conditionMessage(e2), conditionMessage(e1))
  # Without the stray argument the joint_fn gets the design's marginals
  expect_identical(joint_inclusion_prob(s), prod_joint(pik))
  expect_match(conditionMessage(tryCatch(cases$other_name(),
                                         error = identity)), "'p'")
})

test_that("a numeric vector takes its units from 'sample' only", {
  pik <- c(0.2, 0.4, 0.6, 0.8)
  h <- c(0.5, 1.5, 1)
  calls <- list(
    wor = function() joint_inclusion_prob(pik, method = "cps",
                                          sampled_only = TRUE),
    wr = function() joint_expected_hits(h, method = "chromy",
                                        sampled_only = TRUE),
    wor_idx = function() joint_inclusion_prob(pik, method = "cps",
                                              sample_idx = 1:2),
    wr_idx = function() joint_expected_hits(h, method = "chromy",
                                            sample_idx = 1:2)
  )
  for (nm in names(calls)) {
    e <- expect_error(calls[[nm]](), class = "sondage_error", info = nm)
    expect_match(conditionMessage(e), "'sample'", info = nm)
  }
  # sampled_only = FALSE is refused too: it is not an argument of the
  # numeric route
  expect_error(joint_inclusion_prob(pik, method = "cps", sampled_only = FALSE),
               "'sample'")
  # The route itself still works
  expect_identical(dim(joint_expected_hits(h, method = "chromy",
                                           sample = 2:3)), c(2L, 2L))
})

test_that("a demoted registered balanced design has no joint", {
  on.exit({
    unregister_method("hole_bal")
    unregister_method("hole_bal_random")
  })
  draw <- function(pik, n, aux, strata = NULL, ...) {
    which(rank(-pik, ties.method = "first") <= round(sum(pik)))
  }
  register_method("hole_bal", "balanced", draw, joint_fn = prod_joint,
                  supports_strata = TRUE)
  register_method("hole_bal_random", "balanced", draw, joint_fn = prod_joint,
                  supports_strata = TRUE, fixed_size = FALSE)
  p <- c(0.5, 0.5, 0.25, 0.25, 0.75, 0.75)
  st <- c(1, 1, 2, 2, 3, 3)
  b <- suppressWarnings(balanced_wor(p, aux = cbind(1:6), strata = st,
                                     method = "hole_bal"))
  expect_false(b$fixed_size)
  # sum(pik), a double, as the built-in cube records it
  cube <- suppressWarnings(balanced_wor(p, aux = cbind(1:6), strata = st))
  expect_identical(b$n, cube$n)
  e <- expect_error(joint_inclusion_prob(b), class = "sondage_error_no_joint")
  expect_identical(e$method, "hole_bal")
  expect_error(joint_inclusion_prob(b, sampled_only = TRUE),
               class = "sondage_error_no_joint")
  expect_error(sampling_cov(b), class = "sondage_error_no_joint")
  # Whole strata keep the joint
  pw <- c(0.5, 0.5, 0.25, 0.75, 0.75, 0.25)
  bw <- balanced_wor(pw, aux = cbind(1:6), strata = st, method = "hole_bal")
  expect_true(bw$fixed_size)
  expect_identical(joint_inclusion_prob(bw), prod_joint(pw))
  # A method declared random-size keeps its joint_fn
  br <- suppressWarnings(balanced_wor(p, aux = cbind(1:6), strata = st,
                                      method = "hole_bal_random"))
  expect_identical(joint_inclusion_prob(br), prod_joint(p))
})
