## Print header, sample = NULL, registration checks and stale designs

test_that("the print header shows a sample size in full", {
  # %g printed n = 1234567 as 1.23457e+06
  set.seed(1)
  expect_output(
    print(equal_prob_wor(3e6, 1234567)),
    "\\(n=1234567, N=3000000\\)"
  )
  set.seed(1)
  expect_output(
    print(equal_prob_wor(3e6, 1234567.5, method = "bernoulli")),
    "expected n=1234567.5, realized n="
  )
  set.seed(1)
  expect_output(print(equal_prob_wor(10, 3)), "\\(n=3, N=10\\)")
  expect_identical(sondage:::.format_size(2 / 3), "0.6666666667")
})

test_that("sample_balance() refuses sample = NULL and keeps integer(0)", {
  # NULL was read as an empty sample with an estimate of 0
  expect_error(
    sample_balance(rep(0.5, 4), sample = NULL, aux = 1:4),
    "integer\\(0\\)",
    class = "sondage_error"
  )
  b <- sample_balance(rep(0.5, 4), sample = integer(0), aux = 1:4)$aux
  expect_identical(b$estimate, 0)
})

test_that("register_method() checks the signatures it will call", {
  on.exit({
    for (m in c("ok_dots", "ok_named", "ok_bal", "ok_strata")) {
      if (is_registered_method(m)) unregister_method(m)
    }
  })
  refuse <- list(
    wor_no_n = list("wor", function(pik) 1L, NULL, "'n', 'prn'"),
    wor_no_prn = list("wor", function(pik, n) 1L, NULL, "'prn'"),
    wr_no_n = list("wr", function(hits, prn = NULL) 1L, NULL, "'n'"),
    bal_no_aux = list("balanced", function(pik, n) 1L, NULL, "'aux'"),
    joint_no_idx = list(
      "wor",
      function(pik, n, prn) 1L,
      function(pik) diag(pik),
      "'sample_idx'"
    ),
    no_formals = list("wor", function() 1L, NULL, "no argument for the")
  )
  for (nm in names(refuse)) {
    r <- refuse[[nm]]
    expect_error(
      register_method(nm, r[[1]], sample_fn = r[[2]], joint_fn = r[[3]]),
      r[[4]],
      fixed = TRUE,
      class = "sondage_error",
      info = nm
    )
    expect_false(is_registered_method(nm))
  }
  # A stratified balanced method must take strata
  expect_error(
    register_method(
      "no_strata",
      "balanced",
      function(pik, n, aux) 1L,
      supports_strata = TRUE
    ),
    "'strata'",
    fixed = TRUE
  )
  # '...' accepts every argument, and the named ones suffice
  expect_no_error(register_method("ok_dots", "wor", function(pik, ...) 1L))
  expect_no_error(register_method(
    "ok_named",
    "wr",
    function(hits, n, prn) rep(1L, n),
    joint_fn = function(hits, sample_idx) diag(hits)
  ))
  expect_no_error(register_method("ok_bal", "balanced", function(pik, n, aux) {
    seq_len(n)
  }))
  expect_no_error(register_method(
    "ok_strata",
    "balanced",
    function(pik, n, aux, strata) seq_len(n),
    supports_strata = TRUE
  ))
  # Earlier refusals keep their priority over the signature check
  expect_error(register_method("cps", "wor", sample_fn = identity), "built-in")
})

test_that("a joint_fn whose diagonal is wrong is refused", {
  on.exit({
    unregister_method("diag_wor")
    unregister_method("diag_wr")
    unregister_method("diag_ok")
  })
  prod_only <- function(p, sample_idx = NULL, ...) {
    J <- outer(p, p)
    if (!is.null(sample_idx)) {
      J <- J[sample_idx, sample_idx, drop = FALSE]
    }
    J
  }
  register_method(
    "diag_wor",
    "wor",
    function(pik, n, prn = NULL, ...) seq_len(n),
    joint_fn = prod_only
  )
  register_method(
    "diag_wr",
    "wr",
    function(hits, n, prn = NULL, ...) rep(1L, n),
    joint_fn = prod_only
  )
  register_method(
    "diag_ok",
    "wor",
    function(pik, n, prn = NULL, ...) seq_len(n),
    joint_fn = he_jip
  )
  pik <- rep(0.5, 4)
  s <- unequal_prob_wor(pik, method = "diag_wor")
  expect_error(
    joint_inclusion_prob(s),
    "diagonal is not pik",
    class = "sondage_error"
  )
  expect_error(
    joint_inclusion_prob(s, sampled_only = TRUE),
    "diagonal is not pik"
  )
  # With replacement the diagonal holds E(n_k^2) >= E(n_k): products of
  # hits below 1 fall under it
  w <- unequal_prob_wr(c(0.5, 0.5, 1), method = "diag_wr")
  expect_error(joint_expected_hits(w), "below the expected hits")
  # The documented helper passes
  s <- unequal_prob_wor(pik, method = "diag_ok")
  expect_identical(diag(joint_inclusion_prob(s)), pik)
})

test_that("a design of an unregistered or retyped method says so", {
  on.exit(if (is_registered_method("stale")) unregister_method("stale"))
  joint <- function(m, sample_idx = NULL, ...) {
    J <- outer(m, m)
    diag(J) <- m
    if (!is.null(sample_idx)) {
      J <- J[sample_idx, sample_idx, drop = FALSE]
    }
    J
  }
  register_method(
    "stale",
    "wor",
    function(pik, n, ...) seq_len(n),
    joint_fn = joint
  )
  s <- unequal_prob_wor(rep(0.5, 4), method = "stale")
  unregister_method("stale")
  e <- expect_error(
    joint_inclusion_prob(s),
    class = "sondage_error_unknown_method"
  )
  expect_identical(e$method, "stale")
  expect_match(conditionMessage(e), "registered again")
  # Registered again under another type: the old WOR design is not sent
  # to the new WR joint_fn
  register_method(
    "stale",
    "wr",
    function(hits, n, ...) rep(1L, n),
    joint_fn = joint
  )
  expect_error(
    joint_inclusion_prob(s),
    "now registered as type 'wr'",
    class = "sondage_error_unknown_method"
  )
  expect_error(sampling_cov(s), class = "sondage_error_unknown_method")
  # A built-in without joints keeps its own class
  expect_error(
    joint_expected_hits(c(0.5, 1.5, 1), method = "cube"),
    class = "sondage_error_no_joint"
  )
})

test_that("a registered function needs an argument for the marginals", {
  # The marginals are passed first and without a name. These functions
  # have every name the dispatcher passes, so they registered, and then
  # failed at the first call with R's "unused argument".
  on.exit({
    for (m in c("slot_second", "slot_dots", "slot_wr")) {
      if (is_registered_method(m)) unregister_method(m)
    }
  })
  ok_sample <- function(pik, n, prn) seq_len(n)
  refuse <- list(
    wor_sample = list(
      "wor",
      function(n, prn) seq_len(n),
      NULL,
      "inclusion probabilities"
    ),
    wr_sample = list("wr", function(n, prn) rep(1L, n), NULL, "expected hits"),
    bal_sample = list(
      "balanced",
      function(n, aux) seq_len(n),
      NULL,
      "inclusion probabilities"
    ),
    bal_named = list(
      "balanced",
      function(n, aux, strata, spread, prn) 1L,
      NULL,
      "inclusion probabilities"
    ),
    joint_idx = list(
      "wor",
      ok_sample,
      function(sample_idx) diag(2),
      "inclusion probabilities"
    ),
    joint_eps = list(
      "wor",
      ok_sample,
      function(sample_idx, eps) diag(2),
      "inclusion probabilities"
    ),
    joint_nsim = list(
      "wr",
      function(hits, n, prn) rep(1L, n),
      function(sample_idx, nsim) diag(2),
      "expected hits"
    )
  )
  for (nm in names(refuse)) {
    r <- refuse[[nm]]
    e <- expect_error(
      register_method(nm, r[[1]], sample_fn = r[[2]], joint_fn = r[[3]]),
      class = "sondage_error",
      info = nm
    )
    expect_match(
      conditionMessage(e),
      "no argument for the",
      fixed = TRUE,
      info = nm
    )
    expect_match(conditionMessage(e), r[[4]], fixed = TRUE, info = nm)
    expect_false(is_registered_method(nm))
  }

  # The marginals go to the first argument left free, here the second of
  # sample_fn and of joint_fn
  register_method(
    "slot_second",
    "wor",
    sample_fn = function(n, pik, prn) order(pik, decreasing = TRUE)[seq_len(n)],
    joint_fn = function(sample_idx, pik) {
      J <- outer(pik, pik)
      diag(J) <- pik
      if (!is.null(sample_idx)) {
        J <- J[sample_idx, sample_idx, drop = FALSE]
      }
      J
    }
  )
  pik <- c(0.2, 0.9, 0.4, 0.5)
  s <- unequal_prob_wor(pik, method = "slot_second")
  expect_identical(s$sample, c(2L, 4L))
  expect_identical(diag(joint_inclusion_prob(s)), pik)
  expect_identical(
    joint_inclusion_prob(s, sampled_only = TRUE)[1, 2],
    pik[2] * pik[4]
  )
  # A dots argument of the name that holds the marginals is refused,
  # wherever that argument stands
  expect_error(
    joint_inclusion_prob(s, pik = rep(0.5, 4)),
    "unused argument in '...': 'pik'",
    fixed = TRUE
  )

  # '...' alone can hold them
  expect_no_error(register_method("slot_dots", "wor", function(n, prn, ...) {
    seq_len(n)
  }))
  expect_identical(
    unequal_prob_wor(rep(0.5, 4), method = "slot_dots")$sample,
    1:2
  )
  expect_no_error(register_method(
    "slot_wr",
    "wr",
    function(hits, n, prn) rep(1L, n),
    joint_fn = function(hits, sample_idx, nsim) diag(hits)
  ))
})

test_that("a design is served only by a method of its own type", {
  # An old WOR design reached a joint_fn registered again as "balanced",
  # and a balanced design one registered again as "wor"
  on.exit(if (is_registered_method("retyped")) unregister_method("retyped"))
  joint <- function(m, sample_idx = NULL, ...) {
    J <- outer(m, m)
    diag(J) <- m
    if (!is.null(sample_idx)) {
      J <- J[sample_idx, sample_idx, drop = FALSE]
    }
    J
  }
  pik <- rep(0.5, 4)
  register_method(
    "retyped",
    "wor",
    function(pik, n, ...) seq_len(n),
    joint_fn = joint
  )
  wor <- unequal_prob_wor(pik, method = "retyped")
  expect_identical(joint_inclusion_prob(wor)[1, 2], 0.25)
  unregister_method("retyped")
  register_method(
    "retyped",
    "balanced",
    function(pik, n, aux, ...) seq_len(n),
    joint_fn = joint
  )
  bal <- balanced_wor(pik, method = "retyped")
  expect_identical(joint_inclusion_prob(bal)[1, 2], 0.25)
  for (f in list(joint_inclusion_prob, sampling_cov)) {
    e <- expect_error(f(wor), class = "sondage_error_unknown_method")
    expect_match(
      conditionMessage(e),
      "now registered as type 'balanced_wor'",
      fixed = TRUE
    )
    expect_error(
      f(wor, sampled_only = TRUE),
      class = "sondage_error_unknown_method"
    )
  }
  # The numeric route has no design, and follows the registration
  expect_identical(joint_inclusion_prob(pik, method = "retyped")[1, 2], 0.25)

  unregister_method("retyped")
  register_method(
    "retyped",
    "wor",
    function(pik, n, ...) seq_len(n),
    joint_fn = joint
  )
  e <- expect_error(
    joint_inclusion_prob(bal),
    class = "sondage_error_unknown_method"
  )
  expect_match(
    conditionMessage(e),
    "now registered as type 'wor'",
    fixed = TRUE
  )
  expect_identical(joint_inclusion_prob(wor)[1, 2], 0.25)
})
