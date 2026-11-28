# The $balance element of cube designs: aux_used, relaxed, landing_units

## Helpers

# Largest |relative discrepancy| of each user aux column, per replicate,
# from sample_balance() (columns = replicates, rows = aux columns).
aux_gap <- function(s, aux) {
  b <- sample_balance(s, aux = aux)$aux
  matrix(abs(b$relative), nrow = ncol(aux))
}

# Realized minus expected size of every stratum, per replicate.
stratum_gap <- function(s, pik, strata) {
  reps <- if (is.list(s$sample)) {
    s$sample
  } else if (is.matrix(s$sample)) {
    lapply(seq_len(ncol(s$sample)), function(j) s$sample[, j])
  } else {
    list(s$sample)
  }
  vapply(
    reps,
    function(idx) {
      max(abs(tabulate(strata[idx], max(strata)) - tapply(pik, strata, sum)))
    },
    numeric(1)
  )
}

## Closed forms

test_that("a size-only cube decides every unit in the flight", {
  # Oracle: closed form. With the size constraint alone and a whole sum
  # of pik, the flight runs until fewer than two units are undecided, and
  # a single undecided unit would break the whole sum.
  for (seed in 1:5) {
    set.seed(seed)
    pik <- inclusion_prob(rgamma(40, 2), n = 8)
    s <- balanced_wor(pik)
    expect_identical(s$balance$landing_units, 0L)
    expect_identical(s$balance$aux_used, integer(0))
    expect_identical(dim(s$balance$relaxed), c(1L, 1L))
    expect_identical(rownames(s$balance$relaxed), "size")
    expect_false(s$balance$relaxed[1, 1])
  }
})

test_that("too many balancing columns force a landing", {
  # Oracle: closed form. Five constraints on six units leave at least
  # five units to the landing, which cannot keep all four auxiliaries.
  set.seed(1)
  aux <- cbind(a = rnorm(6), b = rnorm(6), c = rnorm(6), d = rnorm(6))
  s <- balanced_wor(rep(0.5, 6), aux = aux)
  expect_gt(s$balance$landing_units, 0L)
  expect_true(any(s$balance$relaxed[, 1]))
  expect_identical(rownames(s$balance$relaxed), c("size", "a", "b", "c", "d"))
})

## Unmarked constraints hold exactly

test_that("every unmarked constraint holds exactly, on every cube path", {
  # Oracle: sample_balance(), which recomputes each total from the sample.
  # A constraint the landing never stopped enforcing must hold to rounding.
  set.seed(2026)
  N <- 60
  seen <- character()
  marked <- 0
  for (path in c(
    "plain",
    "batch",
    "strata",
    "strata_batch",
    "strata_list",
    "condition",
    "bounds"
  )) {
    for (rep_seed in 1:6) {
      set.seed(rep_seed)
      size <- rgamma(N, 2)
      pik <- inclusion_prob(size, n = 12)
      aux <- cbind(a = size, b = rnorm(N), c = runif(N), d = rnorm(N))
      strata <- rep(1:3, length.out = N)
      if (startsWith(path, "strata")) {
        # Four units per stratum, so the stratified paths are fixed size
        for (h in 1:3) {
          pik[strata == h] <- inclusion_prob(size[strata == h], n = 4)
        }
      }
      if (path == "strata_list") {
        # Move half a unit of size from stratum 2 to stratum 1: the total
        # stays whole, the stratum sums do not (random stratum sizes and
        # the landing coin flip), and every pik stays in (0, 1).
        in1 <- strata == 1
        in2 <- strata == 2
        pik[in1] <- pik[in1] + 0.5 * (1 - pik[in1]) / sum(1 - pik[in1])
        pik[in2] <- pik[in2] * (1 - 0.5 / sum(pik[in2]))
      }
      s <- switch(
        path,
        plain = balanced_wor(pik, aux = aux),
        batch = balanced_wor(pik, aux = aux, nrep = 3),
        strata = balanced_wor(pik, aux = aux, strata = strata),
        strata_batch = balanced_wor(pik, aux = aux, strata = strata, nrep = 3),
        strata_list = suppressWarnings(
          balanced_wor(pik, aux = aux, strata = strata, nrep = 3)
        ),
        condition = balanced_wor(
          pik,
          aux = cbind(aux, k = 1, e = 2 * aux[, "b"]),
          condition_aux = TRUE,
          nrep = 2
        ),
        bounds = {
          B <- sapply(1:3, function(g) as.double(strata == g))
          S <- colSums(B * pik)
          suppressWarnings(balanced_wor(
            pik,
            aux = aux[, 1:2],
            nrep = 2,
            bounds = list(B = B, lower = floor(S), upper = ceiling(S))
          ))
        }
      )
      # Each path reaches the C entry point it is meant for: a matrix of
      # samples from the fixed-size batch paths, a list from the
      # random-size stratified path.
      expect_identical(
        is.list(s$sample),
        path == "strata_list"
      )
      expect_identical(s$fixed_size, path != "strata_list")
      bal <- s$balance
      used_aux <- if (path == "condition") {
        cbind(aux, k = 1, e = 2 * aux[, "b"])
      } else if (path == "bounds") {
        aux[, 1:2]
      } else {
        aux
      }
      gaps <- aux_gap(s, used_aux[, bal$aux_used, drop = FALSE])
      rel <- bal$relaxed
      expect_identical(ncol(rel), length(bal$landing_units))
      for (r in seq_len(ncol(rel))) {
        exact_aux <- !rel[-1, r]
        expect_true(all(gaps[exact_aux, r] < 1e-9))
      }
      if (startsWith(path, "strata")) {
        size_gap <- stratum_gap(s, pik, strata)
        expect_true(all(size_gap[!rel[1, ]] < 1e-9))
      }
      # A fixed-size draw never relaxes its size constraint, bounds
      # included: with a whole total, the landing cannot end on a single
      # undecided unit. This also catches marks set where they should not
      # be.
      if (path != "strata_list") {
        expect_false(any(rel["size", ]))
      }
      # The relaxed constraints form a suffix: the landing drops the last
      # auxiliaries first.
      for (r in seq_len(ncol(rel))) {
        first <- match(TRUE, rel[-1, r])
        if (!is.na(first)) {
          expect_true(all(rel[-1, r][first:(nrow(rel) - 1L)]))
        }
      }
      marked <- marked + sum(rel)
      seen <- c(seen, path)
    }
  }
  expect_setequal(
    unique(seen),
    c(
      "plain",
      "batch",
      "strata",
      "strata_batch",
      "strata_list",
      "condition",
      "bounds"
    )
  )
  # The sweep must reach relaxed constraints, or it checks nothing
  expect_gt(marked, 0)
})

test_that("a non-whole stratum sum marks the size constraint", {
  # Oracle: closed form. A stratum whose pik do not sum to a whole number
  # cannot get its expected size, so the size constraint cannot hold and
  # must be marked (the landing ends on a coin flip there).
  set.seed(3)
  pik <- rep(c(0.35, 0.55), c(10, 10)) # stratum sums 3.5 and 5.5
  strata <- rep(1:2, each = 10)
  s <- suppressWarnings(balanced_wor(pik, strata = strata, nrep = 4))
  expect_true(all(s$balance$relaxed["size", ]))
})

test_that("the flight keeps fewer undecided units than constraints", {
  set.seed(4)
  N <- 80
  pik <- inclusion_prob(rgamma(N, 2), n = 15)
  aux <- cbind(rnorm(N), runif(N), rnorm(N))
  s <- balanced_wor(pik, aux = aux, nrep = 20)
  expect_true(all(s$balance$landing_units <= ncol(aux) + 1L))
  expect_true(all(!s$balance$relaxed["size", ]))
})

## Columns used after conditioning

test_that("aux_used names the columns kept by condition_aux", {
  set.seed(5)
  N <- 50
  pik <- rep(0.2, N)
  aux <- cbind(a = rnorm(N), k = 3, b = runif(N), e = 0, f = NA_real_)
  aux[, "e"] <- 2 * aux[, "a"] - aux[, "b"]
  aux <- aux[, c("a", "k", "b", "e")]
  s <- balanced_wor(pik, aux = aux, condition_aux = TRUE)
  expect_identical(s$balance$aux_used, c(1L, 3L))
  expect_identical(rownames(s$balance$relaxed), c("size", "a", "b"))
  plain <- balanced_wor(pik, aux = unname(aux[, c(1, 3)]))
  expect_identical(plain$balance$aux_used, 1:2)
  expect_identical(rownames(plain$balance$relaxed), c("size", "V1", "V2"))
})

## Object

test_that("samples carry no attribute left from the C code", {
  set.seed(6)
  pik <- rep(0.25, 40)
  aux <- cbind(rnorm(40))
  st <- rep(1:2, 20)
  for (s in list(
    balanced_wor(pik, aux = aux),
    balanced_wor(pik, aux = aux, nrep = 2),
    balanced_wor(pik, aux = aux, strata = st),
    balanced_wor(pik, aux = aux, strata = st, nrep = 2)
  )) {
    expect_null(attr(s$sample, "landing_units"))
    expect_null(attr(s$sample, "landing_relaxed"))
  }
})

test_that("spatial methods have no $balance element", {
  set.seed(7)
  pik <- rep(0.25, 16)
  xy <- as.matrix(expand.grid(1:4, 1:4))
  expect_null(balanced_wor(pik, spread = xy, method = "lpm2")$balance)
  expect_null(balanced_wor(pik, spread = xy, method = "scps")$balance)
})
