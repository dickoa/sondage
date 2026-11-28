# spread_neighbors(): nearest sampled neighbors with whole ties

## Brute-force oracle

# Every other sampled unit at or below the k-th smallest squared distance,
# from the definition, ordered by distance then unit. On integer
# coordinates the squared distances are exact, so ties are certain.
brute_neighbors <- function(spread, sample, k, queries = sample) {
  spread <- as.matrix(spread)
  rows <- lapply(queries, function(q) {
    others <- setdiff(sample, q)
    d2 <- vapply(others, function(j) sum((spread[j, ] - spread[q, ])^2),
                 numeric(1))
    dk <- sort(d2)[k]
    keep <- d2 <= dk
    o <- order(d2[keep], others[keep])
    nb <- others[keep][o]
    dd <- d2[keep][o]
    data.frame(unit = rep(as.integer(q), length(nb)), neighbor = as.integer(nb),
               distance = sqrt(dd),
               rank = as.integer(vapply(dd, function(x) sum(dd < x) + 1, numeric(1))))
  })
  do.call(rbind, rows)
}

expect_same_neighbors <- function(got, want, tol = 0) {
  expect_identical(got[c("unit", "neighbor", "rank")],
                   want[c("unit", "neighbor", "rank")])
  expect_lte(max(abs(got$distance - want$distance)), tol)
}

## Closed forms on a grid

test_that("a 3 x 3 grid gives the neighborhoods of its geometry", {
  grid <- as.matrix(expand.grid(x = 1:3, y = 1:3))
  nb <- spread_neighbors(grid, 1:9, k = 1)
  # Corner 1 has two units at distance 1, the center five has four
  expect_identical(nb$neighbor[nb$unit == 1], c(2L, 4L))
  expect_identical(nb$neighbor[nb$unit == 5], c(2L, 4L, 6L, 8L))
  expect_true(all(nb$distance == 1))
  # k = 4 at corner 1: 2, 4 at 1, 5 at sqrt(2), then 3 and 7 tie at 2
  nb4 <- spread_neighbors(grid, 1:9, k = 4)
  c1 <- nb4[nb4$unit == 1, ]
  expect_identical(c1$neighbor, c(2L, 4L, 5L, 3L, 7L))
  expect_identical(c1$rank, c(1L, 1L, 3L, 4L, 4L))
  expect_equal(c1$distance, c(1, 1, sqrt(2), 2, 2), tolerance = 0)
})

## Agreement with the oracle

test_that("integer grids with many ties match the brute force exactly", {
  set.seed(1)
  checked <- 0L
  for (r in 1:40) {
    d <- sample(1:3, 1)
    N <- sample(20:120, 1)
    spread <- matrix(sample(0:4, N * d, replace = TRUE), N, d)
    s <- sample(N, sample(3:min(N, 40), 1))
    k <- sample(1:(length(s) - 1), 1)
    expect_same_neighbors(spread_neighbors(spread, s, k),
                          brute_neighbors(spread, s, k))
    checked <- checked + 1L
  }
  expect_identical(checked, 40L)
})

test_that("continuous coordinates match the brute force", {
  set.seed(2)
  for (r in 1:20) {
    d <- sample(1:4, 1)
    N <- sample(50:400, 1)
    spread <- matrix(rnorm(N * d), N, d)
    s <- sample(N, sample(5:50, 1))
    k <- sample(1:min(6, length(s) - 1), 1)
    expect_same_neighbors(spread_neighbors(spread, s, k),
                          brute_neighbors(spread, s, k), tol = 1e-12)
  }
})

test_that("a large sample matches the brute force on its first units", {
  set.seed(3)
  N <- 30000
  spread <- cbind(runif(N), runif(N))
  s <- sample(N, 5000)
  nb <- spread_neighbors(spread, s, k = 4)
  got <- nb[nb$unit %in% s[1:15], ]
  rownames(got) <- NULL
  expect_same_neighbors(got, brute_neighbors(spread, s, 4, queries = s[1:15]),
                        tol = 1e-12)
  expect_true(all(table(nb$unit) >= 4))
})

## Order, coincident points, one dimension

test_that("units follow the order of sample and coincident points tie at 0", {
  spread <- cbind(c(0, 0, 0, 1, 5), c(0, 0, 0, 1, 5))
  nb <- spread_neighbors(spread, c(5, 2, 1, 3), k = 1)
  expect_identical(unique(nb$unit), c(5L, 2L, 1L, 3L))
  # Units 1, 2 and 3 coincide; 5 is far from all
  expect_identical(nb$neighbor[nb$unit == 2], c(1L, 3L))
  expect_true(all(nb$distance[nb$unit == 2] == 0))
  expect_identical(nb$neighbor[nb$unit == 5], c(1L, 2L, 3L))
  # A vector is one spreading variable; k = n - 1 lists every other unit
  x <- c(0.1, 0.4, 0.2, 0.9)
  all_nb <- spread_neighbors(x, 1:4, k = 3)
  expect_identical(nrow(all_nb), 12L)
  expect_identical(all_nb$neighbor[all_nb$unit == 1], c(3L, 2L, 4L))
})

## Refusals

test_that("invalid inputs are refused", {
  spread <- matrix(runif(20), 10, 2)
  expect_error(spread_neighbors(spread, c(1, 1, 2)), "distinct unit indices")
  expect_error(spread_neighbors(spread, c(1, 11)), "distinct unit indices")
  expect_error(spread_neighbors(spread, c(1.5, 2)), "distinct unit indices")
  expect_error(spread_neighbors(spread, c(1, NA)), "distinct unit indices")
  expect_error(spread_neighbors(spread, 1:3, k = 3), "from 1 to")
  expect_error(spread_neighbors(spread, 1:3, k = 0), "from 1 to")
  expect_error(spread_neighbors(spread, 1, k = 1), "from 1 to")
  expect_error(spread_neighbors(spread, 1:3, k = 1.5))
  expect_error(spread_neighbors(matrix(c(1, NA), 2, 1), 1:2, k = 1))
  expect_error(spread_neighbors(matrix(numeric(0), 3, 0), 1:3, k = 1),
               "at least one column")
  expect_error(spread_neighbors(matrix("a", 3, 1), 1:3, k = 1))
})

## Large tie groups

test_that("a large group of coincident points lists every pair once", {
  # Each unit of a group of m coincident points has the other m - 1 as
  # neighbors at distance 0, all of rank 1, in unit order; the search
  # orders a tie group once, so this is quadratic like its output
  m <- 300
  spread <- rbind(matrix(0, m, 2), cbind(runif(50) + 1, runif(50) + 1))
  s <- c(seq(m, 1), m + 1:50)
  nb <- spread_neighbors(spread, s, k = 2)
  grp <- nb[nb$unit <= m, ]
  expect_identical(nrow(grp), as.integer(m * (m - 1)))
  expect_true(all(grp$distance == 0 & grp$rank == 1L & grp$neighbor <= m))
  expect_identical(grp$neighbor[grp$unit == 7], setdiff(seq_len(m), 7L))
  # Units outside the group never reach it before their own neighbors
  expect_true(all(nb$neighbor[nb$unit > m] > m))
})

## An unsampled unit must not change the neighbors of the sampled ones
##
## The coordinates were scaled by the largest value of the whole frame.
## With an unsampled unit at 1e200, three sampled points one apart came
## out as six pairs at distance 0.

test_that("an unsampled outlier leaves sampled neighborhoods unchanged", {
  # By hand: points 0, 1, 2 on a line; nearest of 1 is 2, of 2 are 1 and
  # 3 (tied), of 3 is 2
  expected <- data.frame(
    unit = c(1L, 2L, 2L, 3L),
    neighbor = c(2L, 1L, 3L, 2L),
    distance = 1,
    rank = 1L
  )
  for (far in c(1e200, 1e300, 1e-300)) {
    spread <- cbind(c(0, 0, 0, far), c(0, 1, 2, 3))
    expect_equal(spread_neighbors(spread, 1:3, k = 1), expected)
  }
  # The frame itself at an extreme scale, with the outlier
  for (e in c(300, -300)) {
    spread <- cbind(c(0, 0, 0, 2^e * 2^200), c(0, 1, 2, 3) * 2^e)
    out <- spread_neighbors(spread, 1:3, k = 1)
    expect_identical(out[c("unit", "neighbor", "rank")],
                     expected[c("unit", "neighbor", "rank")])
    expect_identical(out$distance, rep(2^e, 4))
  }
})
