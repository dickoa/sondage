# scps with permanent random numbers: the samples the implementation gave
# before the k-d tree search (sondage 0.15.0.9005, 55ebe3a), pinned. The
# tree route and the linear scan find the same cutoff group and weights, so
# a prn sample is a function of pik, spread and u alone and must not move.

## Frames

scps_frame <- function(kind, N, seed) {
  set.seed(seed)
  spread <- switch(kind,
    cont2 = cbind(runif(N), runif(N)),
    cont3 = matrix(rnorm(3 * N), N),
    grid = as.matrix(expand.grid(seq_len(ceiling(sqrt(N))),
                                 seq_len(ceiling(sqrt(N)))))[seq_len(N), ],
    binary = cbind(rbinom(N, 1, 0.2)),
    mixed = cbind(rbinom(N, 1, 0.3), round(runif(N), 1)),
    dyadic = cbind(sample(0:7, N, TRUE) / 8, sample(0:3, N, TRUE) / 4),
    dup = cbind(rep(runif(ceiling(N / 3)), 3)[seq_len(N)], 0))
  z <- rgamma(N, 2)
  n <- max(2, round(N / 10))
  pik <- n * z / sum(z)
  while (any(pik > 1)) {
    pik <- pmin(pik, 1)
    pik <- pik * n / sum(pik)
  }
  pik <- pmin(pik, 1)
  pik[which.max(pik < 1)] <- pik[which.max(pik < 1)] + n - sum(pik)
  list(spread = spread, pik = pik, u = runif(N))
}

# Small frames of every kind reach the tree route; the 2,000-unit binary
# frame falls back to the linear scan, its ties covering most of the pool
pinned <- list(
  list(kind = "cont2", N = 60L, seed = 101L, sample = c(13L, 19L, 20L, 27L, 38L, 42L)),
  list(kind = "cont3", N = 60L, seed = 102L, sample = c(3L, 21L, 23L, 28L, 29L, 47L)),
  list(kind = "grid", N = 60L, seed = 103L, sample = c(5L, 23L, 27L, 29L, 33L, 60L)),
  list(kind = "binary", N = 60L, seed = 104L, sample = c(15L, 29L, 30L, 35L, 50L, 56L)),
  list(kind = "mixed", N = 60L, seed = 105L, sample = c(4L, 6L, 25L, 32L, 42L, 49L)),
  list(kind = "dyadic", N = 60L, seed = 106L, sample = c(1L, 24L, 32L, 47L, 51L, 54L)),
  list(kind = "dup", N = 60L, seed = 107L, sample = c(6L, 28L, 32L, 36L, 45L, 49L)),
  list(kind = "cont2", N = 120L, seed = 108L, sample = c(17L, 21L, 32L, 35L, 36L, 38L, 40L, 61L, 76L, 95L, 111L, 117L)),
  list(kind = "cont3", N = 120L, seed = 109L, sample = c(14L, 19L, 29L, 33L, 34L, 39L, 46L, 71L, 83L, 95L, 104L, 120L)),
  list(kind = "grid", N = 120L, seed = 110L, sample = c(14L, 18L, 20L, 36L, 52L, 60L, 63L, 72L, 76L, 79L, 116L, 117L)),
  list(kind = "binary", N = 120L, seed = 111L, sample = c(12L, 15L, 23L, 39L, 42L, 49L, 83L, 86L, 96L, 102L, 113L, 118L)),
  list(kind = "mixed", N = 120L, seed = 112L, sample = c(17L, 27L, 34L, 55L, 68L, 87L, 89L, 110L, 112L, 114L, 118L, 119L)),
  list(kind = "dyadic", N = 120L, seed = 113L, sample = c(11L, 19L, 33L, 39L, 42L, 48L, 64L, 66L, 67L, 80L, 85L, 92L)),
  list(kind = "dup", N = 120L, seed = 114L, sample = c(25L, 44L, 46L, 52L, 61L, 69L, 70L, 93L, 104L, 108L, 111L, 117L)),
  list(kind = "cont2", N = 2000L, seed = 115L, sample = c(56L, 59L, 71L, 72L, 73L, 75L, 79L, 91L, 108L, 115L, 117L, 119L, 121L, 144L, 160L, 166L, 170L, 172L, 175L, 184L, 198L, 201L, 228L, 233L, 258L, 264L, 295L, 296L, 302L, 312L, 330L, 348L, 357L, 383L, 398L, 414L, 428L, 430L, 434L, 436L, 437L, 442L, 454L, 455L, 460L, 461L, 464L, 474L, 494L, 501L, 511L, 512L, 525L, 531L, 553L, 563L, 581L, 583L, 587L, 594L, 601L, 604L, 608L, 613L, 640L, 649L, 650L, 670L, 688L, 700L, 724L, 726L, 741L, 744L, 745L, 759L, 762L, 786L, 792L, 818L, 826L, 830L, 833L, 835L, 838L, 841L, 842L, 856L, 874L, 897L, 898L, 915L, 917L, 923L, 947L, 953L, 969L, 980L, 986L, 1025L, 1043L, 1048L, 1051L, 1055L, 1060L, 1065L, 1067L, 1074L, 1075L, 1084L, 1088L, 1104L, 1107L, 1109L, 1133L, 1146L, 1167L, 1168L, 1195L, 1210L, 1218L, 1220L, 1228L, 1233L, 1235L, 1242L, 1244L, 1245L, 1258L, 1271L, 1277L, 1287L, 1291L, 1302L, 1303L, 1312L, 1319L, 1323L, 1345L, 1356L, 1364L, 1366L, 1371L, 1388L, 1403L, 1404L, 1418L, 1429L, 1434L, 1446L, 1447L, 1451L, 1463L, 1470L, 1479L, 1483L, 1502L, 1507L, 1516L, 1520L, 1521L, 1529L, 1543L, 1574L, 1594L, 1596L, 1598L, 1635L, 1638L, 1645L, 1656L, 1663L, 1666L, 1678L, 1688L, 1700L, 1720L, 1751L, 1752L, 1755L, 1757L, 1762L, 1766L, 1785L, 1789L, 1800L, 1813L, 1829L, 1836L, 1874L, 1890L, 1911L, 1932L, 1934L, 1962L, 1982L, 1985L, 1986L, 1989L, 1994L)),
  list(kind = "binary", N = 2000L, seed = 116L, sample = c(12L, 23L, 64L, 88L, 91L, 93L, 94L, 117L, 128L, 137L, 142L, 148L, 155L, 165L, 171L, 178L, 184L, 194L, 199L, 200L, 206L, 209L, 241L, 264L, 298L, 309L, 328L, 334L, 335L, 351L, 358L, 370L, 373L, 390L, 398L, 412L, 418L, 423L, 424L, 434L, 452L, 463L, 502L, 531L, 535L, 536L, 572L, 574L, 576L, 584L, 599L, 602L, 608L, 611L, 616L, 625L, 627L, 632L, 652L, 705L, 713L, 737L, 740L, 743L, 749L, 750L, 756L, 760L, 765L, 767L, 770L, 774L, 826L, 839L, 848L, 891L, 892L, 894L, 895L, 897L, 898L, 907L, 928L, 944L, 956L, 976L, 998L, 1002L, 1012L, 1020L, 1021L, 1044L, 1045L, 1048L, 1049L, 1051L, 1053L, 1068L, 1076L, 1081L, 1086L, 1119L, 1144L, 1146L, 1155L, 1158L, 1166L, 1171L, 1177L, 1217L, 1242L, 1274L, 1279L, 1289L, 1327L, 1343L, 1349L, 1350L, 1354L, 1355L, 1364L, 1374L, 1376L, 1389L, 1391L, 1396L, 1404L, 1419L, 1437L, 1438L, 1448L, 1454L, 1455L, 1461L, 1462L, 1463L, 1471L, 1499L, 1505L, 1507L, 1514L, 1547L, 1550L, 1552L, 1556L, 1569L, 1578L, 1584L, 1595L, 1602L, 1611L, 1626L, 1635L, 1637L, 1638L, 1640L, 1645L, 1647L, 1654L, 1655L, 1664L, 1667L, 1670L, 1690L, 1693L, 1704L, 1706L, 1710L, 1720L, 1721L, 1732L, 1744L, 1747L, 1751L, 1764L, 1777L, 1793L, 1801L, 1803L, 1817L, 1823L, 1826L, 1832L, 1839L, 1843L, 1848L, 1855L, 1872L, 1873L, 1880L, 1887L, 1895L, 1901L, 1907L, 1920L, 1939L, 1950L, 1958L, 1974L, 1979L))
)

## Pinned samples

test_that("prn samples are those of the implementation before the tree", {
  kinds <- character(0)
  for (case in pinned) {
    f <- scps_frame(case$kind, case$N, case$seed)
    s <- balanced_wor(f$pik, spread = f$spread, method = "scps", prn = f$u)
    expect_identical(s$sample, case$sample,
                     label = paste(case$kind, case$N))
    kinds <- c(kinds, case$kind)
  }
  expect_setequal(kinds, c("cont2", "cont3", "grid", "binary", "mixed",
                           "dyadic", "dup"))
  expect_length(pinned, 16L)
})

## The seeded design

test_that("seeded draws meet pik on a grid and a binary spread", {
  skip_on_cran()
  # Rung 3: 20,000 draws, band 4.5 standard errors fixed in advance
  for (kind in c("grid", "binary")) {
    f <- scps_frame(kind, 200, 7)
    set.seed(8)
    b <- balanced_wor(f$pik, spread = f$spread, method = "scps", nrep = 20000)
    freq <- tabulate(b$sample, nbins = 200) / 20000
    se <- sqrt(f$pik * (1 - f$pik) / 20000)
    ok <- f$pik > 0 & f$pik < 1
    expect_lt(max(abs(freq - f$pik)[ok] / se[ok]), 4.5, label = kind)
  }
})
