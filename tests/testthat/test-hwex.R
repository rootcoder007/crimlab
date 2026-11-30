# hwex(): the exact two-allele p-value by enumeration by hand, Levene's
# formula against a count of perfect matchings, and the permutation
# p-value against the exact one over all pairings of a small sample.

test_that("hwex gives p = 0.1998 for AA 1, Aa 8, aa 1", {
  g <- data.frame(locus = "A", a1 = c("a", rep("a", 8), "b"),
                  a2 = c("a", rep("b", 8), "b"))
  r <- hwex(g)$tab
  # tables with h = 0, 2, ..., 10 heterozygotes given 10 a and 10 b
  h <- seq(0, 10, 2)
  pr <- factorial(10) * factorial(10)^2 * 2^h /
    (factorial(20) * factorial((10 - h) / 2)^2 * factorial(h))
  expect_equal(sum(pr), 1, tolerance = 1e-12)
  expect_equal(r[["p"]], sum(pr[pr <= pr[h == 8] * (1 + 1e-7)]),
               tolerance = 1e-12)
  expect_equal(round(r[["p"]], 4), 0.1998)
  expect_identical(r[["mthd"]], "exact")
  expect_equal(r[["ehet"]], 10 * (1 - 0.5), tolerance = testthat_tolerance())
})

test_that("Levene's probability counts the pairings of the alleles", {
  # 2 a and 2 b: 3 pairings; {aa, bb} in one, {ab, ab} in two
  m <- environment(hwex)
  lp <- function(x, y) get(".hwlp", m)(x, y)
  c0 <- lfactorial(2) + 2 * lfactorial(2) - lfactorial(4)
  expect_equal(exp(c0 + lp(c(1, 2), c(1, 2))), 1 / 3, tolerance = 1e-14)
  expect_equal(exp(c0 + lp(c(1, 1), c(2, 2))), 2 / 3, tolerance = 1e-14)
})

test_that("hwex permutation p-value agrees with all pairings", {
  a1 <- c("a", "a", "b", "b", "c", "a")
  a2 <- c("a", "a", "b", "b", "c", "b")
  g <- data.frame(locus = "M", a1 = a1, a2 = a2)
  r <- hwex(g, nsim = 5000, seed = 3)$tab
  # every perfect matching of the 12 alleles, equally likely
  al <- c(a1, a2)
  key <- function(p) {
    paste(sort(vapply(seq(1, 12, 2), function(i) {
      paste(sort(al[p[i:(i + 1)]]), collapse = "")
    }, "")), collapse = " ")
  }
  pm <- function(x) {
    if (!length(x)) return(list(integer(0)))
    out <- list()
    for (j in x[-1]) {
      for (r in pm(setdiff(x, c(x[1], j)))) out <- c(out, list(c(x[1], j, r)))
    }
    out
  }
  tb <- table(vapply(pm(1:12), key, ""))
  pr <- as.numeric(tb) / sum(tb)
  po <- pr[names(tb) == key(c(rbind(1:6, 7:12)))]
  pex <- sum(pr[pr <= po * (1 + 1e-7)])
  expect_lt(pex, 0.5)
  expect_lt(abs(r[["p"]] - pex), 4 * sqrt(pex * (1 - pex) / 5000))
  expect_identical(r[["mthd"]], "perm")
  expect_equal(r[["se"]], sqrt(r[["p"]] * (1 - r[["p"]]) / 5000),
      tolerance = testthat_tolerance())
  expect_identical(hwex(g, nsim = 500, seed = 3), hwex(g, nsim = 500, seed = 3))
})

test_that("hwex handles markers, a single allele and missing values", {
  g <- data.frame(locus = c("A", "A", "B", "B"), a1 = c(1, 1, 5, 6),
                  a2 = c(1, 1, 6, 6))
  r <- hwex(g, seed = 1)$tab
  expect_identical(r[["locus"]], c("A", "B"))
  expect_identical(r[["mthd"]], c("mono", "exact"))
  expect_equal(r[["p"]][1], 1, tolerance = testthat_tolerance())
  g[2, "a2"] <- NA
  expect_error(hwex(g), "hwex: missing alleles", fixed = TRUE)
  expect_identical(hwex(g, narm = TRUE, seed = 1)$tab[["n"]], c(1, 2))
  expect_error(hwex(data.frame(x = 1)), "hwex: `geno` must be a data frame",
               fixed = TRUE)
})
