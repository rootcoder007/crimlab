# The formulas of the help pages of R/fat.R, computed from their
# definitions in plain R and compared with the functions.

test_that("nigtst() sums, last-two digits, second digit MAD, duplicates", {
  set.seed(1)
  x <- round(exp(runif(600, log(10), log(1e5))), 2)
  x <- c(x, rep(4999, 7), 3, NA)
  r <- nigtst(x)
  v <- x[!is.na(x) & x >= 10]
  d2 <- floor(v / 10^(floor(log10(v)) - 1))
  s <- vapply(10:99, function(d) sum(v[d2 == d]), 0)
  expect_equal(r$sum$share, s / sum(s), tolerance = 1e-12)
  o <- tabulate(floor(v) %% 100 + 1, 100)
  e <- length(v) / 100
  expect_equal(r$chisq[["chisq"]], sum((o - e)^2 / e), tolerance = 1e-12)
  sd <- d2 %% 10
  ed <- vapply(0:9, function(d) sum(log10(1 + 1 / (10 * (1:9) + d))), 0)
  mad2 <- mean(abs(tabulate(sd + 1, 10) / length(sd) - ed))
  expect_equal(r$conf$mad[r$conf$test == "second"], mad2, tolerance = 1e-12)
  expect_equal(r$dup$amount[1], 4999, tolerance = testthat_tolerance())
  expect_equal(r$dup$share[1], 7 / length(v), tolerance = testthat_tolerance())
  expect_identical(r$n, length(v))
})

test_that("rsfac() factors are the ratios of the sorted amounts", {
  x <- c(120, 135, 110, 1250, 300, 310, 290, 95, 2000)
  v <- c("a", "a", "a", "a", "b", "b", "b", "c", "c")
  r <- rsfac(x, v, cut = 5)
  a <- r[r$group == "a", ]
  expect_equal(a$rsf, 1250 / 135, tolerance = testthat_tolerance())
  expect_equal(a$rsfm, 1250 / mean(c(120, 135, 110)),
      tolerance = testthat_tolerance())
  expect_true(a$flag)
  expect_identical(r$group[1], "c")
})

test_that("rndnum() binomial tails of the round and limit tests", {
  set.seed(2)
  x <- round(exp(runif(500, log(100), log(50000))), 2)
  x <- c(x, round(runif(30, 9500, 9999), 2), rep(5000, 10))
  r <- rndnum(x, lim = 10000, mult = c(100, 1000))
  n <- length(x)
  for (m in c(100, 1000)) {
    k <- sum(round(x * 100) %% (m * 100) == 0)
    rr <- r$round[r$round$mult == m, ]
    expect_equal(rr$k, k, tolerance = testthat_tolerance())
    expect_equal(rr$p, sum(stats::dbinom(k:n, n, 1 / (m * 100))),
                 tolerance = 1e-10)
  }
  nb <- sum(x >= 9000 & x < 10000)
  na <- sum(x >= 10000 & x < 11000)
  expect_equal(r$lim$p, sum(stats::dbinom(nb:(nb + na), nb + na, 0.5)),
               tolerance = 1e-12)
})

test_that("ssdup() groups are the classes of equal keys", {
  p <- data.frame(inv = c("A1", "A1", "A2", "B7", "B7", "C3"),
                  amt = c(500, 500, 120, 980, 980, 75),
                  vendor = c("v1", "v1", "v1", "v2", "v3", "v2"))
  r <- ssdup(p, same = c("inv", "amt"), diff = "vendor")
  expect_identical(r$type, c("sss", "sss", "ssd", "ssd"))
  expect_identical(as.integer(r$row), c(1L, 2L, 4L, 5L))
})
