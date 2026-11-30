# The merge, reservoir and HyperLogLog formulas of the skch.R pages.

test_that("smrymrg() is the moments of the pooled data", {
  set.seed(3)
  x <- rnorm(57) * 3 + 10
  a <- smryupd(onlsmry(), x[1:20])
  b <- smryupd(onlsmry(), x[21:57])
  s <- smrystat(smrymrg(a, b))
  m <- mean(x)
  mk <- function(k) mean((x - m)^k)
  expect_equal(unname(s[c("n", "mean", "variance", "skewness",
                          "kurtosis")]),
               c(57, m, var(x), mk(3) / mk(2)^1.5, mk(4) / mk(2)^2 - 3),
               tolerance = 1e-12)
})

test_that("rsvidx() keeps k sorted positions; dstncnt() is the estimator", {
  i <- rsvidx(100, 7, seed = 3)
  expect_length(i, 7)
  expect_false(is.unsorted(i))
  expect_equal(rsvidx(5, 9), 1:5, tolerance = testthat_tolerance())
  r <- dstnskch(1:50000, p = 6)
  m <- 64
  e <- 0.709 * m^2 / sum(2^-r)
  V <- sum(r == 0)
  if (e <= 2.5 * m && V > 0) e <- m * log(m / V)
  expect_equal(dstncnt(r), e, tolerance = 1e-12)
})
