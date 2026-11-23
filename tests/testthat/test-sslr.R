# sslr(): the ratio of two normal densities, written out by hand.

test_that("sslr gives the univariate ratio of equations 13.2 and 13.4", {
  es <- c(9.2, 8.8, 9.1)
  num <- stats::dnorm(9.5, mean(es), sqrt(2 + 1 / 3))
  den <- stats::dnorm(9.5, 10, sqrt(10 + 2))
  r <- sslr(9.5, es, mu = 10, cb = 10, cu = 2, cs = 1)
  expect_equal(r[["lr"]], num / den, tolerance = 1e-13)
  expect_equal(round(r[["lr"]], 4), 2.1871)
  expect_equal(r[["log10lr"]], log10(num / den), tolerance = 1e-13)
  expect_identical(r[["m"]], 3L)
})

test_that("sslr gives the bivariate ratio from the density formula", {
  cb <- matrix(c(4, 1, 1, 3), 2)
  cu <- matrix(c(1, 0.3, 0.3, 0.5), 2)
  es <- rbind(c(1, 2), c(1.4, 1.8), c(0.9, 2.3), c(1.2, 2.1))
  eu <- c(1.1, 2.4)
  dn <- function(x, a, v) {
    d <- x - a
    exp(-0.5 * sum(d * solve(v, d))) / (2 * pi * sqrt(det(v)))
  }
  want <- dn(eu, colMeans(es), cu + cu / 4) / dn(eu, c(0, 0), cb + cu)
  expect_equal(sslr(eu, es, c(0, 0), cb, cu)[["lr"]], want, tolerance = 1e-12)
})

test_that("sslr does not depend on the order of the controls", {
  es <- c(9.2, 8.8, 9.1)
  expect_equal(sslr(9, rev(es), 10, 10, 2)[["lr"]],
               sslr(9, es, 10, 10, 2)[["lr"]], tolerance = 1e-14)
})

test_that("sslr refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(sslr(1, 1, 1, -1, 1), "sslr: `cb + cu` must be positive definite.")
  e(sslr(c(1, 2), 1, c(0, 0), diag(2), diag(2)),
    "sslr: `es` must be a matrix with 2 columns.")
  e(sslr(1, 1, c(0, 0), 1, 1), "sslr: `mu` must have one value per feature, 1.")
  e(sslr(c(1, 2), matrix(1, 1, 2), c(0, 0), matrix(c(1, 2, 0, 1), 2),
         diag(2)), "sslr: `cb` must be a symmetric 2 x 2 matrix.")
  e(sslr(NA, 1, 1, 1, 1), "sslr: `eu` must be finite")
})
