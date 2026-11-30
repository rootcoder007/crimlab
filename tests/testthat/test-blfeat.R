# blfeat(): correlations from cor() on hand-shifted vectors, the shift of a
# known displacement, and sequence averages summed by hand.

test_that("blfeat cross-correlation equals cor() at each shift", {
  set.seed(2)
  a <- rnorm(40)
  b <- rnorm(35)
  b[c(1, 2, 35)] <- NA
  r <- blfeat(a, b, maxlag = 5)
  expect_identical(r$prof$lag, -5:5)
  for (l in -5:5) {
    i <- 1:40
    j <- i - l
    ok <- j >= 1 & j <= 35
    x <- a[i[ok]]
    y <- b[j[ok]]
    k <- !is.na(y)
    expect_equal(r$prof$ccf[r$prof$lag == l], cor(x[k], y[k]),
                 tolerance = 1e-13)
    expect_identical(r$prof$n[r$prof$lag == l], sum(k))
  }
  i <- which.max(r$prof$ccf)
  expect_identical(r$lag, r$prof$lag[i])
  l <- r$lag
  j <- (1:40) - l
  ok <- j >= 1 & j <= 35
  x <- a[(1:40)[ok]]
  y <- b[j[ok]]
  k <- !is.na(y)
  expect_equal(r$d, sqrt(mean((x[k] - y[k])^2)), tolerance = 1e-13)
})

test_that("blfeat finds a known displacement", {
  set.seed(1)
  s <- cumsum(rnorm(300))
  a <- s[21:280] + rnorm(260, 0, 0.3)
  b <- s[31:290] + rnorm(260, 0, 0.3)
  r <- blfeat(a, b)
  expect_identical(r$lag, 10L)
  expect_gt(r$ccf, 0.99)
  expect_identical(nrow(r$prof), 261L)
  expect_identical(blfeat(b, a)$lag, -10L)
  # identical signatures: correlation 1 at 0, distance 0
  r <- blfeat(a, a, maxlag = 3)
  expect_identical(r$lag, 0L)
  expect_equal(r$ccf, 1, tolerance = testthat_tolerance())
  expect_equal(r$d, 0, tolerance = testthat_tolerance())
})

test_that("blfeat sequence averages by hand", {
  m <- matrix(1:16, 4, 4)
  r <- blfeat(scr = m)
  # k = 0: m[1,1], m[2,2], m[3,3], m[4,4] = 1, 6, 11, 16
  # k = 1: m[1,2], m[2,3], m[3,4], m[4,1] = 5, 10, 15, 4
  sa <- c(mean(c(1, 6, 11, 16)), mean(c(5, 10, 15, 4)),
          mean(c(9, 14, 3, 8)), mean(c(13, 2, 7, 12)))
  expect_equal(unname(r$sa), sa, tolerance = testthat_tolerance())
  expect_named(r$sa, as.character(0:3))
  expect_equal(r$sam, max(sa), tolerance = testthat_tolerance())
  scr <- matrix(0.1, 6, 6)
  scr[cbind(1:6, c(3:6, 1:2))] <- 0.8
  r <- blfeat(scr = scr)
  expect_equal(r$sam, 0.8)
  expect_identical(r$kmax, 2L)
  expect_null(r$ccf)
  expect_equal(blfeat(scr = matrix(0.3))$sam, 0.3)
})

test_that("blfeat refusals", {
  e <- function(m, ...) expect_error(blfeat(...), m, fixed = TRUE)
  e("blfeat: give two signatures `a` and `b`, or `scr`.")
  e("blfeat: `scr` must be a square numeric matrix with no missing values.",
    scr = matrix(1, 2, 3))
  e("blfeat: `b` must be numbers (missing values allowed).", 1:5, "x")
  e(paste("blfeat: no shift has three overlapping present pairs with",
          "variation in both signatures."), c(1, 1, 1, 1), 1:4)
  e("blfeat: `maxlag` must be a whole number.", 1:5, 1:5, maxlag = 1.5)
})
