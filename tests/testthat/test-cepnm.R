test_that("cepnm global CMS and CMVN are column centring and scaling", {
  set.seed(7)
  x <- cbind(a = rnorm(50, 2, 3), b = runif(50))
  s <- cepnm(x, "cms")
  expect_output(print(s))
  expect_no_error(drw(plot(s)))
  expect_equal(s$x, sweep(x, 2, colMeans(x)), tolerance = 1e-12)
  v <- cepnm(x, "cmvn")
  sdn <- sqrt(colMeans(sweep(x, 2, colMeans(x))^2))
  expect_equal(v$x, sweep(sweep(x, 2, colMeans(x)), 2, sdn, "/"),
               tolerance = 1e-12)
  expect_identical(colnames(v$x), c("a", "b"))
})

test_that("cepnm windows and warping follow their definitions", {
  set.seed(8)
  x <- matrix(rnorm(40), 20, 2)
  x[5, 1] <- x[6, 1]  # a tie
  w <- 7
  h <- 3
  win <- function(t) max(1, t - h):min(20, t + h)
  cm <- vapply(1:2, function(j) {
    vapply(1:20, function(t) x[t, j] - mean(x[win(t), j]), 0)
  }, FUN.VALUE = numeric(20))
  expect_equal(cepnm(x, "cms", w)$x, cm, tolerance = 1e-12)
  wp <- vapply(1:2, function(j) {
    vapply(1:20, function(t) {
      v <- x[win(t), j]
      r <- sum(v < x[t, j]) + (sum(v == x[t, j]) + 1) / 2
      qnorm((r - 0.5) / length(v))
    }, 0)
  }, FUN.VALUE = numeric(20))
  expect_equal(cepnm(x, "warp", w)$x, wp, tolerance = 1e-12)
  # global warping of n distinct values: normal quantiles at (i - 1/2) / n
  g <- cepnm(x[, 2, drop = FALSE], "warp", 0)$x
  expect_equal(sort(g[, 1]), qnorm(((1:20) - 0.5) / 20), tolerance = 1e-12)
  expect_output(print(cepnm(x, "warp")), "window of 301 frames")
})

test_that("cepnm refuses bad input", {
  x <- matrix(rnorm(10), 5)
  expect_error(cepnm(x, "cms", 4), "odd")
  expect_error(cepnm(1:5), "numeric matrix")
  expect_error(cepnm(cbind(1, 1:5), "cmvn"), "no variation")
  expect_error(cepnm(x, "foo"), "mthd")
})
