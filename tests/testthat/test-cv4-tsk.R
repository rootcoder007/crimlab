# The transfer-function ARIMA kernel (src/tsfk.cpp) and the support vector
# regression kernel (src/svrfit.cpp): their own checks of the arguments.

k <- function(fn, a) crimlab:::.sv(fn, a, "list")

test_that("the transfer-function kernel checks na, x and tf", {
  set.seed(1)
  y <- cumsum(rnorm(30))
  x <- matrix(rnorm(30), 30)
  a <- list(y = y, x = x, tf = matrix(c(0, 0, 1), 1), p = 0, d = 0, q = 0,
            mean = TRUE, na = 28)
  expect_type(k("rstf", a), "list")
  b <- a
  b$na <- 0
  expect_error(k("rstf", b), "`na` must be one number from 1")
  b <- a
  b$x <- x[1:5, , drop = FALSE]
  expect_error(k("rstf", b), "`x` must have a row per value of `y`")
  b <- a
  b$tf <- matrix(c(0, 0, 99), 1)
  expect_error(k("rstf", b), "`tf` must hold whole numbers from 0 below")
})

test_that("the support vector regression kernel checks maxit", {
  set.seed(1)
  a <- list(x = matrix(rnorm(30), 30), y = rnorm(30), kern = "radial",
            gamma = 1, coef0 = 0, degree = 3, eps = 0.1, epsilon = 0.1,
            maxit = 0, cost = 1)
  expect_error(k("svrfit", a), "`maxit` must be one whole number")
})
