# shpnr(), shpsim(), spcorr() and splfit(type = "ss"): the checks of the
# shape, spatial correlogram and smoothing spline kernels.

test_that("shpnr() and shpsim() check lim, maxit and nrep", {
  z <- cbind(c(0, 1, 0, -1), c(1, 0, -1, 0))
  expect_error(shpnr(z, lim = c(1, -1)), "`lim` two increasing numbers")
  expect_error(shpnr(z, maxit = 0), "`maxit` must be one whole number")
  expect_error(shpsim(n = 3, err = 0, angle = 90, nrep = 1),
               "`nrep` must be one whole number of at least 2")
  expect_error(shpsim(n = 3, err = 0, angle = 90, nrep = 2, maxit = 0),
               "`maxit` must be one whole number")
})

test_that("spcorr() checks level, Getis-Ord values and coinciding points", {
  set.seed(1)
  p <- cbind(runif(20), runif(20))
  expect_error(spcorr(p, v = rnorm(20), nb = 3, nsim = 9, level = 1),
               "`level` must lie strictly between 0 and 1")
  expect_error(spcorr(p, v = c(1, rep(0, 19)), stat = "getis", nb = 3,
                      nsim = 9),
               "at least two positive values for the Getis-Ord")
  expect_error(spcorr(cbind(rep(1, 5), rep(1, 5)), v = 1:5, nb = 3,
                      nsim = 9),
               "all points coincide")
  expect_error(crimlab:::.sv("spcorr", list(x = 1:5, y = 1:4, v = 1:5)),
               "`x` and `y` must have the same length, 5 and 4")
})

test_that("the smoothing spline kernel checks y, w and df", {
  set.seed(1)
  x <- 1:20
  y <- sin(x / 3) + rnorm(20, sd = 0.1)
  k <- function(...) crimlab:::.sv("splss", list(...))
  expect_error(k(x = x, y = y[1:5]),
               "`y` \\(and `w`\\) must have one value per value of `x`, 20")
  expect_error(k(x = x, y = y, w = rep(-1, 20)), "`w` must be positive")
  expect_error(k(x = "a", y = y), "`x` must be a numeric vector")
  expect_error(splfit(y, x, type = "ss", df = 2),
               "the degrees of freedom at the largest lambda")
})
