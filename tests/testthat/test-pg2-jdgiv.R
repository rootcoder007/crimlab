# The formulas of the help pages of R/jdgiv.R and R/itsreg.R, computed from
# their definitions in plain R and compared with the functions.

test_that("jdgiv() first stage, Wald ratio and defier sensitivity", {
  set.seed(5)
  z <- rbinom(400, 1, 0.5)
  d <- rbinom(400, 1, 0.3 + 0.3 * z)
  y <- rnorm(400) + 2 * d
  r <- jdgiv(z, d, y, dsh = c(0, 0.1), deff = 1)
  fs <- mean(d[z == 1]) - mean(d[z == 0])
  itt <- mean(y[z == 1]) - mean(y[z == 0])
  expect_equal(r$est[["fs"]], fs, tolerance = 1e-12)
  expect_equal(r$est[["wald"]], itt / fs, tolerance = 1e-12)
  s <- r$sens[r$sens$dsh == 0.1, ]
  expect_equal(s$ceff, (itt + 0.1 * 1) / (fs + 0.1), tolerance = 1e-12)
})

test_that("jmono() bound and mmshr() shares", {
  judge <- rep(c("a", "b"), each = 4)
  d <- c(1, 1, 0, 0, 1, 0, 0, 0)
  y <- c(1, 0, 1, 0, 1, 1, 0, 0)
  m <- jmono(judge, d, y = y, lo = 0, hi = 1)
  s <- m$slope
  expect_equal(abs(s$dp), 0.25)
  expect_equal(abs(s$dy), 0, tolerance = testthat_tolerance())
  expect_equal(s$bound, 0.25)
  r <- mmshr(c(12, 12, 10, 15, 20), 12, c("x", "x", "y", "y", "y"))
  a <- r[r$group == "all", ]
  expect_equal(c(a$at, a$below, a$above), c(2, 1, 2) / 5,
      tolerance = testthat_tolerance())
  expect_equal(a$mexcess, mean(c(3, 8)), tolerance = testthat_tolerance())
})

test_that("itsreg() ols coefficients and Newey-West variance", {
  set.seed(3)
  y <- 10 + 0.2 * (1:30) + 3 * (1:30 > 15) + rnorm(30)
  r <- itsreg(y, at = 15, lag = 2)
  tt <- 1:30
  dd <- as.numeric(tt > 15)
  x <- cbind(1, tt, dd, (tt - 15) * dd)
  b <- solve(crossprod(x), crossprod(x, y))
  expect_equal(r$coef$est, unname(drop(b)), tolerance = 1e-10)
  u <- drop(y - x %*% b)
  g <- x * u
  m <- crossprod(g)
  for (l in 1:2) {
    a <- crossprod(g[-(1:l), , drop = FALSE], g[1:(30 - l), , drop = FALSE])
    m <- m + (1 - l / 3) * (a + t(a))
  }
  xi <- solve(crossprod(x))
  v <- 30 / 26 * xi %*% m %*% xi
  expect_equal(unname(r$vcov), unname(v), tolerance = 1e-10)
})
