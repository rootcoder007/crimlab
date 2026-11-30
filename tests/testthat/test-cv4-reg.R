# tvtspl(), rspfit() and plncar(): the kernels' checks of their inputs
# (src/tvtspl.cpp, src/rspfit.cpp, src/plc.cpp).

k <- function(fn, ...) crimlab:::.sv(fn, list(...), "list")

test_that("the tvtspl kernel checks n, frac and strata", {
  expect_error(k("tvtspl", n = 2, frac = c(1, 1, 1), seed = 1),
               "`n` must be one whole number of at least 3")
  expect_error(k("tvtspl", n = 10, frac = c(0, 1, 1), seed = 1),
               "`frac` must be three shares, the first positive")
  expect_error(k("tvtspl", n = 10, frac = c(1, 1, 1), strata = 1:3,
                 seed = 1),
               "`strata` must have one value per row, 10")
})

rsd <- function() {
  set.seed(1)
  x <- matrix(sort(runif(30)), 30)
  list(x = x, y = sin(3 * x[, 1]) + rnorm(30, sd = 0.1))
}

test_that("rspfit() checks deg, level and the knots list", {
  d <- rsd()
  expect_error(rspfit(d$x, d$y, deg = "a"), "`deg` must be one whole number")
  expect_error(rspfit(d$x, d$y, level = 1), "`level` must be a number")
  expect_error(rspfit(cbind(d$x, d$x), d$y, knots = list(0.5)),
               "`knots` must be a list of 2 vectors of knots")
})

test_that("rspfit() refuses knots that leave a basis column empty", {
  d <- rsd()
  gap <- mean(d$x[15:16, 1])
  kn <- gap + c(-1, 0, 1) * diff(d$x[15:16, 1]) / 4
  expect_error(rspfit(d$x, d$y, deg = 1, knots = kn),
               "the basis is singular at these `x`")
})

test_that("plncar() checks a0, b0, level, e and the intercept", {
  set.seed(1)
  W <- matrix(0, 6, 6)
  for (i in 1:5) W[i, i + 1] <- W[i + 1, i] <- 1
  y <- rpois(6, 3)
  expect_error(plncar(y, w = W, nsamp = 20, burn = 5, level = 1),
               "`level` strictly between 0 and 1")
  expect_error(plncar(y, w = W, e = 1:3, nsamp = 20, burn = 5),
               "`e` must have one exposure per count, 6")
  expect_error(k("plncar", y = y, x = matrix(2, 6, 1), w = W, nsamp = 20,
                 burn = 5, thin = 1, seed = 1, a0 = 1, b0 = 0.01,
                 level = 0.9),
               "the first column of `x` must be the intercept")
  expect_error(k("plncar", y = y, x = "a", w = W),
               "`x` must be a numeric matrix")
})
