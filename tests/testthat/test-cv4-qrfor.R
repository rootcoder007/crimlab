# qrfor(): the checks of the quantile forest kernel (src/qrfor.cpp) on
# the data, the forest settings and a kept model.

dat <- function() {
  set.seed(1)
  x <- matrix(rnorm(40), 20)
  list(x = x, y = x[, 1] + rnorm(20))
}

test_that("qrfor() checks the rows of x and the length of y", {
  d <- dat()
  expect_error(qrfor(d$x[1, , drop = FALSE], d$y[1], ntree = 5),
               "`x` must have at least two rows")
  expect_error(qrfor(d$x, d$y[1:5], ntree = 5),
               "`y` must have one value per row of `x`, 20")
})

test_that("qrfor() checks mtry, frac, imb, w and minnode", {
  d <- dat()
  q <- function(...) qrfor(d$x, d$y, ntree = 5, ...)
  expect_error(q(mtry = 3), "`mtry` must be at most the 2 columns")
  expect_error(q(frac = 0), "`frac` must be above 0")
  expect_error(q(imb = 0.5), "`imb` must be below 0.5")
  expect_error(q(frac = 0.01), "`frac` leaves too few rows in a bag")
  expect_error(q(frac = 0.05, hon = TRUE), "too few rows in a bag")
  expect_error(q(w = rep(-1, 20)), "`w` must be 20 positive finite")
  expect_error(q(minnode = 0), "`minnode` must be one whole number")
})

test_that("qrfor() caps the nodes of the forest", {
  d <- dat()
  expect_error(qrfor(d$x, d$y, ntree = 1e8),
               "the nodes of the forest must be at most")
})

test_that("the kernel refuses a broken model, an empty newx and bad tau", {
  d <- dat()
  f <- qrfor(d$x, d$y, ntree = 5)
  k <- function(...) crimlab:::.l2k("qrfor", list(...))
  m <- f$mdl
  m$val <- NULL
  expect_error(k(mdl = m, newx = d$x), "`val` must be a numeric vector")
  expect_error(k(mdl = f$mdl, newx = matrix(numeric(0), 0, 2)),
               "`newx` must be a numeric matrix")
  expect_error(k(x = d$x, y = d$y, newx = d$x, tau = 1.5, ntree = 5,
                 seed = 1, minnode = 5, frac = 1, repl = TRUE, hon = FALSE,
                 imb = 0),
               "`tau` must be strictly between 0 and 1")
})
