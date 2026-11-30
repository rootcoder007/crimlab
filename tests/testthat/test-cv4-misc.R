# mlsmu(), indscl(), ssinf(), mgwreg() and the rfijv kernel: checks and
# rare branches of the svt, ssinf, mgw and rfijv kernels.

test_that("mlsmu() refuses a stimulus with no observed dissimilarity", {
  set.seed(1)
  D <- matrix(runif(12, 1, 5), 3)
  D[, 2] <- NA
  expect_error(mlsmu(D), "`D` column 2 \\(a stimulus\\) has no observed")
})

test_that("indscl() refuses missing values and too large an ndim", {
  set.seed(1)
  D1 <- as.matrix(dist(matrix(rnorm(8), 4)))
  D2 <- D1
  D2[1, 2] <- D2[2, 1] <- NA
  expect_error(indscl(list(D1, D2)), "finite numbers with no missing values")
  expect_error(indscl(list(D1, D1), ndim = 3),
               "fewer than `ndim` = 3 positive eigenvalues")
})

test_that("ssinf() checks level, crit and seed", {
  set.seed(1)
  x <- matrix(rnorm(120), 40)
  y <- x[, 1] + rnorm(40)
  expect_error(ssinf(x, y, level = 1), "`level` must be a number between")
  k <- function(...) {
    a <- list(x = x, y = y, frac = 0.5, crit = "aic", level = 0.9, seed = 1)
    m <- list(...)
    a[names(m)] <- m
    crimlab:::.sv("ssinf", a)
  }
  expect_error(k(crit = "x"), "`crit` must be \"aic\" or \"bic\"")
  expect_error(k(seed = -1), "`seed` must be one whole number")
})

test_that("mgwreg() checks the size and collinearity of x", {
  set.seed(1)
  x <- matrix(rnorm(120), 40)
  y <- x[, 1] + rnorm(40)
  u <- runif(40)
  v <- runif(40)
  expect_error(mgwreg(y[1:4], x[1:4, ], u[1:4], v[1:4]),
               "at least 7 observations are needed for 4 columns")
  expect_error(mgwreg(y, cbind(x, x[, 1]), u, v),
               "the columns of `x` are collinear")
})

test_that("mgwreg() warns when the backfitting stops at maxit", {
  set.seed(1)
  x <- matrix(rnorm(120), 40)
  y <- x[, 1] + rnorm(40)
  expect_warning(r <- mgwreg(y, x, runif(40), runif(40), maxit = 1),
                 "did not converge in 1 rounds")
  # columns without names are called x1, x2, ...
  expect_identical(names(r$bw), c("(Intercept)", "x1", "x2", "x3"))
})

test_that("the rfijv kernel checks seed, shapes and the bag size", {
  set.seed(1)
  x <- matrix(rnorm(120), 40)
  y <- x[, 1] + rnorm(40)
  rf <- function(...) {
    a <- list(x = x, y = y, newx = x, ntree = 5, mtry = 2, minnode = 5,
              frac = 1, repl = TRUE, hon = FALSE, imb = 0, seed = 7)
    m <- list(...)
    a[names(m)] <- m
    crimlab:::.sv("rfijv", a)
  }
  expect_error(rf(seed = 1.5), "`seed` must be one whole number from 0")
  expect_error(rf(mtry = 9), "`mtry` at most 3")
  expect_error(rf(frac = 1, repl = FALSE), "`frac` leaves too few rows")
  expect_error(rf(ntree = 0), "`ntree` must be one whole number")
})
