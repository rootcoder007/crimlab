# The count and choice regression kernels of src/rsfk.cpp called as the
# R front ends call them, with the arguments the front ends never pass:
# the kernels' own checks of shapes, codes and bounds.

k <- function(fn, ...) crimlab:::.sv(fn, list(...), "list")
x1 <- matrix(1, 4, 1)
y4 <- c(0, 1, 2, 3)

test_that("the count kernels check maxit and the number of groups", {
  expect_error(k("rszi", y = y4, x = x1, z = x1, off = rep(0, 4), nb = FALSE,
                 hu = FALSE, maxit = 0),
               "`maxit` must be one whole number of at least 1")
  expect_error(k("rscm", y = y4, x = x1, z = x1, off = rep(0, 4), maxit = 0),
               "`maxit` must be one whole number of at least 1")
  expect_error(k("rsnm", y = y4, x = x1, off = rep(0, 4), ex = rep(1, 4),
                 k = 1, nstart = 1, seed = 1, maxit = 10),
               "`k` must be one whole number of at least 2")
})

test_that("the nested logit kernel checks maxit, codes and the base", {
  yi <- c(1, 2, 1, 2)
  expect_error(k("rsnl", yi = yi, x = x1, r = 1, id = c(1, 2), m = 2,
                 maxit = 0),
               "`maxit` must be one whole number of at least 1")
  expect_error(k("rsnl", yi = c(1, 3, 1, 2), x = x1, r = 1, id = c(1, 2),
                 m = 2, maxit = 10),
               "`yi` must hold codes from 1 to 2")
  expect_error(k("rsnl", yi = yi, x = x1, r = 3, id = c(1, 2), m = 2,
                 maxit = 10),
               "`r`, `fr` and `lid` must match the categories and nests")
})

test_that("the mixed logit kernel checks maxit, codes, the base and draws", {
  yi <- c(1, 2, 1, 2)
  a <- function(...) {
    d <- list(yi = yi, x = x1, jj = 2, r = 1, rc = 1, ln = 0, ndraw = 10,
              maxit = 10)
    m <- list(...)
    d[names(m)] <- m
    do.call(k, c("rsmx", d))
  }
  expect_error(a(maxit = 0), "`maxit` must be one whole number")
  expect_error(a(rc = 2), "`rc` must hold codes from 1 to 1")
  expect_error(a(r = 3), "`r` and `ln` must match the categories and `rc`")
  expect_error(a(ndraw = 2e9), "the draws must be at most 1000000000")
})

test_that("the extreme value kernel needs two values and flags constants", {
  expect_error(k("rsgp", y = 1, type = 0L), "`y` must have at least 2")
  expect_identical(k("rsgp", y = rep(2, 6), type = 1L)$st, 4L)
})
