# smxtnl(), smxtun(), smxtau(), smxloc() and smxlsm(): the input checks
# of the tunnelling and local-minima kernels (src/tnl.cpp).

dm4 <- function() {
  as.matrix(dist(matrix(c(0, 1, 3, 7, 2, 5, 1, 4), 4)))
}
cf4 <- function() matrix(c(0, 1, 3, 7, 2, 5, 1, 4), 4)

test_that("smxtnl() checks D, w, symmetry and the start", {
  D <- dm4()
  expect_error(smxtnl(D[1:3, ]), "must be square \\(at least 2 objects\\)")
  expect_error(smxtnl(D, w = -matrix(1, 4, 4)),
               "must hold finite non-negative weights")
  D2 <- D
  D2[1, 2] <- 9
  expect_error(smxtnl(D2), "`D` and `w` must be symmetric")
  expect_error(smxtnl(D, X = matrix(0, 3, 2)),
               "`X` must have one row per object")
})

test_that("smxtun() and smxtau() check their arguments", {
  D <- dm4()
  X <- cf4()
  expect_error(smxtun(D, X, maxit = 0), "`maxit` must be one whole number")
  expect_error(smxtau(D, X, X, Y = X[1:3, ]),
               "must have one row per object and the same columns")
  expect_error(smxtau(D, X, X, lambda = 5),
               "`lambda` must be one number from 1e-06 to 1")
})

test_that("smxloc() checks maxit and caps the starts", {
  D <- dm4()
  expect_error(smxloc(D, maxit = 0), "`maxit` must be one whole number")
  expect_error(smxloc(D, nstart = 1e7), "must be at most 67108864")
})

test_that("smxlsm() checks maxit and the design", {
  expect_error(smxlsm(maxit = 0), "`maxit` must be one whole number")
  expect_error(smxlsm(n = 2), "`n` must be whole numbers 3-200")
})
