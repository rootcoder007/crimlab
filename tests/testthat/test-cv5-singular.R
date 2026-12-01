# The SMACOF update of the tunnelling and local-minima kernels (src/tnl.cpp)
# solves a system whose matrix is the weighted Laplacian of the observed
# pairs plus 11'/n. When the missing dissimilarities split the objects into
# two groups that no pair joins, that Laplacian has a second zero
# eigenvalue: the system is singular in exact arithmetic, and the solver's
# relative pivot test (1e-14) refuses it on every platform.

dsplit <- function() {
  # objects 1-2 and 3-4: no dissimilarity joins the two pairs
  matrix(c(0, 1, NA, NA,
           1, 0, NA, NA,
           NA, NA, 0, 1,
           NA, NA, 1, 0), 4)
}
msg <- "an iteration failed \\(a singular system\\)"

test_that("smxtnl() refuses objects that no dissimilarity connects", {
  expect_error(smxtnl(dsplit(), ndim = 1, ntun = 2), msg)
  # the same split by zero weights on a complete table
  D <- matrix(1, 4, 4)
  diag(D) <- 0
  w <- matrix(1, 4, 4)
  w[1:2, 3:4] <- 0
  w[3:4, 1:2] <- 0
  expect_error(smxtnl(D, ndim = 1, ntun = 2, w = w), msg)
})

test_that("smxtun() refuses objects that no dissimilarity connects", {
  expect_error(smxtun(dsplit(), X = matrix(c(0, 1, 5, 6), 4)), msg)
})

test_that("smxtau() with a start Y refuses split objects", {
  X <- matrix(c(0, 1, 5, 6), 4)
  Xs <- matrix(c(0, 1, 6, 5), 4)
  expect_error(
    smxtau(dsplit(), X = X, Xs = Xs, Y = matrix(c(0.5, 1, 5, 6), 4)),
    msg
  )
})

test_that("smxloc() refuses objects that no dissimilarity connects", {
  expect_error(smxloc(dsplit(), ndim = 1, nstart = 3), msg)
})

test_that("smxcmp() refuses objects that zero weights split", {
  D <- matrix(1, 4, 4)
  diag(D) <- 0
  w <- matrix(1, 4, 4)
  w[1:2, 3:4] <- 0
  w[3:4, 1:2] <- 0
  for (m in c("smacof", "tunnel", "smooth")) {
    expect_error(smxcmp(D, ndim = 1, nstart = 2, w = w, methods = m), msg)
  }
})
