# corran(), webip(), vecunf() and addcst(): the input checks of the
# kernels and the degenerate tables they refuse.

test_that("corran() refuses small, zero-column and independent tables", {
  expect_error(corran(matrix(1:3, 1)),
               "two rows and two columns at least")
  expect_error(corran(matrix(c(1, 2, 0, 0, 3, 4), 2)),
               "column 2 is all zero")
  expect_error(corran(matrix(c(1, 2, 2, 4), 2)),
               "independent rows and columns exactly")
})

test_that("webip() checks X, D and mass", {
  X <- matrix(c(1, 2, 3, 4, 0, 1, 1, 0), 4)
  D <- as.matrix(dist(X))
  expect_error(webip(X, D, maxit = 0), "`maxit` must be one whole number")
  expect_error(webip(X[1:2, ], D[1:2, 1:2]), "three rows \\(cases\\)")
  Dn <- D
  Dn[1, 2] <- -1
  expect_error(webip(X, Dn), "finite non-negative dissimilarities")
  expect_error(webip(X, D, mass = 1:3), "`mass` must be NULL or 4")
  expect_error(webip(X, D, mass = c(-1, 1, 1, 1)),
               "`mass` must hold non-negative numbers")
  expect_error(webip(X, D, mass = rep(0, 4)), "must not be all zero")
  expect_error(webip(X, D * 0), "`D` must not be all zero")
})

test_that("vecunf() checks P, xs and the unit vectors", {
  P <- matrix(c(1, 2, 3, 4, 2, 1, 4, 3, 5, 1, 2, 0), 4)
  expect_error(vecunf(P, maxit = 0), "`maxit` must be one whole number")
  expect_error(vecunf(P[1, , drop = FALSE]), "two rows \\(objects\\)")
  expect_error(vecunf(P * 0), "no preference to show")
  expect_error(vecunf(matrix(1, 4, 3), ctr = TRUE), "after centring")
  expect_error(vecunf(P, xs = cbind(1:4, 2 * (1:4))),
               "columns that are not collinear")
  expect_error(vecunf(cbind(c(2, 0, 0, 0), c(0, 1, 0, 0)), ndim = 1,
                      unit = TRUE),
               "column 2 of `P` has no part in the first 1 dimensions")
})

test_that("addcst() doubles its bracket past max D when c* is larger", {
  # three points 10 apart and a fourth at 0 from each: Euclidean once the
  # fourth is the centre of the triangle, c = 10 / (sqrt(3) - 1) > 10
  D <- matrix(10, 4, 4)
  D[4, ] <- D[, 4] <- 0
  diag(D) <- 0
  r <- addcst(D)
  expect_equal(r$c, 10 / (sqrt(3) - 1), tolerance = 1e-8)
  expect_false(r$floor)
  expect_true(min(r$ev) > -1e-8)
})

test_that("addcst(type = \"ma\") checks maxit", {
  D <- as.matrix(dist(matrix(c(0, 1, 3, 7, 2, 5, 1, 4, 2, 2), 5)))
  expect_error(addcst(D, type = "ma", maxit = 0),
               "`maxit` must be one whole number")
})
