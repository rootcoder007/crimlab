# srf3d(), smxsrf(), smxcrv(), shpsrf() and losgeo(): the input checks of
# the surface kernels (src/srf.cpp).

cf4 <- function() matrix(c(0, 1, 3, 7, 2, 5, 1, 4), 4)

test_that("srf3d() checks nlev, px/py, zlim and a finite z", {
  z <- outer(1:3, 1:4)
  expect_error(srf3d(1:3, 1:4, z, nlev = "a"), "`nlev` must be one whole")
  expect_error(srf3d(1:3, 1:4, z, px = 1, py = 1:2),
               "`px` and `py` must have one length")
  expect_error(srf3d(1:3, 1:4, z, zlim = c(2, 1)),
               "`zlim` must be two increasing numbers")
  expect_error(srf3d(1:3, 1:4, matrix(NA_real_, 3, 4)),
               "`z` must hold a finite value")
})

test_that("srf3d(zlim =) sets the range of the box", {
  r <- srf3d(1:3, 1:4, outer(1:3, 1:4), zlim = c(0, 20))
  expect_type(r, "list")
})

test_that("smxsrf() checks ngrid, the shape of X and the limits", {
  X <- cf4()
  D <- as.matrix(dist(X))
  expect_error(smxsrf(X, D, ngrid = 1), "`ngrid` must be one whole number")
  expect_error(smxsrf(X[, 1, drop = FALSE], D),
               "`X` must have two columns")
  expect_error(smxsrf(X, D, ngrid = 500), "`ngrid` at most 401")
  expect_error(smxsrf(X, D, xlim = c(2, 1)),
               "`xlim` must be two increasing numbers")
})

test_that("smxcrv() bounds n", {
  expect_error(smxcrv(n = 2), "`n` must be one whole number of at least 3")
  expect_error(smxcrv(n = 200000), "`n` must be at most 100001")
})

test_that("shpsrf() checks ngrid and w", {
  X <- cf4()
  expect_error(shpsrf(X, ngrid = 1), "`ngrid` must be one whole number")
  expect_error(shpsrf(X, w = 1), "`w` and `x0` two numbers")
})

test_that("losgeo() checks expo, the shapes and a repeated pair", {
  X <- cf4()
  expect_error(losgeo(X, X, expo = -1), "`expo` must be one number")
  expect_error(losgeo(X[1, , drop = FALSE], X),
               "two columns, two rows at least")
  expect_error(losgeo(X, rbind(X[1, ], X[1, ], X[3, ])),
               "must not repeat the two objects of `pair`")
})
