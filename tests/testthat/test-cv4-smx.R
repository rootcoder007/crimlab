# smacf(), smxcmp(), smxsim(), smunf(), udscl(), asymds() and shpfit():
# the input checks of the kernels and a few rarely taken branches.

dm4 <- function() {
  as.matrix(dist(matrix(c(0, 1, 3, 7, 2, 5, 1, 4), 4)))
}

test_that("smacf() refuses a non-square or negative D", {
  D <- dm4()
  expect_error(smacf(D[1:3, ], nstart = 2),
               "must be a square matrix with two rows at least")
  D[1, 2] <- D[2, 1] <- -1
  expect_error(smacf(D, nstart = 2),
               "must hold finite non-negative dissimilarities")
})

test_that("smacf() checks the sizes of w and init", {
  D <- dm4()
  expect_error(smacf(D, w = diag(3), nstart = 2),
               "`w` must be a 4 by 4 matrix")
  expect_error(smacf(D, init = matrix(0, 3, 2), nstart = 2),
               "`init` must be a 4 by 2 matrix")
})

test_that("smacf() caps the work of the starts and the Minkowski path", {
  D <- dm4()
  expect_error(smacf(D, nstart = 1e7), "must be at most 67108864")
  expect_error(smacf(D, p = 3, ndim = 5e6),
               "squared number of points must be at most 67108864")
})

test_that("smacf() refuses weights that split the objects", {
  W <- matrix(1, 4, 4)
  W[1:2, 3:4] <- 0
  W[3:4, 1:2] <- 0
  expect_error(smacf(dm4(), w = W, nstart = 2),
               "must connect all the objects")
})

test_that("smxcmp() checks methods, shapes, weights and symmetry", {
  D <- dm4()
  expect_error(smxcmp(D, methods = "smooth,smooth"),
               "must be distinct names among smooth")
  expect_error(smxcmp(D, maxit = 0), "`maxit` must be one whole number")
  expect_error(smxcmp(D, ndim = "a"), "`ndim` must be one whole number")
  expect_error(smxcmp(D[1:3, ]), "must be square and `w` of its size")
  expect_error(smxcmp(D, w = -matrix(1, 4, 4)),
               "must hold finite non-negative weights")
  D2 <- D
  D2[1, 2] <- 9
  expect_error(smxcmp(D2), "must be symmetric")
  expect_error(smxcmp(D, nstart = c(1, 2)), "or one per method")
  expect_error(smxcmp(D, nstart = 2, ndim = 3e6, methods = "smacof"),
               "must be at most 67108864")
})

test_that("smxcmp() reads one comma-separated methods text", {
  r <- smxcmp(dm4(), methods = "smooth,smacof", nstart = 2, smooth = 2,
              maxit = 30)
  expect_identical(colnames(r$ptab), c("smooth", "smacof"))
})

test_that("smxsim() checks p, maxit, the tunnel range and the cap", {
  expect_error(smxsim(p = numeric(0)), "`p` must be numbers of at least 1")
  expect_error(smxsim(p = 3, methods = "tunnel"),
               "the tunnel method needs 1 <= `p` <= 2")
  expect_error(smxsim(maxit = 0), "`maxit` must be one whole number")
  expect_error(smxsim(n = 4, nstart = 1e7, methods = "smacof"),
               "must be at most 67108864")
})

test_that("smxsim() gives one cell per method with nbest within nstart", {
  set.seed(1)
  r <- smxsim(n = 5, nstart = 4, p = 2, methods = c("smooth", "smacof"),
              smooth = 2, maxit = 30)
  expect_identical(nrow(r$cells), 2L)
  expect_true(all(r$cells$nbest >= 0 & r$cells$nbest <= 4))
  expect_true(all(r$cells$min <= r$cells$mean))
})

test_that("smunf() refuses negative, too sparse and constant D", {
  expect_error(smunf(matrix(c(1, -1, 2, 3), 2), type = "interval"),
               "finite non-negative dissimilarities")
  expect_error(smunf(matrix(c(1, NA, NA, NA), 2), type = "interval"),
               "two observed dissimilarities at least")
  expect_error(smunf(matrix(1, 2, 2), type = "interval"),
               "must not be constant")
})

test_that("udscl() checks nstart and needs a positive weight", {
  D <- dm4()
  expect_error(udscl(D, nstart = -1), "`nstart` must be one whole number")
  expect_error(udscl(D, w = matrix(0, 4, 4)),
               "must have a positive weight off the diagonal")
})

test_that("udscl(exact = TRUE) returns an order of the objects", {
  r <- udscl(dm4(), exact = TRUE, nstart = 3)
  expect_setequal(r$order, 1:4)
  expect_true(r$stress >= 0)
})

test_that("asymds() checks maxit, missing cells and ndim", {
  D <- dm4()
  expect_error(asymds(D, maxit = 0), "`maxit` must be one whole number")
  expect_error(asymds(matrix(c(NA, NA, 1, NA), 2)),
               "NA only on the diagonal")
  expect_error(asymds(D, model = "slide", ndim = 5),
               "at most the number of objects, 4")
})

test_that("shpfit(weight = TRUE) holds the smaller weight at wmin", {
  z <- cbind(c(0, 1, 0, -1, 0.5), c(1, 0, -1, 0, 0.2) * 0.1)
  r <- shpfit(z, weight = TRUE, wmin = 0.9)
  expect_equal(min(r$w), 0.9)
  expect_equal(sum(r$w^2), 2, tolerance = 1e-12)
})
