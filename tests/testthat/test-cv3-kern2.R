set.seed(21)
nx <- cbind(a = rnorm(40), b = rnorm(40))
ny <- nx[, 1L] - nx[, 2L] + rnorm(40, sd = 0.3)
nn <- suppressWarnings(dnnfit(nx, ny, size = 2, maxit = 20))

test_that("a kept network checks its layers and classes", {
  m <- nn
  m$port$dims <- c(3, 2, 1)
  expect_error(predict(m, nx[1:2, ]), "`mdl\\$dims` must start at the 2")
  m <- nn
  m$port$fam <- "binomial"
  expect_error(predict(m, nx[1:2, ]),
               "`mdl\\$lev` must name the classes of the output units")
  m <- nn
  m$port$act <- "tanh"
  expect_error(predict(m, nx[1:2, ]), "`act`")
})

test_that("dnnfit refuses weights at which the loss is not finite", {
  w <- rep(1e300, 2 * 3 + 3)
  expect_error(dnnfit(nx, ny * 1e300, size = 2, wts = w, maxit = 5),
               "the objective is not finite at the starting weights")
})

test_that("dnnfit predicts new rows while it fits", {
  f <- suppressWarnings(dnnfit(nx, ny, size = 2, maxit = 20,
                                newx = nx[1:3, ]))
  expect_equal(f$pred, predict(f, nx[1:3, ]), tolerance = 1e-12)
})

test_that("adlas wants a positive smallest-lambda ratio", {
  x <- matrix(rnorm(60), 20)
  y <- x[, 1L] + rnorm(20)
  expect_error(adlas(x, y, lmr = 0), "`lmr` must be above 0")
  expect_error(adlas(x, y, lmr = 2), "`lmr`")
})

test_that("clgt checks the level, the attributes and collinearity", {
  d <- data.frame(case = rep(1:4, each = 3), y = rep(c(1, 0, 0), 4),
                  p = c(1, 2, 3, 2, 1, 3, 1, 3, 2, 3, 2, 1),
                  q = c(0, 1, 1, 1, 0, 0, 1, 0, 1, 0, 0, 1))
  expect_error(clgt(d, "y", c("p", "q"), "case", level = 1),
               "`level` must lie strictly between 0 and 1")
  expect_error(clgt(d, "y", c("p", "q"), "case", level = 2), "`level`")
  expect_error(clgt(d[1L, ], "y", "p", "case"),
               "`x` must have a column and at least two rows")
  d$p2 <- 2 * d$p
  expect_error(clgt(d, "y", c("p", "p2"), "case"), "singular")
})

test_that("lossim and losjnt refuse impossible sizes and groups", {
  expect_error(lossim(nind = 20, nobj = 3, ndim = 3),
               "`ndim` must be below `nobj`")
  set.seed(7)
  C <- cbind(cos(1:6), sin(1:6)) * 2
  V <- matrix(rnorm(40), 20)
  D <- sqrt(outer(V[, 1], C[, 1], "-")^2 + outer(V[, 2], C[, 2], "-")^2)
  R <- round(100 - 25 * D + matrix(rnorm(120, 0, 5), 20))
  expect_error(losjnt(R, grp = rep(0:1, 10)),
               "`grp` must hold group numbers from 1 or NA")
  expect_error(losjnt(R, expo = 500), "`expo`")
})

test_that("grfsim draws a Gaussian field and refuses near-coincident points", {
  v <- list(model = "gaussian", nugget = 0, psill = 1, range = 2)
  x <- cbind(c(0, 1, 2, 3), c(0, 1, 0, 1))
  g <- grfsim(x, v = c(1, 2, 1.5, 3), at = cbind(1.5, 0.5), vgm = v,
              nsim = 3)
  expect_identical(dim(g$at), c(1L, 2L))
  # points this close make the Gaussian covariance numerically singular
  w <- list(model = "gaussian", nugget = 0, psill = 1, range = 100)
  expect_error(grfsim(cbind(c(0, 1e-3, 2e-3, 3e-3), 0), v = 1:4,
                      at = cbind(1, 1), vgm = w),
               "not positive definite: coincident points need a nugget")
})
