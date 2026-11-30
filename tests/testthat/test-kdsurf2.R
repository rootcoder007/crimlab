# kdsurf2(): the two surfaces from the kernel sum by hand, the four
# combinations, relative densities, refusals.

k2_pts <- function() {
  set.seed(5)
  list(a = cbind(runif(30), runif(30)), b = cbind(runif(50), runif(50)))
}

test_that("kdsurf2: surfaces equal the product normal kernel sums", {
  s <- k2_pts()
  wa <- seq(0.5, 2, length.out = 30)
  r <- kdsurf2(s$a, x2 = s$b, w = wa, h = c(0.1, 0.2), nx = 7, ny = 5,
               win = c(0, 1, 0, 1), op = "diff")
  expect_s3_class(r, "kdsurf2")
  expect_equal(r$x, seq(0, 1, length.out = 7), tolerance = testthat_tolerance())
  expect_equal(r$y, seq(0, 1, length.out = 5), tolerance = testthat_tolerance())
  by <- function(p, w, u, v) {
    sum(w * dnorm(u - p[, 1], sd = 0.1) * dnorm(v - p[, 2], sd = 0.2))
  }
  for (i in c(1, 4, 7)) {
    for (j in c(1, 3, 5)) {
      a <- by(s$a, wa, r$x[i], r$y[j])
      b <- by(s$b, rep(1, 50), r$x[i], r$y[j])
      expect_equal(r$z1[i, j], a, tolerance = 1e-12)
      expect_equal(r$z2[i, j], b, tolerance = 1e-12)
      expect_equal(r$z[i, j], a - b, tolerance = 1e-12)
    }
  }
  k <- kdsurf(s$a, w = wa, h = c(0.1, 0.2), nx = 7, ny = 5,
              win = c(0, 1, 0, 1))
  expect_equal(r$z1, k$z, tolerance = 1e-12, ignore_attr = TRUE)
})

test_that("kdsurf2: ratio, log ratio, sum and relative densities", {
  s <- k2_pts()
  a <- kdsurf2(s$a, x2 = s$b, h = 0.15, nx = 6, op = "ratio")
  b <- kdsurf2(s$a, x2 = s$b, h = 0.15, nx = 6, op = "logratio",
               rel = TRUE)
  c3 <- kdsurf2(s$a, x2 = s$b, h = 0.15, nx = 6, op = "sum")
  expect_equal(a$z, a$z1 / a$z2, tolerance = 1e-12)
  expect_equal(c3$z, c3$z1 + c3$z2, tolerance = 1e-12)
  expect_equal(b$z1, a$z1 / 30, tolerance = 1e-12)
  expect_equal(b$z2, a$z2 / 50, tolerance = 1e-12)
  expect_equal(b$z, log(a$z * 50 / 30), tolerance = 1e-10)
  rx <- range(c(s$a[, 1], s$b[, 1])) + c(-1, 1) * 0.45
  expect_equal(range(a$x), rx, tolerance = 1e-12)
  expect_equal(a$h, c(0.15, 0.15))
})

test_that("kdsurf2: default bandwidth is that of kdsurf on the first set", {
  s <- k2_pts()
  r <- kdsurf2(s$a, x2 = s$b, nx = 4)
  nrd <- function(v) 1.06 * min(sd(v), IQR(v) / 1.34) * length(v)^(-0.2)
  expect_equal(r$h, c(nrd(s$a[, 1]), nrd(s$a[, 2])), tolerance = 1e-12)
  expect_equal(unname(kdsurf(s$a, nx = 4)$h), r$h, tolerance = 1e-12)
})

test_that("kdsurf2: zero denominator gives NA; refusals in words", {
  a <- cbind(c(0, 0.1, 0.2), c(0, 0.1, 0.2))
  b <- cbind(c(50, 50.1), c(50, 50.2))
  r <- kdsurf2(a, x2 = b, h = 0.05, nx = 3, win = c(0, 0.2, 0, 0.2))
  expect_true(anyNA(r$z))
  s <- k2_pts()
  expect_error(kdsurf2(s$a, x2 = s$b, op = "prod"), "one of")
  expect_error(kdsurf2(s$a, x2 = s$b, w = -seq_len(30)), "from 0")
  expect_error(kdsurf2(s$a, x2 = s$b, w = 1:3), "one weight per point")
  expect_error(kdsurf2(s$a, x2 = s$b, h = -1), "positive")
  expect_error(kdsurf2(s$a, x2 = s$b, edge = "uniform"), "needs `win`")
  expect_error(kdsurf2(s$a, x2 = s$b, nx = 1), "nx")
  expect_error(kdsurf2(s$a, x2 = s$b[1, , drop = FALSE]), "at least 2")
  expect_error(kdsurf2(cbind(rep(1, 5), 1:5), x2 = s$b), "give `h`")
})

test_that("kdsurf2: plot draws the surface", {
  s <- k2_pts()
  r <- kdsurf2(s$a, x2 = s$b, h = 0.2, nx = 8, op = "diff")
  pdf(NULL)
  on.exit(dev.off())
  expect_no_error(plot(r))
})
