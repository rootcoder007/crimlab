# The remaining branches of the scaling plots (mdsplot.R) and of the shape
# and line-of-sight plots (plotshp.R): one-dimensional fits, the smoothing
# and starts pictures and the argument refusals.

test_that("MDS plots check labels and D and draw 1-D and p fits", {
  set.seed(11)
  D <- as.matrix(dist(matrix(rnorm(16), 8)))
  f <- smacf(D)
  d <- drw(plot(f, labels = LETTERS[1:8]))
  expect_identical(d$label, LETTERS[1:8])
  expect_error(drw(plot(f, labels = "a")), "one label per point \\(8\\)")
  expect_error(drw(plot(f, "shepard", D = D[1:3, 1:3])),
               "square matrix the fit was made from")
  f1 <- smacf(D, ndim = 1)
  d1 <- drw(plot(f1))
  expect_identical(d1$x, f1$coords[, 1])
  fp <- smacf(D, p = 1)
  s <- drw(plot(fp, "shepard", D = D))
  # city-block distances of the configuration (p = 1)
  expect_equal(s$dist, as.matrix(dist(fp$coords, "manhattan"))[upper.tri(D)],
               tolerance = 1e-10, ignore_attr = TRUE)
  n <- nmdsf(D)
  sc <- drw(plot(n, "scree", D = D, kmax = 2))
  expect_identical(sc$ndim, 1:2)
  expect_equal(sc$stress[2], n$stress, tolerance = 1e-8)
})

test_that("stress per point of an exact fit gives equal circles", {
  D <- as.matrix(dist(c(0, 1)))
  # a one-dimensional fit needs no `dims`, as for "config"
  p <- drw(plot(cmdsf(D, 1), "spp"))
  expect_identical(p$fpp, c(1, 1))
  expect_identical(p$fpp[1], p$fpp[2])
})

test_that("smacf: smoothing curve, surfaces and starts", {
  set.seed(12)
  D <- as.matrix(dist(matrix(rnorm(10), 5)))
  f <- smacf(D)
  g <- drw(plot(f, "smooth"))
  expect_false(is.null(g))
  expect_error(drw(plot(f, "surface")), "dissimilarities of the fit")
  expect_error(drw(plot(f, "surface", D = D[1:2, 1:2])),
               "dissimilarities of the fit")
  f1 <- smacf(D, ndim = 1)
  expect_error(drw(plot(f1, "surface", D = D)), "needs two dimensions")
  fp <- smacf(D, p = 1)
  s <- drw(plot(fp, "contour", D = D, ngrid = 7))
  expect_type(s, "list")
  expect_error(drw(plot(f, "starts")), "has one start")
  fs <- smacf(D, nstart = 3)
  st <- keeps(plot(fs, "starts"))
  expect_false(st$visible)
  expect_true(st$par)
  expect_identical(st$value, fs$starts)
})

test_that("Procrustes, GPA and INDSCAL plots: 1-D fits, config, dims", {
  X <- matrix(c(1, 2, 4, 7, 3, 5))
  Tg <- X * 2 + 1
  pr <- procrs(X, Tg)
  d <- drw(plot(pr, Tg))
  expect_identical(d$x, d$y)
  expect_identical(d$x, pr$rotated[, 1])
  g <- drw(plot(gproc(list(X, Tg, 3 * X))))
  expect_identical(nrow(g), 18L)
  set.seed(13)
  Y <- matrix(rnorm(12), 6)
  ind <- indscl(list(as.matrix(dist(Y)),
                     as.matrix(dist(Y %*% diag(c(1, 0.5))))))
  cf <- drw(plot(ind, "config"))
  expect_identical(cf$x, ind$config[, 1])
  expect_error(drw(plot(ind, dims = c(1, 3))), "two of the 2 dimensions")
})

test_that("scboot plot falls back on mean, lo and hi; mdsbt and corran", {
  set.seed(14)
  b <- scboot(matrix(rnorm(60), 12, 5) + rep(1:5, each = 12), nboot = 10)
  b0 <- b
  b0$est <- NULL
  b0$elo <- NULL
  b0$ehi <- NULL
  d <- drw(plot(b0, labels = letters[1:5]))
  expect_identical(nrow(d), 5L)
  expect_error(drw(plot(b, labels = "a")), "one label per position")
  V <- matrix(rnorm(120, rep(c(0, 1, 3, 4), each = 30)), 30)
  m <- mdsbt(V, nboot = 10)
  expect_error(drw(plot(m, dims = 1)), "two of the dimensions")
  tb <- matrix(c(8, 39, 25, 3, 13, 9, 30, 11, 2, 10, 7, 6, 39, 1, 2), 5)
  ca <- corran(tb)
  cp <- drw(plot(ca, map = "colprin"))
  expect_identical(cp$rows$x, ca$rows[, 1])
  expect_error(drw(plot(ca, dims = c(1, 9))), "two of the")
})

test_that("asymds plots: a 1-D Gower fit refuses, a 1-D slide fit draws", {
  g1 <- structure(list(coords = matrix(1:3, 3)), class = "asymds")
  expect_error(drw(plot(g1)), "no bimension")
  set.seed(1)
  x <- matrix(rnorm(12), 6)
  P2 <- as.matrix(dist(rbind(x + rep(c(0.5, 0), each = 6), x)))[1:6, 7:12]
  a1 <- asymds(P2, model = "slide", ndim = 1)
  d1 <- drw(plot(a1))
  expect_identical(d1$x, a1$coords[, 1])
  a2 <- asymds(P2, model = "slide")
  d2 <- keeps(plot(a2))
  expect_false(d2$visible)
  expect_identical(d2$value$y, a2$coords[, 2])
})

zsh <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
             c(2, -1, 10, -10, 9, -5, 7, -7, 1))

test_that("plot.shpfit draws the fitted ball, contours and surface", {
  f <- shpfit(zsh)
  k <- keeps(plot(f, zsh))
  expect_false(k$visible)
  expect_true(k$par)
  B <- k$value
  # every outline point is at the fitted radius from the centre (p = 2)
  r <- sqrt(rowSums(sweep(B, 2, f$center)^2))
  expect_equal(r, rep(f$radius, nrow(B)), tolerance = 1e-8)
  fi <- shpfit(zsh, p = Inf)
  Bi <- drw(plot(fi, zsh))
  expect_equal(max(abs(sweep(Bi, 2, fi$center))), fi$radius,
               tolerance = 1e-8)
  ct <- drw(plot(f, zsh, "contour", ngrid = 9))
  expect_type(ct, "list")
  sf <- drw(plot(f, zsh, "surface", ngrid = 9))
  expect_type(sf, "list")
  expect_error(drw(plot(f, zsh[, 1])), "two-column points")
})

test_that("plot.losord returns the ordering and marks the row used", {
  R1 <- cbind(c(20, 70, 70, 10, 30), c(40, 50, 30, 60, 20),
              c(20, 60, 60, 60, 20))
  f <- losord(R1)
  k <- keeps(plot(f))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, f)
  expect_silent(drw(plot(f, main = "x", pal = "grey")))
})
