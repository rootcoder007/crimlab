# The formulas of the pgsig and plmfld pages, from their definitions.

sgm <- function(x, cls, urb) {
  ru <- rbind(c(0.22, 0.20, 0, 0), c(0.16, 0.12, 0, 0),
              c(0.11, 0.08, 0.0002, -0.5), c(0.08, 0.06, 0.0015, -0.5),
              c(0.06, 0.03, 0.0003, -1), c(0.04, 0.016, 0.0003, -1))
  ur <- rbind(c(0.32, 0.24, 0.001, 0.5), c(0.32, 0.24, 0.001, 0.5),
              c(0.22, 0.20, 0, 0), c(0.16, 0.14, 0.0003, -0.5),
              c(0.11, 0.08, 0.0015, -0.5), c(0.11, 0.08, 0.0015, -0.5))
  k <- match(cls, LETTERS[1:6])
  a <- if (urb) ur[k, ] else ru[k, ]
  cy <- if (urb) 0.0004 else 0.0001
  list(sy = a[1] * x * (1 + cy * x)^-0.5, sz = a[2] * x * (1 + a[3] * x)^a[4])
}

test_that("pgsig: the Briggs fits of every class and setting", {
  x <- c(100, 1000, 5000)
  for (cl in LETTERS[1:6]) {
    for (st in c("rural", "urban")) {
      r <- pgsig(x, cl, st)
      s <- sgm(x, cl, st == "urban")
      expect_equal(r$sigmay, s$sy, tolerance = 1e-14)
      expect_equal(r$sigmaz, s$sz, tolerance = 1e-14)
    }
  }
})

test_that("briggs: flux, final rise, 2/3 law", {
  g <- 9.80616
  f <- g * 12 * 1^2 * (420 - 285) / (4 * 420)
  r <- briggs(c(100, 1000), u = 4, diam = 1, exitvel = 12, stktmp = 420,
              ambtmp = 285)
  fin <- if (f < 55) 21.425 * f^0.75 / 4 else 38.71 * f^0.6 / 4
  xf <- if (f < 55) 49 * f^(5 / 8) else 119 * f^0.4
  expect_equal(r$flux, f, tolerance = 1e-14)
  expect_equal(r$finalrise, fin, tolerance = 1e-14)
  expect_equal(r$xfinal, xf, tolerance = 1e-14)
  tr <- 1.6 * f^(1 / 3) * c(100, 1000)^(2 / 3) / 4
  expect_equal(r$rise, ifelse(c(100, 1000) >= xf, fin, pmin(tr, fin)),
               tolerance = 1e-14)
  s <- g * 0.035 / 285
  rf <- briggs(500, u = 3, diam = 1, exitvel = 12, stktmp = 420,
               ambtmp = 285, stab = "F")
  expect_equal(rf$finalrise, 2.6 * (f / (3 * s))^(1 / 3), tolerance = 1e-14)
})

test_that("gplume, gspuff and plmfld: the Gaussian forms with images", {
  vt <- function(z, h, sz, L, J) {
    jj <- if (is.null(L)) 0 else -J:J
    LL <- if (is.null(L)) 0 else L
    sum(exp(-(z - h + 2 * jj * LL)^2 / (2 * sz^2)) +
          exp(-(z + h + 2 * jj * LL)^2 / (2 * sz^2)))
  }
  rc <- rbind(c(800, 30, 2), c(2500, -60, 0), c(-5, 0, 0))
  s <- sgm(rc[, 1], "D", FALSE)
  cc <- vapply(1:2, function(i) {
    100 / (2 * pi * 4 * s$sy[i] * s$sz[i]) *
      exp(-rc[i, 2]^2 / (2 * s$sy[i]^2)) * vt(rc[i, 3], 60, s$sz[i], 150, 3)
  }, 0)
  expect_equal(gplume(100, 4, 60, rc, mixh = 150), c(cc, 0),
               tolerance = 1e-13)
  sp <- sgm(1800, "D", FALSE)
  pf <- 1000 / ((2 * pi)^1.5 * sp$sy^2 * sp$sz) *
    exp(-((1750 - 1800)^2 + 20^2) / (2 * sp$sy^2)) * vt(0, 10, sp$sz, NULL, 0)
  expect_equal(gspuff(1000, 3, 10, rbind(c(1750, 20, 0)), t = 600), pf,
               tolerance = 1e-13)
  x <- c(200, 700)
  y <- c(-40, 0, 40)
  f <- plmfld(50, 3, 20, x = x, y = y)
  g <- gplume(50, 3, 20, cbind(rep(x, 3), rep(y, each = 2), 0))
  expect_equal(f$field, matrix(g, 2, 3), tolerance = 1e-15)
})

test_that("advdif2d: one upwind step of the scheme", {
  c0 <- matrix(0, 6, 5)
  c0[3, 3] <- 1
  c0[4, 2] <- 0.5
  u <- 1
  v <- -0.5
  kx <- 0.3
  ky <- 0.2
  r <- advdif2d(c0, u = u, v = v, kx = kx, ky = ky, dx = 1, dy = 1,
                dt = 0.2, nsteps = 1)
  ax <- u * 0.2
  ay <- v * 0.2
  dxn <- kx * 0.2
  dyn <- ky * 0.2
  e <- matrix(0, 6, 5)
  for (i in 2:5) {
    for (j in 2:4) {
      cc <- c0[i, j]
      e[i, j] <- cc - ax * (cc - c0[i - 1, j]) - ay * (c0[i, j + 1] - cc) +
        dxn * (c0[i + 1, j] - 2 * cc + c0[i - 1, j]) +
        dyn * (c0[i, j + 1] - 2 * cc + c0[i, j - 1])
    }
  }
  expect_equal(unname(r$field), e, tolerance = 1e-15)
})
