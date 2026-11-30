# Surfaces, comparisons and simulations of Groenen, Heiser and Meulman
# (1999), Van Deun and Groenen (2005) and Rabinowitz (1976): srf3d(),
# smxsrf(), smxcrv(), shpsrf(), smxcmp(), smxsim(), losgeo(), shpnr(),
# shpsim().

gx <- c(0, 0.5, 1, 1.5)
gy <- c(0, 1, 2)

test_that("srf3d projects, orders and shades as documented", {
  z <- outer(gx, gy, function(a, b) a^2 + b)
  s <- srf3d(gx, gy, z, theta = 30, phi = 20, expand = 0.5, floor = 0.5)
  expect_no_error(drw(plot(s)))
  expect_length(s$fs, (length(gx) - 1) * (length(gy) - 1))
  # the corners of a facet from the formula of the help
  z0 <- min(z) - 0.5 * diff(range(z))
  pr <- function(x, y, h) {
    u <- 2 * x / 1.5 - 1
    v <- 2 * y / 2 - 1
    w <- 0.5 * (2 * (h - z0) / (max(z) - z0) - 1)
    th <- 30 * pi / 180
    ph <- 20 * pi / 180
    a <- u * cos(th) - v * sin(th)
    b <- u * sin(th) + v * cos(th)
    c(a, w * cos(ph) + b * sin(ph), -b * cos(ph) + w * sin(ph))
  }
  P <- t(mapply(pr, rep(gx[1:3], 2), rep(gy[1:2], each = 3),
                z[cbind(rep(1:3, 2), rep(1:2, each = 3))]))
  expect_true(any(abs(s$fx - P[1, 1]) < 1e-12 & abs(s$fy - P[1, 2]) < 1e-12))
  expect_true(all(s$fs > 0 & s$fs <= 1))
  # a flat surface: every facet has the shade 0.2 + 0.8 sin(phi + lphi)
  f <- srf3d(gx, gy, matrix(1, 4, 3), phi = 25, lphi = 20)
  expect_equal(f$fs, rep(0.2 + 0.8 * sin(45 * pi / 180), 6),
               tolerance = 1e-12)
  expect_equal(unique(srf3d(gx, gy, z, shade = FALSE)$fs), 1,
      tolerance = testthat_tolerance())
  expect_length(srf3d(gx, gy, z)$bf, 12)
  expect_length(srf3d(gx, gy, z, box = FALSE)$bf, 7)
  # the contour of z = x at 0.75: segments at x = 0.75 only
  c1 <- srf3d(gx, gy, outer(gx, gy, function(a, b) a + 0 * b),
              levels = 0.75)
  expect_equal(unique(round(c1$cx, 12)), 0.75)
  expect_length(c1$cx, 2 * (length(gy) - 1) * 1)
  expect_error(srf3d(gx, gy, matrix(1, 3, 3)), "rows")
  expect_error(srf3d(rev(gx), gy, z), "increase")
})

X4 <- rbind(c(0, 0), c(5, 0), c(2, -1), c(3, 1))
D4 <- matrix(0, 4, 4)
D4[4, 1:3] <- D4[1:3, 4] <- c(5, 3, 2)

test_that("smxsrf is the paper's sigma(x41, x42) (p. 227) and its smoothing", {
  s <- smxsrf(X4, D4, k = 4, eps = c(0, 2), xlim = c(-2, 8),
              ylim = c(-4, 4), ngrid = 6)
  hs <- function(t, e) ifelse(abs(t) < e, t^2 / (2 * e) + e / 2, abs(t))
  ref <- function(a, b, e) {
    d <- function(c1, c2) sqrt(hs(a - c1, e)^2 + hs(b - c2, e)^2)
    (5 - d(0, 0))^2 + (3 - d(5, 0))^2 + (2 - d(2, -1))^2
  }
  for (m in 1:2) {
    e <- c(0, 2)[m]
    expect_equal(s$z[, , m], outer(s$x, s$y, ref, e = e), tolerance = 1e-12)
  }
  r <- smxsrf(X4, D4, k = 4, xlim = c(-2, 8), ylim = c(-4, 4), ngrid = 6,
              root = TRUE)
  expect_equal(r$z[, , 1], sqrt(s$z[, , 1]), tolerance = 1e-12)
  j <- smxsrf(X4, D4, k = 4, j = 1, xlim = c(-2, 8), ylim = c(-4, 4),
              ngrid = 6)
  expect_equal(j$z[, , 1], outer(j$x, j$y, function(a, b) {
    (5 - sqrt(a^2 + b^2))^2
  }), tolerance = 1e-12)
  # full: all pairs; the constant pairs add their stress
  f <- smxsrf(X4, D4, k = 4, xlim = c(-2, 8), ylim = c(-4, 4), ngrid = 6,
              full = TRUE)
  cst <- sum((D4[1:3, 1:3] - as.matrix(dist(X4[1:3, ])))[upper.tri(diag(3))]^2)
  expect_equal(f$z[, , 1], s$z[, , 1] + cst, tolerance = 1e-12)
  expect_error(smxsrf(X4, D4, k = 5), "rows")
})

test_that("smxcrv gives eqs. 3 and 5 and labels touching the curves", {
  e <- 2
  r <- smxcrv(eps = e, n = 101)
  t <- r$t
  expect_equal(r$g, ifelse(abs(t) < e, t^2 * (3 * e - abs(t)) / (3 * e^2) +
                             e / 3, abs(t)), tolerance = 1e-14)
  expect_equal(r$h, ifelse(abs(t) < e, t^2 / (2 * e) + e / 2, abs(t)),
               tolerance = 1e-14)
  gm <- 0.692258 * e
  expect_equal(r$gamma, gm, tolerance = testthat_tolerance())
  expect_equal(r$hg, ifelse(abs(t) < gm, t^2 / (2 * gm) + gm / 2, abs(t)),
               tolerance = 1e-14)
  # eq. 6: tau(gamma) is smallest near .6922 e
  tau <- function(c) {
    stats::integrate(function(u) {
      (ifelse(u < c * e, u^2 / (2 * c * e) + c * e / 2, u) -
         (u^2 * (3 * e - u) / (3 * e^2) + e / 3))^2
    }, 0, e)$value
  }
  expect_equal(stats::optimize(tau, c(0.3, 1))$minimum, 0.692258,
               tolerance = 1e-4)
  # each arrow ends on its curve (the shaft's second point)
  tip <- r$sx[seq(2, length(r$sx), by = 6)]
  y <- r$sy[seq(2, length(r$sy), by = 6)]
  f <- list(function(u) {
    ifelse(abs(u) < e, u^2 * (3 * e - abs(u)) / (3 * e^2) + e / 3, abs(u))
  },
            function(u) ifelse(abs(u) < e, u^2 / (2 * e) + e / 2, abs(u)),
            abs)
  expect_equal(y[c(1, 2, 3)], c(f[[1]](tip[1]), f[[2]](tip[2]), abs(tip[3])),
               tolerance = 1e-12)
})

Z9 <- cbind(c(-9, -11, 2, -1, 4, 9, 7, 7, 10),
            c(2, -1, 10, -10, 9, -5, 7, -7, 1))

test_that("shpsrf is L / n and its majoriser touches at x0 from above", {
  for (p in c(1, 1.5, 2, 3, Inf)) {
    r <- shpsrf(Z9, p = p, xlim = c(-4, 8), ylim = c(-6, 6), ngrid = 7,
                x0 = c(2, 0))
    L <- outer(r$x, r$y, Vectorize(function(a, b) {
      u <- abs(cbind(a - Z9[, 1], b - Z9[, 2]))
      d <- if (is.infinite(p)) pmax(u[, 1], u[, 2]) else rowSums(u^p)^(1 / p)
      mean((d - mean(d))^2)
    }))
    expect_equal(r$z, L, tolerance = 1e-10)
    expect_true(all(r$z2 >= r$z - 1e-9 * max(abs(r$z))))
    expect_equal(r$z2[4, 4], r$z[4, 4], tolerance = 1e-10)
  }
})

test_that("smacf's bound and relaxed updates keep the descent", {
  set.seed(11)
  Y <- matrix(rnorm(24), 12)
  D <- as.matrix(dist(Y)) + abs(rnorm(144, sd = 0.05))
  D <- (D + t(D)) / 2
  diag(D) <- 0
  a <- smacf(D, p = 1, maxit = 3000, tol = 1e-12, init = Y)
  # the exact solution is a fixed point of the bound update too
  b <- smacf(D, p = 1, maxit = 200, tol = 1e-13, init = a$coords, upd = "bound")
  r <- smacf(D, p = 1, maxit = 3000, tol = 1e-12, init = Y, relax = TRUE)
  expect_lte(b$stress, a$stress + 1e-10)
  expect_equal(b$stress, a$stress, tolerance = 1e-6)
  expect_lte(r$stress, a$stress + 1e-8)
  # one bound step never raises stress (their eq. 21 majorises)
  s0 <- smacf(D, p = 3, maxit = 1, init = Y, upd = "bound")$stress
  s1 <- smacf(D, p = 3, maxit = 2, init = Y, upd = "bound")$stress
  expect_lte(s1, s0 + 1e-12)
  # auto takes the bound update only above 50 objects
  expect_identical(smacf(D, p = 1, maxit = 50, init = Y, upd = "auto")$stress,
                   smacf(D, p = 1, maxit = 50, init = Y)$stress)
  e <- smacf(D, p = 1, smooth = 3, eps0 = 0.5)
  expect_equal(e$eps0, 0.5)
  expect_error(smacf(D, upd = "fast"), "upd")
})

test_that("smxcmp reports stress-1 and the paper's table shape", {
  set.seed(5)
  X <- matrix(runif(20), 10)
  D <- as.matrix(dist(X, method = "manhattan"))
  r <- smxcmp(D, p = 1, nstart = 6, smooth = 10, seed = 3)
  expect_equal(dim(r$stress), c(6L, 3L), tolerance = testthat_tolerance())
  expect_identical(r$methods, c("smooth", "smacof", "kyst"))
  expect_equal(r$mean, colMeans(r$stress), tolerance = 1e-14)
  expect_equal(r$sd, apply(r$stress, 2, stats::sd), tolerance = 1e-12)
  expect_equal(r$min, apply(r$stress, 2, min), tolerance = testthat_tolerance())
  expect_equal(r$nbest, colSums(r$stress <= r$best + 1e-4),
      tolerance = testthat_tolerance())
  bx <- apply(r$stress, 2, function(v) grDevices::boxplot.stats(v)$stats)
  expect_equal(r$box, bx, tolerance = 1e-14)
  # error-free city-block data (their section 5.1): smoothing reaches the
  # lowest stress at least as often as plain SMACOF from the same starts
  expect_gte(r$nbest[1], r$nbest[2])
  # stress-1 of a configuration, from its definition
  s <- smacf(D, p = 1, init = X, maxit = 2000, tol = 1e-12)
  d <- as.matrix(dist(s$coords, method = "manhattan"))[upper.tri(D)]
  dl <- D[upper.tri(D)]
  expect_lt(sqrt(max(0, 1 - sum(dl * d)^2 / (sum(d^2) * sum(dl^2)))), 1e-4)
  expect_error(smxcmp(D, p = 3, methods = "tunnel"), "tunnel method")
})

test_that("smxsim follows the design and summarises each cell", {
  s <- smxsim(n = 6, ndim = 2, p = c(1, 2), err = c(0, 0.15), nstart = 4,
              smooth = 4, seed = 9)
  expect_equal(nrow(s$cells), 2 * 2 * 3, tolerance = testthat_tolerance())
  expect_setequal(unique(s$cells$err), c(0, 0.15))
  for (i in seq_len(nrow(s$cells))) {
    v <- s$starts$stress[s$starts$cell == i]
    expect_length(v, 4)
    expect_equal(s$cells$mean[i], mean(v), tolerance = 1e-14)
    expect_equal(s$box[, i], grDevices::boxplot.stats(v)$stats,
                 tolerance = 1e-14)
  }
  # error-free distances have a zero-stress solution, reached by some start
  expect_lt(min(s$cells$min[s$cells$err == 0]), 1e-3)
})

test_that("losgeo: the line of sight attains the pair's distance", {
  V <- rbind(c(-2, 0), c(3, 0), c(0, 0), c(0, 2), c(1, -1))
  C <- rbind(c(-1, 0), c(1, 0), c(0, 1))
  g <- losgeo(V, C, pair = c(1, 2))
  expect_equal(g$dab, 2, tolerance = testthat_tolerance())
  expect_equal(max(g$dif), 2, tolerance = testthat_tolerance())
  expect_equal(min(g$sum), 2, tolerance = testthat_tolerance())
  expect_equal(g$imax, 1L, tolerance = testthat_tolerance())
  expect_equal(g$imin, 3L, tolerance = testthat_tolerance())
  expect_true(all(g$dif <= g$dab + 1e-12))
  expect_true(all(g$sum >= g$dab - 1e-12))
  expect_equal(g$dtrue, c(2, sqrt(2), sqrt(2)),
      tolerance = testthat_tolerance())
  B <- losord(as.matrix(g$R))$diss
  expect_equal(g$diss, B[upper.tri(B)], tolerance = testthat_tolerance())
  expect_error(losgeo(V, C, pair = c(1, 1)), "pair")
})

test_that("shpnr: both methods reach the minimum of Table 2 near the optimum", {
  r <- shpnr(Z9, step = 10, nstart = 40, seed = 2)
  f <- shpfit(Z9)
  expect_equal(r$center, f$center, tolerance = 1e-6)
  # their Table 2: min fit 0.19883320109211 for both algorithms
  expect_equal(r$table$minfit, rep(0.19883320109211, 2), tolerance = 1e-9)
  expect_lt(max(r$table$range), 1e-6)
  # the grid figure: majorisation reaches the minimum from every start
  expect_lt(max(abs(r$zmaj - 0.19883320109211)), 1e-4)
})

test_that("shpsim: the analysis of variance adds up and matches lm()", {
  s <- shpsim(n = c(3, 6), err = c(0, 0.05), angle = c(90, 360), nrep = 4,
              seed = 1)
  ru <- s$runs
  expect_equal(nrow(ru), 2 * 2 * 2 * 4, tolerance = testthat_tolerance())
  tb <- s$table
  expect_equal(sum(tb$SS[1:8]), tb$SS[9], tolerance = 1e-10)
  y <- log(ru$dist)
  a <- stats::anova(stats::lm(y ~ factor(err) * factor(angle) * factor(n),
                              data = ru))
  expect_equal(tb$SS[c(1, 2, 3, 4, 5, 6, 7, 8)],
               unname(a[["Sum Sq"]][c(1, 2, 3, 4, 5, 6, 7, 8)]),
               tolerance = 1e-9)
  # n random: e against e x n, a against a x n
  expect_equal(tb$F[1], tb$MS[1] / tb$MS[5], tolerance = 1e-12)
  expect_equal(tb$F[2], tb$MS[2] / tb$MS[6], tolerance = 1e-12)
  expect_equal(tb$effect[1], tb$SS[1] / tb$SS[9], tolerance = 1e-12)
})

test_that("the plots draw the core geometry", {
  f <- tempfile(fileext = ".png")
  grDevices::png(f)
  on.exit({
    grDevices::dev.off()
    unlink(f)
  })
  expect_silent(plot(smxsrf(X4, D4, k = 4, eps = c(2, 5), ngrid = 11,
                            root = TRUE)))
  expect_silent(plot(smxsrf(X4, D4, k = 4, ngrid = 11), type = "contour"))
  expect_silent(plot(smxcrv()))
  expect_silent(plot(shpsrf(Z9, ngrid = 11, x0 = c(2, 0))))
  expect_silent(plot(shpsrf(Z9, ngrid = 11), type = "contour"))
  expect_silent(plot(losgeo(rbind(c(-2, 0), c(3, 0), c(0, 2)),
                            rbind(c(-1, 0), c(1, 0), c(0, 1)))))
  fit <- smacf(as.matrix(dist(X4)), nstart = 3)
  expect_silent(plot(fit, "surface", D = as.matrix(dist(X4)), k = 4,
                     eps = c(0, 1), ngrid = 9))
})
