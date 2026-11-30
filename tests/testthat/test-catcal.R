# catcal(): the calibration regression by hand on four rows, the
# formulas written out, grf's values (ref/catcal.txt), and the refusals.

test_that("catcal: four rows by hand", {
  # d - e = (.5, -.5, .5, -.5); tau = (1, 1, 3, 3), mean 2: a = (1, -1,
  # 1, -1), b = (-.5, .5, .5, -.5), orthogonal; r = (1, -1, 3, -1):
  # alpha = 6 / 4, beta = 1 / 1; residuals (0, 0, 1, 1), leverages 1/2;
  # HC3 = diag(1/4, 1) [8 4; 4 2] diag(1/4, 1) = [0.5 1; 1 2]
  r <- catcal(c(1, -1, 3, -1), c(1, 0, 1, 0), c(1, 1, 3, 3), m = 0,
              ps = 0.5)
  expect_s3_class(r, "catcal")
  expect_identical(r$coef$term, c("mean", "dif"))
  expect_equal(r$coef$est, c(1.5, 1), tolerance = 1e-13)
  expect_equal(unname(r$vcov), matrix(c(0.5, 1, 1, 2), 2),
               tolerance = 1e-13)
  expect_equal(r$coef$t, c(1.5 / sqrt(0.5), 1 / sqrt(2)),
               tolerance = 1e-13)
  expect_equal(r$coef$p, pt(-c(1.5 / sqrt(0.5), 1 / sqrt(2)), 2),
               tolerance = 1e-13)
  expect_equal(r$coef$lo, c(1.5, 1) - qt(0.975, 2) * sqrt(c(0.5, 2)),
               tolerance = 1e-13)
  expect_identical(r$tbar, 2)
  expect_identical(r$df, 2L)
  # m from the arm regressions: e m1 + (1 - e) m0
  r2 <- catcal(c(1, -1, 3, -1) + 1, c(1, 0, 1, 0), c(1, 1, 3, 3),
               ps = 0.5, m1 = 1.5, m0 = 0.5)
  expect_equal(r2$coef, r$coef, tolerance = testthat_tolerance())
})

test_that("catcal: the formulas written out and grf", {
  set.seed(6)
  n <- 300
  x <- matrix(rnorm(n * 3), n)
  ps <- plogis(x[, 1] / 2)
  d <- rbinom(n, 1, ps)
  y <- x[, 2] + d * (1 + x[, 1]) + rnorm(n)
  tau <- 1 + x[, 1] + rnorm(n, sd = 0.5)
  m <- x[, 2] + ps * (1 + x[, 1])
  r <- catcal(y, d, tau, m = m, ps = ps, level = 0.9)
  z <- cbind(mean(tau) * (d - ps), (tau - mean(tau)) * (d - ps))
  b <- solve(crossprod(z), crossprod(z, y - m))
  u <- as.vector(y - m - z %*% b)
  h <- diag(z %*% solve(crossprod(z)) %*% t(z))
  v <- solve(crossprod(z)) %*% crossprod(z * (u / (1 - h))) %*%
    solve(crossprod(z))
  expect_equal(r$coef$est, as.vector(b), tolerance = 1e-10)
  expect_equal(unname(r$vcov), v, tolerance = 1e-10)
  tv <- as.vector(b) / sqrt(diag(v))
  expect_equal(r$coef$p, 1 - pt(tv, n - 2), tolerance = 1e-10)
  expect_equal(r$coef$hi, as.vector(b) + qt(0.95, n - 2) * sqrt(diag(v)),
               tolerance = 1e-10)
  # true effects: both coefficients near 1; noise: differential near 0
  expect_lt(abs(r$coef$est[1] - 1), 4 * r$coef$se[1])
  expect_lt(abs(r$coef$est[2] - 1), 4 * r$coef$se[2])
  set.seed(7)
  rn <- catcal(y, d, rnorm(n, 1), m = m, ps = ps)
  expect_lt(abs(rn$coef$est[2]), 4 * rn$coef$se[2])
  o <- sample(n)
  expect_equal(catcal(y[o], d[o], tau[o], m = m[o], ps = ps[o],
                      level = 0.9)$coef, r$coef, tolerance = 1e-10)
  # a causal_forest() of grf (200 trees, seed 1) with its
  # test_calibration() and best_linear_projection(), stored in
  # ref/catcal.txt by dev/ref/catcal.R
  cf <- refget("catcal")
  expect_equal(c(sum(x), sum(y), sum(d)), cf$inp, tolerance = 1e-12,
               info = "inputs changed")
  f <- cf$fit
  rg <- catcal(y, d, f$tau, m = f$m, ps = f$ps)
  expect_equal(rg$coef$est, cf$tc[, 1], tolerance = 1e-9)
  expect_equal(rg$coef$se, cf$tc[, 2], tolerance = 1e-9)
  expect_equal(rg$coef$p, cf$tc[, 3], tolerance = 1e-9)
  rb <- blproj(x[, 1:2], score = f$score)
  expect_equal(rb$coef$est, cf$bl[, 1], tolerance = 1e-9)
  expect_equal(rb$coef$se, cf$bl[, 2], tolerance = 1e-9)
  expect_equal(rb$coef$p, cf$bl[, 3], tolerance = 1e-9)
})

test_that("catcal: refusals", {
  y <- c(1, -1, 3, -1)
  d <- c(1, 0, 1, 0)
  expect_error(catcal(y, d, rep(2, 4), m = 0, ps = 0.5),
               "catcal: column `dif` is constant or a combination")
  expect_error(catcal(y, d, c(-1, 1, -1, 1), m = 0, ps = 0.5),
               "catcal: column `mean` is constant or a combination")
  expect_error(catcal(y, d, c(1, 1, 3, 3), ps = 0.5),
               "catcal: give `m`, or both `m1` and `m0`")
  expect_error(catcal(y, d, c(1, 1, 3, 3), m = 0, ps = 0),
               "catcal: `ps` must be above 0 and below 1")
  expect_error(catcal(y, c(1, 0, 2, 0), c(1, 1, 3, 3), m = 0, ps = 0.5),
               "catcal: `d` must be 0 or 1")
  expect_error(catcal(y, d, c(1, NA, 3, 3), m = 0, ps = 0.5),
               "catcal: `tau` must be finite, with no missing values")
  expect_error(catcal(y[1:2], d[1:2], c(1, 3), m = 0, ps = 0.5),
               "catcal: 2 rows cannot fit 2 coefficients")
  expect_error(catcal(numeric(0), d, 1, m = 0, ps = 0.5),
               "catcal: `y` must have at least one value")
  expect_output(print(catcal(y, d, c(1, 1, 3, 3), m = 0, ps = 0.5)),
                "catcal: calibration of predicted effects, 4 rows")
})

test_that("catcal: from doubly robust scores, four rows by hand", {
  # tau = (1, 1, 3, 3), mean 2: Z rows (2, -1), (2, -1), (2, 1), (2, 1);
  # G = (1, 2, 3, 6): Z'Z = diag(16, 4), Z'G = (24, 6), alpha = beta =
  # 1.5; residuals (-.5, .5, -1.5, 1.5), leverages 1/2; HC3 =
  # diag(1/16, 1/4) [80 32; 32 20] diag(1/16, 1/4)
  g <- c(1, 2, 3, 6)
  r <- catcal(tau = c(1, 1, 3, 3), score = g)
  expect_equal(r$coef$est, c(1.5, 1.5), tolerance = 1e-13)
  expect_equal(unname(r$vcov), matrix(c(0.3125, 0.5, 0.5, 1.25), 2),
               tolerance = 1e-13)
  expect_equal(r$coef$p, pt(-1.5 / sqrt(c(0.3125, 1.25)), 2),
               tolerance = 1e-13)
  expect_identical(r$tbar, 2)
  expect_equal(catcal(tau = c(1, 1, 3, 3), score = cbind(0, g))$coef,
               r$coef, tolerance = testthat_tolerance())
  expect_error(catcal(tau = c(1, 1, 1, 1), score = g), "`dif`")
  expect_error(catcal(c(1, 2), c(0, 1), c(1, 2)), "`ps` must be given")
})
