# svyrat(): Lohr's worked example and the estimators from their
# definitions.

px <- c(10, 12, 7, 13, 13, 6, 17, 16, 15, 10, 14, 12, 10, 5, 12, 10, 10, 9,
        6, 11, 7, 9, 11, 10, 10)
py <- c(15, 14, 9, 14, 8, 5, 18, 15, 13, 15, 11, 15, 12, 8, 13, 9, 11, 12, 9,
        12, 13, 11, 10, 9, 8)

test_that("Lohr Example 4.9: regression estimate of dead trees", {
  r <- svyrat(py, px, tx = 1130, w = rep(4, 25), fpc = rep(100, 25),
              type = "reg", N = 100)
  expect_output(print(r))
  e <- r$est
  expect_equal(round(e$est[e$par == "mean"], 2), 11.99)
  expect_equal(round(e$se[e$par == "mean"], 3), 0.408)
  expect_equal(round(e$est[e$par == "total"]), 1199,
      tolerance = testthat_tolerance())
  expect_equal(round(e$se[e$par == "total"], 1), 40.8)
  expect_equal(round(r$coef[["b0"]], 6), 5.059292)
  expect_equal(round(r$coef[["b1"]], 6), 0.613274)
  # eq. 4.20 by hand
  se <- sqrt((1 - 25 / 100) / 25 * var(py) * (1 - cor(px, py)^2))
  expect_equal(e$se[e$par == "mean"], se, tolerance = 1e-12)
  expect_equal(r$df, 24, tolerance = testthat_tolerance())
})

test_that("ratio estimator: eq. 4.2 and 4.11 in a simple random sample", {
  r <- svyrat(py, px, tx = 1130, w = rep(4, 25), fpc = rep(100, 25), N = 100)
  b <- mean(py) / mean(px)
  e <- py - b * px
  se <- sqrt((1 - 25 / 100) * (1130 / mean(px))^2 * var(e) / 25)
  expect_equal(r$est$est, c(b, b * 1130, b * 11.3), tolerance = 1e-12)
  expect_equal(r$est$se[2], se, tolerance = 1e-12)
  expect_equal(r$est$se[1], sqrt((1 - 0.25) * var(e) / (25 * mean(px)^2)),
               tolerance = 1e-12)
  q <- qt(0.975, 24)
  expect_equal(r$est$lo[2], b * 1130 - q * se, tolerance = 1e-12)
  # without fpc: with replacement, the factor 1 - f is 1
  r2 <- svyrat(py, px, tx = 1130, w = rep(4, 25))
  expect_equal(r2$est$se[2], se / sqrt(0.75), tolerance = 1e-12)
  expect_true(is.na(r2$est$est[3]))
})

test_that("a stratified cluster design: linearisation by hand", {
  set.seed(7)
  d <- data.frame(h = rep(1:3, each = 8), j = rep(1:12, each = 2),
                  x = rpois(24, 20) + 1)
  d$y <- 0.5 * d$x + rnorm(24)
  d$w <- rep(c(10, 20, 15), each = 8)
  r <- svyrat(d$y, d$x, tx = 9000, w = d$w, strata = d$h, psu = d$j,
              fpc = rep(c(40, 50, 60), each = 8))
  b <- sum(d$w * d$y) / sum(d$w * d$x)
  u <- d$w * (d$y - b * d$x) * 9000 / sum(d$w * d$x)
  ut <- tapply(u, d$j, sum)
  hh <- tapply(d$h, d$j, `[`, 1)
  big <- c(40, 50, 60)
  v <- sum(vapply(1:3, function(s) {
    z <- ut[hh == s]
    (1 - 4 / big[s]) * 4 / 3 * sum((z - mean(z))^2)
  }, 0))
  expect_equal(r$est$est[2], b * 9000, tolerance = 1e-12)
  expect_equal(r$est$se[2], sqrt(v), tolerance = 1e-12)
  expect_equal(r$df, 12 - 3, tolerance = testthat_tolerance())
  # regression form: t = ty + B1 (tx - tx^) with N not given
  g <- svyrat(d$y, d$x, tx = 9000, w = d$w, strata = d$h, psu = d$j,
              type = "reg")
  xw <- sum(d$w * d$x) / sum(d$w)
  yw <- sum(d$w * d$y) / sum(d$w)
  b1 <- sum(d$w * (d$x - xw) * (d$y - yw)) / sum(d$w * (d$x - xw)^2)
  expect_equal(g$est$est[2],
               sum(d$w * d$y) + b1 * (9000 - sum(d$w * d$x)),
               tolerance = 1e-12)
  expect_equal(g$est$est[1], b1, tolerance = 1e-12)
  # predict(svyratio(~y, ~x, des), total = 9000) of the survey package on
  # this design, stored in ref/svyrat.txt by dev/ref/svyrat.R
  s <- refget("svyrat")
  expect_equal(c(sum(d$x), sum(d$y)), s$inp, tolerance = 1e-12,
               info = "inputs changed")
  expect_equal(s$total, r$est$est[2], tolerance = 1e-10)
  expect_equal(s$se, r$est$se[2], tolerance = 1e-8)
})

test_that("two-phase ratio estimator: eq. 12.9 and 12.11", {
  x1 <- c(px, 8, 14, 9, 12, 11, 13, 7, 10, 15, 6)
  r <- svyrat(py, px, x1 = x1, N = 100)
  b <- mean(py) / mean(px)
  e <- py - b * px
  v <- 100^2 * (1 - 35 / 100) * var(py) / 35 +
    100^2 * (1 - 25 / 35) * var(e) / 25
  expect_equal(r$est$est[2], 100 * mean(x1) * b, tolerance = 1e-12)
  expect_equal(r$est$se[2], sqrt(v), tolerance = 1e-12)
  expect_true(is.na(r$est$se[1]))
  expect_equal(r$phase, 2, tolerance = testthat_tolerance())
  expect_equal(r$xu, mean(x1), tolerance = testthat_tolerance())
})

test_that("refusals, missing values, plot", {
  expect_error(svyrat(py, px), "tx")
  expect_error(svyrat(py, px[-1], tx = 1), "one value per")
  expect_error(svyrat(py, rep(0, 25), tx = 1), "sums to 0")
  expect_error(svyrat(py, rep(3, 25), tx = 75, type = "reg"), "constant")
  expect_error(svyrat(py, px, tx = 1, w = rep(-1, 25)), "positive")
  expect_error(svyrat(py, px, tx = 1, N = 10), "at least 25")
  expect_error(svyrat(py, px, x1 = px), "`N` is needed")
  expect_error(svyrat(py, px, x1 = px[1:5], N = 100), "whole first phase")
  expect_error(svyrat(py, px, x1 = px, N = 100, type = "reg"), "ratio form")
  expect_error(svyrat(py, px, tx = 1, strata = rep(1:2, c(1, 24))),
               "one first-stage unit")
  expect_error(svyrat(py, px, tx = 1, fpc = c(rep(100, 24), 90)),
               "constant within")
  expect_error(svyrat(py, px, tx = 1, fpc = rep(10, 25)), "at least")
  y2 <- py
  y2[3] <- NA
  expect_error(svyrat(y2, px, tx = 1130), "narm")
  a <- svyrat(y2, px, tx = 1130, narm = TRUE)
  b <- svyrat(py[-3], px[-3], tx = 1130)
  expect_equal(a$est, b$est, tolerance = testthat_tolerance())
  # row order does not matter
  o <- 25:1
  expect_equal(svyrat(py[o], px[o], tx = 1130)$est,
               svyrat(py, px, tx = 1130)$est, tolerance = testthat_tolerance())
  r <- svyrat(py, px, tx = 1130, N = 100, type = "reg")
  expect_output(print(r), "regression estimator")
  f <- tempfile(fileext = ".pdf")
  grDevices::pdf(f)
  expect_silent(plot(r))
  grDevices::dev.off()
  unlink(f)
})
