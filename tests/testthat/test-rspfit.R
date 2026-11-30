# rspfit(): the truncated-power regression spline against lm() on the
# same basis built in plain R.

test_that("two predictors, linear pieces: coefficients, se, intervals", {
  set.seed(8)
  a <- runif(60, 15, 60)
  b <- rpois(60, 3)
  y <- pmax(30 - a, 0) / 5 + 0.4 * b + rnorm(60)
  f <- rspfit(cbind(a, b), y, 1, knots = list(c(25, 35), 2.5),
              newx = cbind(c(20, 50), c(1, 6)))
  expect_error(drw(plot(f)), "one predictor only")
  sa <- diff(range(a))
  sb <- diff(range(b))
  za <- function(v) {
    cbind((v - min(a)) / sa, pmax(v - 25, 0) / sa, pmax(v - 35, 0) / sa)
  }
  zb <- function(v) cbind((v - min(b)) / sb, pmax(v - 2.5, 0) / sb)
  X <- cbind(za(a), zb(b))
  m <- lm(y ~ X)
  expect_equal(f$coef, unname(coef(m)), tolerance = 1e-9)
  expect_equal(f$se, unname(sqrt(diag(vcov(m)))), tolerance = 1e-9)
  expect_equal(f$sigma, summary(m)$sigma, tolerance = 1e-10)
  p <- predict(m, se.fit = TRUE, interval = "confidence", level = 0.95)
  expect_equal(f$fit$fit, unname(p$fit[, 1]), tolerance = 1e-9)
  expect_equal(f$fit$se, unname(p$se.fit), tolerance = 1e-9)
  expect_equal(f$fit$lo, unname(p$fit[, 2]), tolerance = 1e-9)
  Xn <- cbind(1, za(c(20, 50)), zb(c(1, 6)))
  expect_equal(f$pred$fit, drop(Xn %*% coef(m)), tolerance = 1e-9)
  expect_equal(f$pred$se, sqrt(rowSums((Xn %*% vcov(m)) * Xn)),
               tolerance = 1e-9)
})

test_that("cubic pieces at quantile knots, one predictor", {
  set.seed(9)
  x <- runif(50, 0, 10)
  y <- sin(x) + rnorm(50, sd = 0.2)
  f <- rspfit(x, y, deg = 3, k = 2, level = 0.9)
  kn <- quantile(x, c(1, 2) / 3, type = 7, names = FALSE)
  expect_equal(f$knots[[1]], kn, tolerance = 1e-12)
  z <- (x - min(x)) / diff(range(x))
  X <- cbind(z, z^2, z^3, (pmax(x - kn[1], 0) / diff(range(x)))^3,
             (pmax(x - kn[2], 0) / diff(range(x)))^3)
  m <- lm(y ~ X)
  expect_equal(f$fit$fit, unname(fitted(m)), tolerance = 1e-8)
  p <- predict(m, interval = "confidence", level = 0.9)
  expect_equal(f$fit$hi, unname(p[, 3]), tolerance = 1e-8)
  expect_equal(f$df, 44L, tolerance = testthat_tolerance())
})

test_that("exact on a line, refusals, methods", {
  x <- 1:10
  f <- rspfit(x, 2 + 3 * x, k = 2)
  expect_equal(f$fit$fit, 2 + 3 * x, tolerance = 1e-10)
  expect_error(rspfit(x, x, deg = 2), "deg")
  expect_error(rspfit(x, x[-1]), "y")
  expect_error(rspfit(cbind(x, 1), x), "constant")
  expect_error(rspfit(x, x, knots = 11), "inside")
  expect_error(rspfit(1:4, 1:4, k = 3), "more rows")
  expect_error(rspfit(x, x, newx = cbind(1, 2)), "newx")
  g <- rspfit(x, sqrt(x), k = 1)
  expect_output(print(g), "degree 1")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(g))
})
