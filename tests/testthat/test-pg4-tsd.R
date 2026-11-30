# The count-series pages of R/tsd.R recomputed in R.

test_that("arimfc() is the exact ARIMA(1,1,1) fit of stats::arima()", {
  set.seed(1)
  y <- round(100 + cumsum(arima.sim(list(ar = 0.5, ma = 0.3), 60)))
  r <- arimfc(y, h = 4)
  f <- arima(y, order = c(1, 1, 1), method = "CSS-ML")
  expect_equal(unname(r$coef), unname(coef(f)), tolerance = 1e-4)
  p <- predict(f, n.ahead = 4)
  expect_equal(unname(r$fc), as.numeric(p$pred), tolerance = 1e-3)
  expect_equal(r$aic, f$aic, tolerance = 1e-4)
})

test_that("sarfc() scores are those of its help", {
  set.seed(2)
  y <- round(50 + 10 * sin(2 * pi * (1:72) / 12) + rnorm(72, 0, 3))
  r <- sarfc(y, h = 12)
  a <- r$actual
  f <- r$fc
  expect_equal(a, tail(y, 12), tolerance = testthat_tolerance())
  expect_equal(r$mape, 100 * mean(abs(a - f) / pmax(a, 1)), tolerance = 1e-12)
  expect_equal(r$rmse, sqrt(mean((a - f)^2)), tolerance = 1e-12)
})

test_that("catcor() is Pearson's r of the unit counts", {
  u <- list(a = c("x", "x", "y", "z"), b = c("y", "y", "z", "w"),
            c = c("x", "w", "w"))
  r <- catcor(u)
  un <- sort(unique(unlist(u)))
  m <- vapply(u, function(v) table(factor(v, un)),
      FUN.VALUE = integer(length(un)))
  expect_equal(unname(r$r), unname(cor(m)), tolerance = 1e-12)
})

test_that("ousim(), fpdens() and lvfit() fits are those of their help", {
  set.seed(3)
  y <- 20 + as.numeric(arima.sim(list(ar = 0.7), 80, sd = 2))
  r <- ousim(y, npath = 10, days = 5)
  f <- lm(diff(y) ~ y[-80])
  a <- coef(f)[[1]]
  b <- coef(f)[[2]]
  expect_equal(r$theta, -b, tolerance = 1e-10)
  expect_equal(r$mu, -a / b, tolerance = 1e-10)
  expect_equal(r$sigma, sqrt(sum(resid(f)^2) / df.residual(f)),
               tolerance = 1e-10)
  expect_equal(r$halflife, log(2) / -b, tolerance = 1e-10)
  expect_equal(ncol(r$paths), 6L, tolerance = testthat_tolerance())
  p <- fpdens(y, ngrid = 50, nstep = 10)
  expect_equal(sum(p$density) * diff(p$grid)[1], 1, tolerance = 1e-10)
  expect_equal(p$statvar, r$sigma^2 / (2 * r$theta), tolerance = 1e-10)
  cnt <- c(30, 34, 29, 40, 45, 38, 33, 41)
  l <- lvfit(cnt)
  x <- pmax(cnt, 1)
  yy <- vapply(seq_along(x), function(t) {
    if (t < 3) x[t] else mean(x[(t - 2):t])
  }, FUN.VALUE = 0)
  al <- median(log(x[-1] / x[-8])) + 0.05
  ga <- -median(log(yy[-1] / yy[-8])) + 0.05
  expect_equal(l$alpha, al, tolerance = 1e-12)
  expect_equal(l$gamma, ga, tolerance = 1e-12)
  expect_equal(l$beta, al / median(yy), tolerance = 1e-12)
  expect_equal(l$period, 2 * pi / sqrt(max(al * ga, 1e-6)), tolerance = 1e-12)
})
