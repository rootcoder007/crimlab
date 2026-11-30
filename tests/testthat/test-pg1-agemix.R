# The formulas of the agemix, cumrsk and jpipe pages, from their
# definitions.

test_that("agemix: aggregate, covariance across types, panel covariance", {
  cv <- cbind(a = c(1, 4, 2), b = c(3, 0, 1), c = c(2, 2, 2))
  w <- c(0.5, 0.3, 0.2)
  r <- agemix(cv, w, ages = c(15, 20, 25), nperm = 0)
  fb <- drop(cv %*% w)
  cc <- outer(1:3, 1:3, Vectorize(function(a, b) {
    sum(w * (cv[a, ] - fb[a]) * (cv[b, ] - fb[b]))
  }))
  expect_equal(r$curve$agg, fb, tolerance = 1e-15)
  expect_equal(unname(r$cov), cc, tolerance = 1e-14)
  y <- cbind(c(1, 3, 2, 5, 4), c(2, 2, 3, 6, 3))
  p <- agemix(panel = y, nperm = 0)$panel
  expect_equal(p[["cov"]], mean(y[, 1] * y[, 2]) - mean(y[, 1]) * mean(y[, 2]),
               tolerance = 1e-14)
  expect_true(is.na(p[["p"]]))
  pp <- agemix(panel = y, nperm = 99, seed = 1)$panel[["p"]]
  # (1 + G) / (1 + B): a multiple of 1 / 100 from 1 / 100
  expect_equal(round(pp * 100), pp * 100, tolerance = 1e-12)
  expect_gte(pp, 0.01)
})

test_that("cumrsk: hazards, product limit, Greenwood, log-log interval", {
  e <- c(120, 100, 80)
  P <- rep(10000, 3)
  r <- cumrsk(18:20, e, P, level = 0.9)
  n <- h <- f <- numeric(3)
  s <- 1
  for (j in 1:3) {
    n[j] <- P[j] * (1 - if (j > 1) f[j - 1] else 0)
    h[j] <- e[j] / n[j]
    s <- s * (1 - h[j])
    f[j] <- 1 - s
  }
  v <- cumsum(h / (n * (1 - h)))
  sj <- 1 - f
  wv <- qnorm(0.95) * sqrt(v) / log(sj)
  expect_equal(r$atrisk, n, tolerance = 1e-14)
  expect_equal(r$hazard, h, tolerance = 1e-14)
  expect_equal(r$cumrisk, f, tolerance = 1e-14)
  expect_equal(r$lo, 1 - sj^exp(wv), tolerance = 1e-12)
  expect_equal(r$hi, 1 - sj^exp(-wv), tolerance = 1e-12)
  q <- c(0.01, 0.02, 0.03)
  r2 <- cumrsk(18:20, e, P, atrisk = c(9000, 8500, 8000), dth = q)
  h2 <- e / c(9000, 8500, 8000)
  l <- cumprod(c(1, 1 - h2 - q))[1:3]
  expect_equal(r2$cumrisk, cumsum(l * h2), tolerance = 1e-14)
  expect_true(all(is.na(r2$lo)))
})

test_that("jpipe: lagged window sums and their ratio, by group", {
  y <- c(5, 7, 6, 9, 8, 10)
  x <- c(20, 22, 19, 25, 24, 26)
  r <- jpipe(y, x, win = 3, lag = 1)
  rt <- vapply(1:6, function(t) {
    if (t < 3 || t - 1 < 3) return(NA_real_)
    sum(y[(t - 2):t]) / sum(x[(t - 3):(t - 1)])
  }, 0)
  expect_equal(r$rate, rt, tolerance = 1e-14)
  g <- c("b", "a", "b", "a", "b", "a")
  r2 <- jpipe(y, x, win = 2, lag = 0, grp = g)
  expect_equal(r2$group, rep(c("a", "b"), each = 3),
      tolerance = testthat_tolerance())
  ya <- y[g == "a"]
  xa <- x[g == "a"]
  expect_equal(r2$rate[1:3], c(NA, sum(ya[1:2]) / sum(xa[1:2]),
                               sum(ya[2:3]) / sum(xa[2:3])),
               tolerance = 1e-14)
})
