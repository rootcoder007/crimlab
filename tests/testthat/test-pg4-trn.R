# The series pages of R/trn.R and trnsp() recomputed from their help.

test_that("trndrr() rate ratio, Mann-Kendall and Theil-Sen", {
  y <- c(40, 38, 35, 37, 30, 28, 29, 24, 22, 20)
  r <- trndrr(y)
  x <- seq_along(y)
  f <- glm(y ~ I(x - mean(x)), family = poisson)
  expect_equal(r$rr$b, unname(coef(f)[2]), tolerance = 1e-8)
  expect_equal(r$rr$rr, exp(unname(coef(f)[2])), tolerance = 1e-8)
  ph <- sum((y - fitted(f))^2 / fitted(f)) / 8
  expect_equal(r$rr$disp, ph, tolerance = 1e-8)
  s <- 0
  for (i in 1:9) for (j in (i + 1):10) s <- s + sign(y[j] - y[i])
  expect_equal(r$mk$s, s, tolerance = testthat_tolerance())
  expect_equal(r$mk$tau, s / 45, tolerance = 1e-14)
  g <- table(y)
  v <- (10 * 9 * 25 - sum(g * (g - 1) * (2 * g + 5))) / 18
  expect_equal(r$mk$var, v, tolerance = 1e-12)
  sl <- NULL
  for (i in 1:9) for (j in (i + 1):10) sl <- c(sl, (y[j] - y[i]) / (j - i))
  expect_equal(r$sen$slope, median(sl), tolerance = 1e-12)
  expect_equal(r$sen$int, median(y - median(sl) * x), tolerance = 1e-12)
})

test_that("stpcp() step statistic and Pettitt's K", {
  y <- c(5, 6, 5, 7, 6, 10, 11, 9, 12, 10)
  r <- stpcp(y, nperm = 99, seed = 1)
  n <- 10
  tk <- vapply(2:8, function(k) {
    k * (n - k) / n * (mean(y[1:k]) - mean(y[(k + 1):n]))^2
  }, FUN.VALUE = 0)
  ut <- vapply(1:9, function(t) {
    sum(sign(outer(y[(t + 1):n], y[1:t], "-")))
  }, FUN.VALUE = 0)
  st <- r$tab$stat
  expect_equal(st[1], max(tk), tolerance = 1e-12)
  expect_equal(st[2], max(abs(ut)), tolerance = testthat_tolerance())
})

test_that("cusrv() is the recursion of its help", {
  y <- c(4, 6, 5, 5, 9, 12, 7, 15)
  r <- cusrv(y, expd = rep(5, 8), k = 0.5, h = 3, trans = "rossi")
  z <- (y - 15 + 2 * sqrt(y * 5)) / (2 * sqrt(5))
  s <- numeric(8)
  p <- 0
  for (t in 1:8) {
    p <- max(0, p + z[t] - 0.5)
    s[t] <- p
  }
  expect_equal(r$z, z, tolerance = 1e-12)
  expect_equal(r$s, s, tolerance = 1e-12)
  expect_equal(r$alarm, s >= 3, tolerance = testthat_tolerance())
})

test_that("xcser() matches cor.test() and ccf()", {
  set.seed(1)
  x <- cumsum(rnorm(20))
  y <- x + rnorm(20)
  r <- xcser(x, y, lagmax = 3)
  ct <- cor.test(x, y)
  expect_equal(r$cor$r, unname(ct$estimate), tolerance = 1e-12)
  expect_equal(r$cor$p, ct$p.value, tolerance = 1e-10)
  expect_equal(c(r$cor$lo, r$cor$hi), as.numeric(ct$conf.int),
               tolerance = 1e-10)
  cc <- ccf(x, y, lag.max = 3, plot = FALSE)
  expect_equal(r$ccf$r, as.numeric(cc$acf), tolerance = 1e-12)
})

test_that("trnsp() outcome-model estimate is the target mean of fits", {
  set.seed(2)
  n <- 120
  d <- data.frame(s = rep(1:0, each = 60), x1 = rnorm(n))
  d$x1[d$s == 0] <- d$x1[d$s == 0] + 1
  d$d <- ifelse(d$s == 1, rbinom(n, 1, 0.5), NA)
  d$y <- ifelse(d$s == 1, 1 + d$x1 + d$d * (1 + 0.5 * d$x1) + rnorm(n), NA)
  r <- trnsp(d, "y", "d", "s", "x1", nboot = 5, seed = 1)
  expect_output(print(r))
  tr <- d[d$s == 1, ]
  f1 <- lm(y ~ x1, tr[tr$d == 1, ])
  f0 <- lm(y ~ x1, tr[tr$d == 0, ])
  tg <- d[d$s == 0, ]
  om <- mean(predict(f1, tg) - predict(f0, tg))
  expect_equal(r$tab$est[1], om, tolerance = 1e-10)
})
