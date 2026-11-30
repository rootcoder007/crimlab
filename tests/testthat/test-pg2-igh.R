# The formulas of the help pages of R/igh.R, computed from their
# definitions in plain R and compared with the functions.

test_that("limfrom() and indgap() follow their formulas", {
  z <- stats::qnorm(0.975)
  l <- limfrom(c(10, 20), cv = c(10, 5))
  expect_equal(l$se, c(1, 1), tolerance = 1e-14)
  expect_equal(l$lower, c(10, 20) - z, tolerance = 1e-14)
  m <- limfrom(10, moe = 1.645, moelev = 0.9)
  expect_equal(m$se, 1.645 / stats::qnorm(0.95), tolerance = 1e-14)
  d <- data.frame(g = c("A", "Non-Indigenous"), e = c(30, 20),
                  lo = c(26, 18), hi = c(34, 22))
  r <- indgap(d, "g", "e", "lo", "hi", ref = "Non-Indigenous")
  s <- (d$hi - d$lo) / (2 * z)
  sg <- (log(d$hi) - log(d$lo)) / (2 * z)
  expect_equal(r$difference, 10, tolerance = testthat_tolerance())
  expect_equal(r$diflo, 10 - z * sqrt(sum(s^2)), tolerance = 1e-12)
  expect_equal(r$ratiolo, exp(log(1.5) - z * sqrt(sum(sg^2))),
               tolerance = 1e-12)
})

test_that("exptrnd() odds ratios, Woolf intervals and trend test", {
  a <- c(10, 20, 30)
  n <- c(100, 100, 100)
  r <- exptrnd(a, n)
  b <- n - a
  or <- (a / b) / (a[1] / b[1])
  z <- stats::qnorm(0.975)
  se <- sqrt(1 / a + 1 / b + 1 / a[1] + 1 / b[1])
  expect_equal(r$orratio, or, tolerance = 1e-12)
  expect_equal(r$lower[2:3], (or * exp(-z * se))[2:3], tolerance = 1e-12)
  pb <- sum(a) / sum(n)
  d <- 0:2
  x2 <- sum(d * (a - n * pb))^2 /
    (pb * (1 - pb) * (sum(n * d^2) - sum(n * d)^2 / sum(n)))
  expect_equal(unname(attr(r, "trend")$statistic), x2, tolerance = 1e-10)
  expect_identical(genexpo(c(TRUE, FALSE, NA), c(TRUE, FALSE, TRUE)),
                   c(2L, 0L, NA))
})

test_that("trccmpl() runs and trcprog() rate, interval and projection", {
  t <- trccmpl()
  expect_identical(t$cumulative, cumsum(t$completed))
  p <- trcprog()
  expect_equal(p$rate, p$completed / p$years, tolerance = 1e-14)
  ci <- stats::poisson.test(p$completed)$conf.int / p$years
  expect_equal(c(p$ratelo, p$rateup), as.numeric(ci), tolerance = 1e-8)
  expect_equal(p$cmplby - p$remaining / p$rate, 2023, tolerance = 1e-8)
})
