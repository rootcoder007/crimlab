# pwr2s(): power and sample size of a two-sample comparison.

test_that("pwr2s reproduces Handbook Table 2.7", {
  s <- 4e-5
  sdd <- s * sqrt(1 / 10 + 1 / 5)
  r <- pwr2s(sdd, s, 10, 5, alpha = c(0.05, 0.01, 0.001))
  expect_s3_class(r, "pwr2s")
  expect_equal(round(r$power, c(2, 3, 3)), c(0.17, 0.058, 0.011))
  expect_equal(round(r$beta, 2), c(0.83, 0.94, 0.99))
  # sigma_d = 2.19e-5; rejection regions 4.29e-5, 5.65e-5, 7.21e-5
  expect_equal(round(r$se, 7), rep(2.19e-5, 3),
      tolerance = testthat_tolerance())
  expect_equal(round(r$dcrit, 7), c(4.29e-5, 5.64e-5, 7.21e-5))
  # from the definition
  z <- stats::qnorm(1 - c(0.05, 0.01, 0.001) / 2)
  expect_equal(r$power, stats::pnorm(1 - z) + stats::pnorm(-1 - z),
               tolerance = 1e-12)
})

test_that("pwr2s t test agrees with stats::power.t.test", {
  r <- pwr2s(c(0.5, 1), 2, 10, alpha = 0.05, test = "t")
  p <- vapply(c(0.5, 1), function(d) {
    stats::power.t.test(n = 10, delta = d, sd = 2, strict = TRUE)$power
  }, 0)
  expect_equal(r$power, p, tolerance = 1e-10)
  g <- pwr2s(1, 2, 10, alpha = 0.05, alt = "greater", test = "t")
  expect_equal(g$power, stats::power.t.test(n = 10, delta = 1, sd = 2,
                                            alternative = "one.sided")$power,
               tolerance = 1e-10)
})

test_that("pwr2s solves the smallest sample size", {
  r <- pwr2s(1, 2, power = 0.9, test = "t")
  n <- stats::power.t.test(delta = 1, sd = 2, power = 0.9, strict = TRUE)$n
  expect_equal(r$n1, ceiling(n), tolerance = testthat_tolerance())
  expect_gte(r$power, 0.9)
  expect_lt(pwr2s(1, 2, r$n1 - 1, test = "t")$power, 0.9)
  # z: the closed form 2 (z_a + z_b)^2 sigma^2 / delta^2, rounded up
  z <- pwr2s(1, 2, power = 0.8, alt = "greater")
  nz <- 2 * (stats::qnorm(0.95) + stats::qnorm(0.8))^2 * 4
  expect_equal(z$n1, ceiling(nz), tolerance = testthat_tolerance())
  q <- pwr2s(1, 2, power = 0.8, ratio = 2)
  expect_equal(q$n2, ceiling(2 * q$n1), tolerance = testthat_tolerance())
})

test_that("pwr2s one-sided and symmetric cases", {
  a <- pwr2s(c(-1, 1), 1, 8)
  expect_equal(a$power[1], a$power[2], tolerance = 1e-14)
  l <- pwr2s(-1, 1, 8, alt = "less")
  g <- pwr2s(1, 1, 8, alt = "greater")
  expect_equal(l$power, g$power, tolerance = 1e-14)
  expect_equal(pwr2s(0, 1, 8, alpha = 0.05)$power, 0.05, tolerance = 1e-12)
})

test_that("pwr2s refuses impossible inputs", {
  expect_error(pwr2s(1, 0, 5), "sd")
  expect_error(pwr2s(1, 1, 5, alpha = 1), "alpha")
  expect_error(pwr2s(1, 1), "one of")
  expect_error(pwr2s(1, 1, 5, power = 0.8), "one of")
  expect_error(pwr2s(0, 1, power = 0.8), "delta")
  expect_error(pwr2s(1, 1, power = 0.01), "power")
  expect_error(pwr2s(1, 1, 1, 1, test = "t"), "n1 \\+ n2")
  expect_error(pwr2s(-1, 1, power = 0.8, alt = "greater"), "1e7")
})

test_that("pwr2s plot draws the power curves", {
  pdf(NULL)
  on.exit(dev.off())
  d <- plot(pwr2s(1, 1, 8, alpha = c(0.05, 0.01)))
  expect_true(all(d$y >= 0 & d$y <= 1))
  expect_setequal(unique(d$series), c("alpha = 0.05", "alpha = 0.01"))
})
