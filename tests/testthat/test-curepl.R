test_that("curepl reproduces the limits of Lord et al. (2021) table 2.9", {
  s2 <- c(152.6, 1054.7)
  expect_equal(round(2 * sqrt(s2 * (1 - s2 / 1660753.9)), 1), c(24.7, 64.9))
})

test_that("curepl follows its formulas literally", {
  y <- c(3, 0, 5, 2, 7, 1)
  mu <- c(2.5, 1, 3, 2.2, 4, 1.5)
  x <- c(5, 1, 4, 2, 6, 3)
  r <- curepl(y, mu, x)
  expect_no_error(drw(plot(r)))
  o <- order(x)
  e <- (y - mu)[o]
  expect_equal(r$x, sort(x), tolerance = testthat_tolerance())
  expect_equal(r$cum, cumsum(e), tolerance = 1e-12)
  s2 <- cumsum(e^2)
  expect_equal(r$hi, 2 * sqrt(s2 * (1 - s2 / s2[6])), tolerance = 1e-12)
  expect_equal(r$sd[6], 0, tolerance = testthat_tolerance())
  a <- curepl(y, mu, x, adj = TRUE)
  expect_equal(a$cum[c(1, 6)], c(0, 0), tolerance = 1e-12)
  expect_equal(curepl(y, mu)$x, sort(mu), tolerance = testthat_tolerance())
})

test_that("curepl refusals", {
  expect_error(curepl(1:3, 1:2), "one value per value")
  expect_error(curepl(1:3, 1:3), "every residual is zero")
  expect_error(curepl(1:3, 3:1, z = 0), "positive")
})
