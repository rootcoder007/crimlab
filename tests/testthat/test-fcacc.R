# Accuracy measures against their definitions.

test_that("errors, scaled errors and percentages by hand", {
  y <- c(10, 12, 0, 8)
  f <- c(11, 10, 1, 8)
  ins <- c(5, 7, 6, 9, 8)
  r <- fcacc(y, f, ins = ins, per = 2)
  expect_output(print(r))
  e <- c(-1, 2, -1, 0)
  expect_equal(r$acc$me, 0, tolerance = testthat_tolerance())
  expect_equal(r$acc$mae, 1, tolerance = testthat_tolerance())
  expect_equal(r$acc$rmse, sqrt(6 / 4), tolerance = testthat_tolerance())
  expect_equal(r$acc$mape, 100 * mean(c(1 / 10, 2 / 12, 0)),
      tolerance = testthat_tolerance())
  expect_identical(r$acc$nzero, 1L)
  # scale: mean of |6 - 5|, |9 - 7|, |8 - 6| = 5/3
  expect_equal(r$scale, 5 / 3, tolerance = testthat_tolerance())
  expect_equal(r$acc$mase, 1 / (5 / 3), tolerance = testthat_tolerance())
})

test_that("MASE as the forecast package computes it", {
  set.seed(8)
  x <- ts(50 + rnorm(60), frequency = 12)
  tr <- window(x, end = c(4, 12))
  te <- as.vector(window(x, start = c(5, 1)))
  f <- rep(mean(tr), 12)
  # RMSE and MAE of accuracy() of forecast, stored in ref/fcacc.txt by
  # the generator dev/ref/fcacc.R
  a <- refget("fcacc")
  expect_equal(sum(x), a$inp, tolerance = 1e-12, info = "inputs changed")
  r <- fcacc(te, f, ins = as.vector(tr), per = 12)
  expect_equal(r$acc$rmse, a$acc[1], tolerance = 1e-12)
  expect_equal(r$acc$mae, a$acc[2], tolerance = 1e-12)
  sc <- mean(abs(diff(as.vector(tr), lag = 12)))
  expect_equal(r$acc$mase, a$acc[2] / sc, tolerance = 1e-12)
})

test_that("interval coverage and score, pinball loss", {
  y <- c(1, 5, 9)
  r <- fcacc(y, c(2, 5, 6), lo = c(0, 4, 6), hi = c(2, 6, 8), level = 0.8,
             q = cbind(c(1.5, 4.5, 7), c(2.5, 5.5, 8)), tau = c(0.1, 0.9))
  expect_equal(r$int$cover, 2 / 3, tolerance = testthat_tolerance())
  expect_equal(r$int$width, 2, tolerance = testthat_tolerance())
  # the third value is 1 above hi: 2 + (2 / 0.2) x 1
  expect_equal(r$int$score, mean(c(2, 2, 2 + 10)),
      tolerance = testthat_tolerance())
  l1 <- mean(c((1 - 1.5) * (0.1 - 1), (5 - 4.5) * 0.1, (9 - 7) * 0.1))
  l9 <- mean(c((1 - 2.5) * (0.9 - 1), (5 - 5.5) * (0.9 - 1), (9 - 8) * 0.9))
  expect_equal(r$pin$loss, c(l1, l9), tolerance = testthat_tolerance())
})

test_that("refusals in words", {
  expect_error(fcacc(1:3, 1:2), "one value per value of `y`, 3")
  expect_error(fcacc(1:3, 1:3, ins = c(1, 1, 1)), "no scale")
  expect_error(fcacc(1:3, 1:3, ins = 1:2, per = 2), "longer than `per`")
  expect_error(fcacc(1:3, 1:3, lo = 1:3), "give both")
  expect_error(fcacc(1:3, 1:3, lo = 2:4, hi = 1:3), "not be above")
  expect_error(fcacc(1:3, 1:3, q = 1:4, tau = 0.5), "a row per value")
  expect_error(fcacc(1:3, 1:3, q = 1:3, tau = 1), "`tau` must lie in")
})
