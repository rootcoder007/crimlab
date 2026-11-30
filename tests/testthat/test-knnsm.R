# knnsm(): the smoother against its definition computed in plain R.

knnref <- function(x, y, k, z = x) {
  x <- as.matrix(x)
  z <- as.matrix(z)
  vapply(seq_len(nrow(z)), function(i) {
    d <- colSums((t(x) - z[i, ])^2)
    mean(y[d <= sort(d)[k]])
  }, FUN.VALUE = 0)
}

test_that("fit, prediction, df and GCV follow the definition", {
  set.seed(5)
  x <- cbind(runif(40), runif(40))
  y <- x[, 1] - x[, 2]^2 + rnorm(40, sd = 0.1)
  s <- knnsm(x, y, k = 6, newx = rbind(c(0.5, 0.5), c(0.1, 0.9)))
  expect_error(drw(plot(s)), "one predictor only")
  expect_equal(s$fit, knnref(x, y, 6), tolerance = 1e-12)
  expect_equal(s$pred, knnref(x, y, 6, rbind(c(0.5, 0.5), c(0.1, 0.9))),
               tolerance = 1e-12)
  expect_equal(s$df, 40 / 6, tolerance = 1e-12)
  rss <- sum((y - s$fit)^2)
  expect_equal(s$rss, rss, tolerance = 1e-12)
  expect_equal(s$gcv, 40 * rss / (40 - 40 / 6)^2, tolerance = 1e-12)
})

test_that("one predictor by hand, ties kept, span", {
  s <- knnsm(c(1, 2, 3, 4, 10), c(1, 2, 3, 4, 10), k = 2)
  # row 2 has rows 1 and 3 at distance 1: all three are kept
  expect_equal(s$fit, c(1.5, 2, 3, 3.5, 7))
  expect_equal(s$nn, c(2L, 3L, 3L, 2L, 2L), tolerance = testthat_tolerance())
  expect_equal(knnsm(1:10, (1:10)^2, span = 0.3)$k, 3L,
      tolerance = testthat_tolerance())
  expect_equal(knnsm(1:5, 1:5, k = 1)$fit, 1:5,
      tolerance = testthat_tolerance())
  expect_equal(knnsm(1:5, c(2, 4, 6, 8, 10), k = 5)$fit, rep(6, 5),
      tolerance = testthat_tolerance())
  p <- sample(5)
  expect_equal(knnsm(c(1, 2, 3, 4, 10)[p], c(1, 2, 3, 4, 10)[p], k = 2)$fit,
               s$fit[p], tolerance = testthat_tolerance())
})

test_that("refusals and methods", {
  expect_error(knnsm(1:5, 1:4), "y")
  expect_error(knnsm(1:5, 1:5, k = 6), "k")
  expect_error(knnsm(1:5, 1:5, k = 0), "k")
  expect_error(knnsm(cbind(1:5, 1:5), 1:5, newx = 1), "newx")
  expect_error(knnsm(c(1, NA, 3), 1:3), "x")
  s <- knnsm(1:9, sin(1:9), k = 3)
  expect_output(print(s), "k 3")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(s))
})
