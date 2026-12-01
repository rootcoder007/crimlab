# Tests of R/bartmn.R: predict() of a kept fit and the several-class fits.

bx <- cbind(a = runif(60), b = runif(60))

bn <- cbind(a = c(0.1, 0.9), b = c(0.5, 0.2))

by <- 1 + (bx[, 1] > 0.5) + rnorm(60, sd = 0.2)

bc <- factor(ifelse(bx[, 1] + rnorm(60, sd = 0.2) > 0.5, "yes", "no"))

b3 <- factor(cut(bx[, 1] + rnorm(60, sd = 0.1), c(-Inf, 0.33, 0.66, Inf),
                 labels = c("low", "mid", "high")))

test_that("predict() gives the draws of newx at the fit, exactly", {
  f1 <- bartfx(bx, by, ntree = 10, ndpost = 30, nskip = 10, newx = bn)
  f2 <- bartfx(bx, by, ntree = 10, ndpost = 30, nskip = 10, keep = TRUE)
  expect_identical(predict(f2, bn, draws = TRUE), f1$dte)
  expect_identical(predict(f2, bn), f1$pred)
  expect_identical(f2$fit, f1$fit)
  g1 <- bartfx(bx, bc, "binomial", ntree = 10, ndpost = 30, nskip = 10,
               newx = bn)
  g2 <- bartfx(bx, bc, "binomial", ntree = 10, ndpost = 30, nskip = 10,
               keep = TRUE)
  expect_identical(predict(g2, bn), g1$pred)
  expect_error(predict(g1, bn), "keep = TRUE")
})

test_that("several classes: continuation-ratio products of binary fits", {
  f <- bartfx(bx, b3, "multinom", ntree = 10, ndpost = 20, nskip = 10,
              newx = bn, keep = TRUE)
  xa <- rbind(bx, bn)
  r1 <- b3 %in% c("low", "mid", "high")
  q1 <- bartfx(bx[r1, ], factor(b3[r1] == "low", c(FALSE, TRUE)),
               "binomial", ntree = 10, ndpost = 20, nskip = 10, newx = xa,
               seed = 1)$dte
  r2 <- b3 %in% c("mid", "high")
  q2 <- bartfx(bx[r2, ], factor(b3[r2] == "mid", c(FALSE, TRUE)),
               "binomial", ntree = 10, ndpost = 20, nskip = 10, newx = xa,
               seed = 2)$dte
  n <- nrow(bx)
  expect_equal(f$dtr$low, q1[, 1:n], tolerance = testthat_tolerance())
  expect_equal(f$dtr$mid, (q2 * (1 - q1))[, 1:n],
      tolerance = testthat_tolerance())
  expect_equal(f$dte$high, ((1 - q1) * (1 - q2))[, n + 1:2],
      tolerance = testthat_tolerance())
  expect_equal(rowSums(f$prob), rep(1, n), tolerance = testthat_tolerance())
  expect_equal(unname(f$prob[, "mid"]), colMeans(f$dtr$mid),
      tolerance = testthat_tolerance())
  expect_identical(levels(f$class), c("low", "mid", "high"))
  expect_equal(predict(f, bn), f$pred, tolerance = testthat_tolerance())
  expect_named(f$fit, c("low", "mid", "high"))
})
