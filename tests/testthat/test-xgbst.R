# xgbst(): Newton boosting with XGBoost's penalties against one round
# computed by hand.

set.seed(20)
bx <- cbind(a = runif(50), b = runif(50))
by <- 3 * (bx[, 1] > 0.6) + rnorm(50, sd = 0.2)

test_that("one stump is the best penalised Newton split", {
  f <- xgbst(bx, by, ntree = 1, depth = 1, eta = 0.5, lambda = 2)
  expect_no_error(drw(plot(f)))
  g <- mean(by) - by
  best <- -Inf
  for (j in 1:2) {
    u <- sort(unique(bx[, j]))
    for (c in (u[-1] + u[-length(u)]) / 2) {
      l <- bx[, j] <= c
      gn <- sum(g[l])^2 / (sum(l) + 2) + sum(g[!l])^2 / (sum(!l) + 2) -
        sum(g)^2 / (50 + 2)
      if (gn > best) {
        best <- gn
        fit <- mean(by) + 0.5 * ifelse(l, -sum(g[l]) / (sum(l) + 2),
                                       -sum(g[!l]) / (sum(!l) + 2))
      }
    }
  }
  expect_equal(f$fit, fit, tolerance = 1e-12)
  expect_equal(predict(f, bx), fit, tolerance = 1e-12)
  expect_equal(f$loss[1], mean((by - mean(by))^2) / 2,
      tolerance = testthat_tolerance())
})

test_that("alpha soft-thresholds and gamma stops the splits", {
  f <- xgbst(bx, by, ntree = 1, depth = 1, alpha = 1e6)
  expect_equal(f$fit, rep(mean(by), 50), tolerance = testthat_tolerance())
  g <- xgbst(bx, by, ntree = 3, gamma = 1e6)
  expect_equal(g$fit, rep(mean(by), 50), tolerance = testthat_tolerance())
})

test_that("binomial, Poisson and several classes reduce the loss", {
  yb <- as.numeric(bx[, 1] + rnorm(50, sd = 0.3) > 0.5)
  f <- xgbst(bx, yb, "binomial", ntree = 20, depth = 2)
  expect_lt(f$loss[21], f$loss[1])
  expect_equal(f$loss[1], -mean(yb * log(mean(yb)) +
                                  (1 - yb) * log(1 - mean(yb))),
                                      tolerance = testthat_tolerance())
  yp <- rpois(50, exp(1 + bx[, 1]))
  expect_lt(xgbst(bx, yp, "poisson", ntree = 10)$loss[11],
            xgbst(bx, yp, "poisson", ntree = 10)$loss[1])
  y3 <- factor(cut(bx[, 1], c(-Inf, 0.3, 0.7, Inf), labels = c("l", "m", "h")))
  m <- xgbst(bx, y3, "multinom", ntree = 15, depth = 2, newx = bx[1:4, ])
  expect_equal(rowSums(m$fit), rep(1, 50), tolerance = testthat_tolerance())
  expect_equal(m$pred, m$fit[1:4, ], tolerance = testthat_tolerance())
  expect_lt(m$loss[16], m$loss[1])
  expect_gt(mean(m$class == y3), 0.8)
})

test_that("subsampling uses the seed and the caller's stream is kept", {
  set.seed(1)
  r0 <- runif(1)
  set.seed(1)
  f1 <- xgbst(bx, by, ntree = 5, subsample = 0.5, colsample = 0.5)
  expect_equal(runif(1), r0, tolerance = testthat_tolerance())
  f2 <- xgbst(bx, by, ntree = 5, subsample = 0.5, colsample = 0.5)
  expect_identical(f1$fit, f2$fit)
  expect_error(xgbst(bx, by, eta = 0), "in \\(0, 1\\]")
  expect_error(xgbst(bx, rep(1, 50), "binomial"), "both present")
  expect_output(print(f1), "Second-order boosting")
})

test_that("the kept model forecasts as predict() does, from JSON too", {
  y3 <- factor(cut(bx[, 2], c(-Inf, 0.4, Inf), labels = c("lo", "hi")))
  m <- xgbst(bx, y3, "multinom", ntree = 4, depth = 2, subsample = 0.7)
  js <- lrmdl(m)
  expect_identical(lrprd(js, bx)$pred, unname(predict(m, bx)))
  expect_equal(lrprd(m, bx, "link")$pred, unname(predict(m, bx, "link")),
      tolerance = testthat_tolerance())
  f <- xgbst(bx, by, ntree = 3, depth = 2)
  expect_identical(lrprd(lrmdl(f), bx)$pred, predict(f, bx))
  expect_equal(predict(f, bx), f$fit, tolerance = testthat_tolerance())
})
