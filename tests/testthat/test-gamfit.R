# gamfit(): penalised additive models against penalised least squares
# written out, glm() without penalty, and the GCV criterion.

set.seed(16)
gx <- cbind(a = runif(120), b = runif(120))
gy <- sin(2 * pi * gx[, 1]) + gx[, 2]^2 + rnorm(120, sd = 0.3)

test_that("a fixed penalty gives the penalised least squares fit", {
  f <- gamfit(gx, gy, nseg = 8, lambda = c(2, 5))
  expect_no_error(drw(plot(f)))
  Xs <- lapply(1:2, function(j) {
    B <- .ebbsp(gx[, j], min(gx[, j]), max(gx[, j]), 8)
    Z <- qr.Q(qr(colSums(B)), complete = TRUE)[, -1]
    list(x = B %*% Z, p = t(Z) %*% crossprod(diff(diag(11), diff = 2)) %*% Z)
  })
  X <- cbind(1, Xs[[1]]$x, Xs[[2]]$x)
  S <- matrix(0, 21, 21)
  S[2:11, 2:11] <- 2 * Xs[[1]]$p
  S[12:21, 12:21] <- 5 * Xs[[2]]$p
  b <- solve(crossprod(X) + S, crossprod(X, gy))
  expect_equal(f$coef, drop(b), tolerance = 1e-10)
  Fm <- solve(crossprod(X) + S, crossprod(X))
  expect_equal(unname(sum(f$edf)), sum(diag(Fm)), tolerance = 1e-10)
  rss <- sum((gy - X %*% b)^2)
  expect_equal(f$gcv, 120 * rss / (120 - sum(diag(Fm)))^2, tolerance = 1e-10)
  # each smooth sums to zero over the data
  expect_equal(sum(Xs[[1]]$x %*% b[2:11]), 0, tolerance = 1e-10)
  expect_equal(predict(f, gx[1:3, ]), f$fitted[1:3], tolerance = 1e-12)
})

test_that("GCV picks penalties no worse than others", {
  f <- gamfit(gx, gy, nseg = 8)
  for (l in list(c(1, 1), c(100, 0.01), c(0.01, 100))) {
    expect_lte(f$gcv, gamfit(gx, gy, nseg = 8, lambda = l)$gcv + 1e-8)
  }
})

test_that("no penalty for a binary outcome is the logistic regression", {
  set.seed(17)
  x <- cbind(a = runif(300))
  y <- rbinom(300, 1, plogis(2 * sin(3 * x[, 1])))
  f <- gamfit(x, y, "binomial", nseg = 4, lambda = 0)
  B <- .ebbsp(x[, 1], min(x), max(x), 4)
  Z <- qr.Q(qr(colSums(B)), complete = TRUE)[, -1]
  g <- glm.fit(cbind(1, B %*% Z), y, family = binomial(),
               control = list(epsilon = 1e-12))
  expect_equal(f$fitted, unname(g$fitted.values), tolerance = 1e-7)
  expect_equal(unname(sum(f$edf)), 7, tolerance = 1e-8)
})

test_that("gamfit refuses impossible input", {
  expect_error(gamfit(cbind(a = rep(1:3, 20)), rnorm(60)), "four distinct")
  expect_error(gamfit(gx, gy, "binomial"), "0 or 1")
  f <- gamfit(gx, gy, nseg = 5, lambda = 1)
  expect_error(predict(f, cbind(a = 2, b = 0.5)), "outside the range")
  expect_output(print(f), "Additive model")
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(plot(f), f)
})

test_that("the kept model forecasts as the fit, in R, lrprd() and JSON", {
  f <- gamfit(gx, gy, nseg = 6, lambda = c(1, 3), newx = gx[1:5, ])
  expect_equal(f$pred, f$fitted[1:5], tolerance = 1e-12)
  expect_equal(lrprd(f, gx[1:5, ])$pred, f$pred, tolerance = 0)
  expect_equal(lrprd(lrmdl(f), gx[1:5, ])$pred, f$pred, tolerance = 1e-14)
  set.seed(18)
  x <- cbind(a = runif(200))
  y <- rpois(200, exp(1 + sin(3 * x[, 1])))
  g <- gamfit(x, y, "poisson", nseg = 5)
  expect_equal(predict(g, x[1:4, , drop = FALSE], "link"), g$eta[1:4],
               tolerance = 1e-12)
  expect_true(all(g$lambda >= exp(-15) & g$lambda <= exp(15)))
})
