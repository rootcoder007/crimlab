# tpsreg(): the thin-plate spline against the dense system
# [E + lambda I, T; T', 0] [delta; a] = [y; 0] solved in plain R.

tpsdense <- function(x, y, lam, z = NULL) {
  n <- nrow(x)
  eta <- function(r2) ifelse(r2 > 0, r2 * log(r2) / (16 * pi), 0)
  E <- eta(unname(as.matrix(stats::dist(x)))^2)
  tm <- cbind(1, x)
  M <- rbind(cbind(E + lam * diag(n), tm), cbind(t(tm), matrix(0, 3, 3)))
  s <- solve(M, c(y, 0, 0, 0))
  H <- solve(M)[1:n, 1:n]
  # the hat matrix: yhat = y - lambda delta, delta = H y
  list(fit = drop(y - lam * s[1:n]), d = s[1:n], a = s[n + 1:3],
       df = n - lam * sum(diag(H)),
       pred = if (!is.null(z)) {
         apply(z, 1, function(p) {
           sum(s[1:n] * eta(colSums((t(x) - p)^2))) + sum(s[n + 1:3] * c(1, p))
         })
       })
}

test_that("fit, coefficients, df and prediction at a given lambda", {
  set.seed(4)
  x <- cbind(runif(40), runif(40))
  y <- sin(3 * x[, 1]) + x[, 2]^2 + rnorm(40, sd = 0.1)
  z <- rbind(c(0.5, 0.5), c(0.1, 0.8))
  s <- tpsreg(x, y, lambda = 0.01, newx = z)
  d <- tpsdense(x, y, 0.01, z)
  expect_equal(s$fit, d$fit, tolerance = 1e-8)
  expect_equal(s$delta, d$d, tolerance = 1e-7)
  expect_equal(s$a, d$a, tolerance = 1e-8)
  expect_equal(s$df, d$df, tolerance = 1e-8)
  expect_equal(s$pred, d$pred, tolerance = 1e-8)
  expect_equal(s$rss, sum((y - d$fit)^2), tolerance = 1e-8)
  expect_equal(sum(s$delta), 0, tolerance = 1e-8)
})

test_that("df target, GCV minimum, a plane is not penalised", {
  set.seed(6)
  x <- cbind(runif(30), runif(30))
  y <- x[, 1] * x[, 2] + rnorm(30, sd = 0.05)
  s <- tpsreg(x, y, df = 8)
  expect_equal(s$df, 8, tolerance = 1e-6)
  g <- tpsreg(x, y)
  gc <- function(f) 30 * f$rss / (30 - f$df)^2
  expect_equal(g$gcv, gc(g), tolerance = 1e-10)
  for (l in g$lambda * c(0.5, 2)) {
    expect_gte(gc(tpsreg(x, y, lambda = l)), g$gcv - 1e-12)
  }
  p <- tpsreg(x, 1 + 2 * x[, 1] - x[, 2], lambda = 3)
  expect_equal(p$fit, 1 + 2 * x[, 1] - x[, 2], tolerance = 1e-9)
  expect_equal(p$a, c(1, 2, -1), tolerance = 1e-9)
})

test_that("refusals and methods", {
  x <- cbind(1:6, c(2, 4, 1, 5, 3, 6))
  expect_error(tpsreg(cbind(1:6, 1:6), 1:6), "line")
  expect_error(tpsreg(x[, 1], 1:6), "two columns")
  expect_error(tpsreg(x, 1:5), "y")
  expect_error(tpsreg(x, 1:6, lambda = 0), "positive")
  expect_error(tpsreg(x, 1:6, lambda = 1, df = 4), "not both")
  s <- tpsreg(x, c(1, 3, 2, 5, 4, 6), lambda = 1)
  expect_output(print(s), "6 points")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(s, ngrid = 10))
})
