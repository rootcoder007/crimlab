# Print and plot methods of distance smoothing, tunnelling and the local
# minima study (smxtnl.R, smxcmp.R, smxloc.R), and the `omega` argument.

dtn <- function() {
  D <- matrix(1 / sqrt(6), 4, 4)
  diag(D) <- 0
  D
}

test_that("smxtnl prints its trace and plots the slice and majorisers", {
  r <- smxtnl(dtn(), X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 1)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(v$value, r)
  expect_match(out[1], "^Tunnelling: stress .* tunnelling steps$")
  k <- keeps(plot(r))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, r)
  expect_identical(drw(plot(r, which = "major", main = "m")), r)
  r0 <- smxtnl(dtn(), X = cbind(c(-3, -1, 1, 3), 0) / 6, ntun = 0)
  expect_error(drw(plot(r0)), "no tunnelling step was made")
})

test_that("smxtnl takes an explicit omega", {
  X1 <- cbind(c(-3, -1, 1, 3), 0) / 6
  a <- smxtnl(dtn(), X = X1, ntun = 1, omega = 0)
  b <- smxtnl(dtn(), X = X1, ntun = 1)
  # omega = NULL means omega = 0
  expect_identical(a$stress, b$stress)
})

test_that("smxtun plots the iteration surface", {
  g <- as.matrix(expand.grid(1:3, 1:3))
  set.seed(3)
  r <- smxtun(as.matrix(dist(g)), X = matrix(rnorm(18), 9),
              lambda = 1 / c(2, 3), omega = c(1, 2), tmax = 50)
  k <- keeps(plot(r, main = "s"))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, r)
})

test_that("smxcmp prints and plots its box plots; omega passes through", {
  set.seed(2)
  D <- as.matrix(dist(matrix(runif(12), 6)))
  r <- smxcmp(D, nstart = 3, smooth = 3, methods = c("smooth", "smacof"))
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_match(out[1], "method")
  expect_length(out, 3L)
  k <- keeps(plot(r))
  expect_false(k$visible)
  expect_true(k$par)
  r2 <- smxcmp(D, nstart = 3, smooth = 3, methods = c("smooth", "smacof"),
               omega = 0)
  expect_identical(r2$min, r$min)
})

test_that("smxsim plots one panel per method; omega passes through", {
  s <- smxsim(n = 6, p = c(1, 2), nstart = 3, smooth = 3,
              methods = c("smooth", "smacof"))
  k <- keeps(plot(s, main = "x"))
  expect_false(k$visible)
  expect_true(k$par)
  expect_identical(k$value, s)
  s2 <- smxsim(n = 6, p = c(1, 2), nstart = 3, smooth = 3,
               methods = c("smooth", "smacof"), omega = 0)
  expect_identical(s2$cells, s$cells)
})

test_that("smxloc prints the minima and plots hist, minima and config", {
  set.seed(4)
  D <- as.matrix(dist(matrix(runif(12), 6))) * exp(rnorm(36, sd = 0.3))
  D <- (D + t(D)) / 2
  r <- smxloc(D, nstart = 10, anchor = 1:3)
  out <- capture.output(v <- withVisible(print(r)))
  expect_false(v$visible)
  expect_identical(out[1], paste(r$nmin, "local minima of 10 starts"))
  for (w in c("hist", "minima", "config")) {
    k <- keeps(plot(r, which = w))
    expect_false(k$visible)
    expect_true(k$par)
  }
  expect_identical(drw(plot(r, "config", lab = NULL)), r)
  r1 <- smxloc(D, ndim = 1, nstart = 5)
  expect_error(drw(plot(r1, "config")), "need two dimensions")
})
