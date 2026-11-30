# The formulas of the cfrst page that can be checked from its outputs: the
# AIPW scores from the out-of-fold nuisances and effects, and the average.

test_that("cfrst: AIPW scores and the average effect from them", {
  set.seed(13)
  n <- 120
  x <- matrix(rnorm(n * 2), n)
  d <- rbinom(n, 1, 0.5)
  y <- x[, 1] + d * (1 + x[, 2]) + rnorm(n)
  fold <- rep(1:2, length.out = n)
  r <- cfrst(y, d, x, fold, ntree = 50, seed = 3)
  m <- r$pred[, "m"]
  e <- r$pred[, "ps"]
  tau <- r$tau
  m0 <- m - e * tau
  m1 <- m + (1 - e) * tau
  g1 <- m1 + d * (y - m1) / e
  g0 <- m0 + (1 - d) * (y - m0) / (1 - e)
  ok <- is.finite(tau)
  expect_equal(unname(r$score[ok, "g1"]), g1[ok], tolerance = 1e-10)
  expect_equal(unname(r$score[ok, "g0"]), g0[ok], tolerance = 1e-10)
  dg <- r$score[, "g1"] - r$score[, "g0"]
  expect_equal(r$ate$est, mean(dg), tolerance = 1e-12)
  expect_equal(r$ate$se, sd(dg) / sqrt(n), tolerance = 1e-12)
})
