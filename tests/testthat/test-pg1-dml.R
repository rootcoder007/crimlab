# The DML2 estimate and standard error of the dmlx page, from the score.

test_that("dmlx: plr partialling out from given nuisances", {
  set.seed(22)
  n <- 100
  x <- matrix(rnorm(n), n)
  d <- x[, 1] + rnorm(n)
  y <- 0.7 * d + x[, 1] + rnorm(n)
  l <- 1.7 * x[, 1]
  m <- x[, 1]
  r <- dmlx(y, d, NULL, model = "plr", fold = NULL, pred = cbind(l, m))
  u <- y - l
  v <- d - m
  th <- sum(v * u) / sum(v^2)
  expect_equal(r$coef, th, tolerance = 1e-12, ignore_attr = TRUE)
  psi <- (u - th * v) * v
  J <- mean(-v^2)
  expect_equal(r$se, sqrt(mean(psi^2) / J^2 / n), tolerance = 1e-10,
               ignore_attr = TRUE)
})
