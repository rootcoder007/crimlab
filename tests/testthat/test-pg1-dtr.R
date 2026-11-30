# The formulas of the dtr pages, from their definitions.

test_that("detrsp: argmax of B - p S, ties to the largest level", {
  x <- 0:10
  b <- 3 * sqrt(x) - (x %% 3 == 0)
  s <- x^1.5
  r <- detrsp(x, b, s, p = c(0.1, 0.5))
  for (k in 1:2) {
    v <- b - r$p[k] * s
    expect_equal(r$value[k], max(v), tolerance = 1e-14)
    expect_equal(r$xopt[k], max(x[v >= max(v) - 1e-12]),
        tolerance = testthat_tolerance())
  }
})

test_that("dtrid: rank, identification and the least-squares fit", {
  set.seed(30)
  p <- runif(20, 0.1, 0.9)
  s <- rep(5, 20)
  c <- runif(20, 0, 12)
  r <- dtrid(p, s, c)
  expect_equal(r$rank, 3, tolerance = testthat_tolerance())
  expect_true(unname(r$const[["severity"]]))
  s2 <- runif(20, 1, 10)
  y <- 2 - 0.8 * log(p) - 0.8 * log(s2) + 0.08 * c + rnorm(20, sd = 0.1)
  f <- dtrid(p, s2, c, y = y, log = TRUE)
  ls <- lm(y ~ log(p) + log(s2) + c)
  expect_equal(unname(f$coef), unname(coef(ls)), tolerance = 1e-10)
  expect_equal(unname(f$disc), unname(-coef(ls)[4] / coef(ls)[2]),
               tolerance = 1e-10)
})

test_that("inspg: RK4 of the replicator field and its invariant", {
  g <- inspg(1, c(0.5, 0.3, 0.2), steps = 2, dt = 0.01)
  fld <- function(x) x * (x[c(2, 3, 1)] - x[c(3, 1, 2)])
  x <- c(0.5, 0.3, 0.2)
  for (k in 1:2) {
    k1 <- fld(x)
    k2 <- fld(x + 0.005 * k1)
    k3 <- fld(x + 0.005 * k2)
    k4 <- fld(x + 0.01 * k3)
    x <- x + 0.01 / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
  }
  expect_equal(unname(as.numeric(g$traj[3, ])), x, tolerance = 1e-14)
  expect_equal(g$inv[1], 0.5 * 0.3 * 0.2, tolerance = testthat_tolerance())
})

test_that("colarr: the odds ratio among arrestees is bg", {
  r <- colarr(0.2, 0.3, 0.1)
  cl <- c(0.2 * 0.3, 0.2 * 0.7, 0.8 * 0.3, 0.8 * 0.7 * 0.1)
  cl <- cl / sum(cl)
  expect_equal(cl[1] * cl[4] / (cl[2] * cl[3]), 0.1, tolerance = 1e-14)
  expect_equal(r$or, 0.1, tolerance = 1e-12)
  expect_equal(c(r$c11, r$c10, r$c01, r$c00), cl, tolerance = 1e-14)
})
