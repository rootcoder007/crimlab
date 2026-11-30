# plncar(): reproducibility, the posterior against a Poisson fit on large
# counts, the DIC identity, inputs of w, refusals.

pc_dat <- function() {
  g <- expand.grid(r = 1:6, c = 1:6)
  set.seed(9)
  x1 <- rnorm(36)
  list(g = g, w = (as.matrix(dist(g)) == 1) * 1, x1 = x1,
       y = rpois(36, 200 * exp(0.5 * x1)))
}

test_that("plncar: same seed same chain; posterior near the Poisson fit", {
  s <- pc_dat()
  a <- plncar(s$y, cbind(x1 = s$x1), s$w, e = rep(200, 36), nsamp = 800,
              burn = 800, seed = 3)
  b <- plncar(s$y, cbind(x1 = s$x1), s$w, e = rep(200, 36), nsamp = 800,
              burn = 800, seed = 3)
  expect_identical(a$draws, b$draws)
  expect_s3_class(a, "plncar")
  g <- glm(s$y ~ s$x1, family = poisson, offset = rep(log(200), 36))
  expect_equal(a$coef$mean[2], unname(coef(g)[2]), tolerance = 0.1)
  expect_identical(a$coef$term, c("(Intercept)", "x1"))
  expect_equal(a$coef$rr, exp(a$coef$mean), tolerance = testthat_tolerance())
  expect_equal(a$coef$mean, unname(colMeans(a$draws)), tolerance = 1e-10)
  q <- apply(a$draws, 2, quantile, c(0.025, 0.975))
  expect_equal(a$coef$lo, unname(q[1, ]), tolerance = 1e-10)
  expect_equal(unname(a$dic[["dic"]]), a$dic[["dbar"]] + a$dic[["pd"]],
      tolerance = testthat_tolerance())
  expect_true(all(a$acc > 0.05 & a$acc < 0.95))
  expect_equal(nrow(a$rr), 36L, tolerance = testthat_tolerance())
  expect_equal(a$nsamp, 800, tolerance = testthat_tolerance())
})

test_that("plncar: weights as spwt-style list and as a matrix agree", {
  s <- pc_dat()
  ij <- which(s$w == 1, arr.ind = TRUE)
  wl <- list(n = 36, i = ij[, 1], j = ij[, 2])
  a <- plncar(s$y, NULL, s$w, nsamp = 50, burn = 50, seed = 1)
  b <- plncar(s$y, NULL, wl, nsamp = 50, burn = 50, seed = 1)
  expect_identical(a$draws, b$draws)
  expect_equal(ncol(a$draws), 1L, tolerance = testthat_tolerance())
})

test_that("plncar: refusals in words", {
  s <- pc_dat()
  w <- s$w
  w[1, ] <- w[, 1] <- 0
  expect_error(plncar(s$y, NULL, w, nsamp = 5, burn = 0), "area 1 has no")
  w2 <- matrix(0, 36, 36)
  w2[cbind(1:35, 2:36)] <- 1
  w2 <- w2 + t(w2)
  w2[18, 19] <- w2[19, 18] <- 0
  expect_error(plncar(s$y, NULL, w2, nsamp = 5, burn = 0), "connected")
  w3 <- s$w
  w3[1, 2] <- 0
  expect_error(plncar(s$y, NULL, w3, nsamp = 5, burn = 0), "symmetric")
  expect_error(plncar(-s$y, NULL, s$w, nsamp = 5), "whole counts")
  expect_error(plncar(s$y, NULL, s$w, e = rep(0, 36), nsamp = 5),
               "positive exposures")
  expect_error(plncar(s$y, NULL, s$w[-1, -1], nsamp = 5), "one row")
  expect_error(plncar(s$y, NULL, s$w, b0 = 0, nsamp = 5), "positive")
})
