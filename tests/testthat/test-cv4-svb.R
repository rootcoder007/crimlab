# dynirt(): the checks of its prior arguments (src/svb.cpp).

test_that("dynirt() checks the prior variances", {
  set.seed(1)
  V <- matrix(rbinom(60, 1, 0.5), 6)
  period <- rep(1:2, 5)
  expect_error(dynirt(V, period, nsamp = 5, burn = 0, B0 = -1),
               "`B0` must be one number")
  expect_error(dynirt(V, period, nsamp = 5, burn = 0, E0 = 0),
               "`E0` must be one number")
})
