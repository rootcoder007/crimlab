# ladrbd(): the map's worked example, the mechanism written as a loop,
# and the refusals.

test_that("ladrbd: the worked example", {
  r <- ladrbd(c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
  expect_s3_class(r, "ladrbd")
  expect_equal(r$tab$released, c(0.30, 0.30, 0.30, 0.25, 0.25, 0.20))
  expect_identical(r$tab$new, c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE))
  expect_equal(r$best, 0.2)
  expect_output(print(r), "ladrbd: 6 submissions, eta 0.01")
})

test_that("ladrbd: the mechanism by hand on random losses", {
  set.seed(1)
  L <- 0.3 - cumsum(abs(rnorm(50, 0, 0.004))) + rnorm(50, 0, 0.01)
  eta <- 0.005
  R <- Inf
  out <- numeric(50)
  for (t in 1:50) {
    if (L[t] < R - eta) R <- round(L[t] / eta) * eta
    out[t] <- R
  }
  expect_equal(ladrbd(L, eta)$tab$released, out,
      tolerance = testthat_tolerance())
  expect_equal(ladrbd(0.123, 0.05)$tab$released, 0.1)
})

test_that("ladrbd: refusals", {
  expect_error(ladrbd(c(0.1, NA)), "finite")
  expect_error(ladrbd(0.1, eta = 0), "positive")
  expect_error(ladrbd("a"), "numeric")
})
