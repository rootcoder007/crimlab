# ladder(): the map's worked example, the mechanism written as a loop,
# and the refusals.

test_that("ladder: the worked example", {
  r <- ladder(c(0.30, 0.29, 0.295, 0.25, 0.249, 0.20), eta = 0.01)
  expect_s3_class(r, "ladder")
  expect_equal(r$tab$released, c(0.30, 0.30, 0.30, 0.25, 0.25, 0.20))
  expect_identical(r$tab$new, c(TRUE, FALSE, FALSE, TRUE, FALSE, TRUE))
  expect_equal(r$best, 0.2)
  expect_output(print(r), "ladder: 6 submissions, eta 0.01")
})

test_that("ladder: the mechanism by hand on random losses", {
  set.seed(1)
  L <- 0.3 - cumsum(abs(rnorm(50, 0, 0.004))) + rnorm(50, 0, 0.01)
  eta <- 0.005
  R <- Inf
  out <- numeric(50)
  for (t in 1:50) {
    if (L[t] < R - eta) R <- round(L[t] / eta) * eta
    out[t] <- R
  }
  expect_equal(ladder(L, eta)$tab$released, out)
  expect_equal(ladder(0.123, 0.05)$tab$released, 0.1)
})

test_that("ladder: refusals", {
  expect_error(ladder(c(0.1, NA)), "finite")
  expect_error(ladder(0.1, eta = 0), "positive")
  expect_error(ladder("a"), "numeric")
})
