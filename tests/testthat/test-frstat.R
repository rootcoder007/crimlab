# frstat(): the ratio of erroneous-exclusion and erroneous-identification
# rates at a score (Neumann et al. 2021, sec. 13.6).

test_that("frstat empirical tails by hand", {
  s <- c(5, 6, 7, 8, 9)
  d <- c(1, 2, 3, 4, 6, 7)
  r <- frstat(c(6, 4.5, 10, 0), s, d)
  expect_equal(r$pex, c(2, 0, 5, 0) / 5, tolerance = testthat_tolerance())
  expect_equal(r$pid, c(2, 2, 0, 6) / 6, tolerance = testthat_tolerance())
  expect_equal(r$ratio, c((2 / 5) / (2 / 6), 0, Inf, 0),
      tolerance = testthat_tolerance())
  expect_equal(r$log10ratio, log10(r$ratio), tolerance = testthat_tolerance())
  # a distance: the tails reversed
  q <- frstat(6, s, d, dir = "low")
  expect_equal(c(q$pex, q$pid), c(4 / 5, 5 / 6),
      tolerance = testthat_tolerance())
  # no score in either tail: 0 / 0
  expect_true(is.nan(frstat(3, c(5, 6), c(1, 2))$ratio))
})

test_that("frstat normal tails", {
  s <- c(1.2, 2.5, 3.1, 2.2, 1.9)
  d <- c(-1, 0.3, -0.4, 0.8, -1.5, 0.1)
  r <- frstat(c(0.5, 2), s, d, "gauss")
  ps <- pnorm((c(0.5, 2) - mean(s)) / sd(s))
  pd <- 1 - pnorm((c(0.5, 2) - mean(d)) / sd(d))
  expect_equal(r$pex, ps, tolerance = 1e-14)
  expect_equal(r$pid, pd, tolerance = 1e-12)
  expect_equal(r$ratio, ps / pd, tolerance = 1e-12)
  # far tails keep their digits
  far <- frstat(8, s, d, "gauss")
  expect_gt(far$pid, 0)
  expect_equal(1 - pnorm((8 - mean(d)) / sd(d)), 0,
      tolerance = testthat_tolerance())
})

test_that("frstat is invariant to the order of the scores", {
  set.seed(3)
  s <- rnorm(30, 2)
  d <- rnorm(40)
  expect_equal(frstat(1, s, d), frstat(1, rev(s), sample(d)),
      tolerance = testthat_tolerance())
})

test_that("frstat refuses impossible inputs", {
  expect_error(frstat(1, 1, c(1, 2)), "at least two")
  expect_error(frstat(NA, c(1, 2), c(1, 2)))
  expect_error(frstat(1, c(1, Inf), c(1, 2)), "finite")
  expect_error(frstat(1, c(1, 1), c(1, 2), "gauss"), "vary")
})
