# bartfx(moves = "all"): change and swap proposals; variable inclusion
# proportions (Bleich et al. 2014).

set.seed(27)
mx <- cbind(a = runif(80), b = runif(80), c = runif(80))
my <- 2 * (mx[, 1] > 0.5) + rnorm(80, sd = 0.3)

test_that("the default chain is unchanged and counts its splits", {
  f <- bartfx(mx, my, ntree = 10, ndpost = 60, nskip = 40, seed = 3)
  g <- bartfx(mx, my, ntree = 10, ndpost = 60, nskip = 40, seed = 3,
              moves = "bd")
  expect_identical(f$dtr, g$dtr)
  expect_identical(f$moves, "bd")
  expect_identical(dim(f$varcount), c(60L, 3L))
  expect_identical(colnames(f$varcount), c("a", "b", "c"))
  expect_true(all(f$varcount >= 0 & f$varcount == round(f$varcount)))
  expect_equal(sum(f$vip), 1, tolerance = testthat_tolerance())
  expect_named(which.max(f$vip), "a")
})

test_that("change and swap moves keep the posterior", {
  f <- bartfx(mx, my, ntree = 10, ndpost = 300, nskip = 100, seed = 4)
  g <- bartfx(mx, my, ntree = 10, ndpost = 300, nskip = 100, seed = 4,
              moves = "all")
  expect_false(identical(f$dtr, g$dtr))
  expect_lt(max(abs(f$fit$est - g$fit$est)), 0.25)
  expect_lt(abs(mean(f$sigma) - mean(g$sigma)), 0.05)
  expect_gt(g$acc, 0)
  expect_lte(g$acc, 1)
  expect_named(which.max(g$vip), "a")
  expect_error(bartfx(mx, my, moves = "cs"), "moves")
})

test_that("several classes sum the counts of their binary fits", {
  y3 <- factor(cut(mx[, 1], c(-Inf, 0.3, 0.7, Inf), labels = c("l", "m", "h")))
  f <- bartfx(mx, y3, "multinom", ntree = 5, ndpost = 30, nskip = 20,
              moves = "all")
  expect_identical(dim(f$varcount), c(30L, 3L))
  expect_equal(sum(f$vip), 1, tolerance = testthat_tolerance())
})
