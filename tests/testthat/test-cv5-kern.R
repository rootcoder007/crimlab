# Kernel branches reached by construction: the weighted quantile of the
# boosting kernel at the top of the range, and the two-sample
# Kolmogorov-Smirnov kernel on a missing value or an empty sample (its
# documented C contract; drftks() drops missing values before the call).

test_that("sgbst() quantile loss at alpha just below 1 takes the largest y", {
  # with alpha = 1 - 1e-13 the running weight reaches alpha times the
  # total only at the last value, within the kernel's 1e-12 margin, so
  # the search runs to its end and returns the largest value
  x <- data.frame(a = 1:8)
  y <- c(3, 1, 4, 1, 5, 9, 2, 6)
  r <- sgbst(x, y, fam = "quantile", alpha = 1 - 1e-13, ntree = 1,
             minnode = 1, bag = 1)
  expect_identical(r$f0, 9)
  expect_identical(r$fit, rep(9, 8))
})

test_that("the Kolmogorov-Smirnov kernel gives NaN for NaN or no values", {
  ks <- function(x, y) crimlab:::.pcall(19L, x, y)
  expect_identical(ks(c(1, NaN), c(1, 2)), c(NaN, NaN, 1))
  expect_identical(ks(c(1, 2), c(NaN, 2, 3)), c(NaN, NaN, 1.2))
  expect_identical(ks(numeric(0), c(1, 2)), c(NaN, NaN, 0))
  expect_identical(ks(c(1, 2, 3, 4), c(3, 4, 5, 6))[1L], 0.5)
})
