# The formulas of the ebshr page, from their definitions.

test_that("ebshr: B* = v / (v + max(S_y - v, 0)), shrunk values, falls", {
  y <- c(2, 5, 9, 14, 3, 7)
  w <- c(1, 2, 1, 1, 3, 2)
  r <- ebshr(y, w = w)
  W <- sum(w)
  yb <- sum(w * y) / W
  sy <- sum(w * (y - yb)^2) / W
  st <- max(sy - yb, 0)
  b <- yb / (yb + st)
  expect_equal(unname(r$fit[["mean"]]), yb, tolerance = 1e-14)
  expect_equal(r$est$shrunk, (1 - b) * y + b * yb, tolerance = 1e-14)
  expect_equal(r$est$fall, b * (y - yb), tolerance = 1e-14)
})
