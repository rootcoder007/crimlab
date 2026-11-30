# The ROC hull of R/rskhul.R: the upper hull of a group's ROC points, and
# the point on it at a true-positive rate, mixing its two ends.

test_that("the upper hull and the rule at a true-positive rate", {
  p <- list(u = c(3, 2, 1), fp = c(0, 0.2, 0.5, 1), tp = c(0, 0.6, 0.7, 1))
  r <- .rkroc(p)
  expect_identical(r$up, c(1L, 2L, 4L))
  h <- .rkhinv(r, 0.6)
  expect_identical(h$i, 2L)
  expect_identical(h$w, 1)
})
