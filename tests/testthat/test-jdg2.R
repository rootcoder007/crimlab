# The shared readers of R/jdg2.R: numbers, 0/1 flags, labels and the
# outcome matrix, one per case, and the refusals they name.

test_that("case vectors: what they read and what they refuse", {
  expect_identical(.j2v(c(1, NaN), "s", "f", 2), c(1, NA))
  expect_identical(.j2v(c(NA, NA), "s", "f", 2), c(NA_real_, NA_real_))
  expect_error(.j2v(c(1, Inf), "s", "f", 2), "`s` must be finite")
  expect_error(.j2v("a", "s", "f", 1), "numbers, one per case, 1")
  expect_identical(.j2b(c(1, 0, NA), "rel", "f", 3), c(TRUE, FALSE, NA))
  expect_error(.j2b(c(2, 0), "rel", "f", 2), "0 or 1 \\(or TRUE or FALSE\\)")
  expect_identical(.j2l(factor(c("a", "b")), "g", "f", 2), c("a", "b"))
  expect_error(.j2l(list(1), "g", "f", 1), "labels \\(numbers, text")
})

test_that("the outcome matrix: named columns of 0, 1 and NA", {
  y <- .j2ym(c(1, 0, NA), "f", 3)
  expect_identical(colnames(y), "y")
  expect_identical(dim(.j2ym(data.frame(a = 0:1, b = 1:0), "f", 2)), c(2L, 2L))
  expect_error(.j2ym(c(2, 0), "f", 2), "0 or 1, one row per case, 2")
  m <- matrix(c(0:1, 1:0), 2L, dimnames = list(NULL, c("a", "a")))
  expect_error(.j2ym(m, "f", 2), "must have distinct names")
})
