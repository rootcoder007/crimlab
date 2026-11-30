# A tree of one leaf: no split can improve the criterion (one constant
# column). print(), predict() and plot() must still work, and so must the
# plots of a forest of such stumps.

test_that("cartr: a tree of a single leaf prints, forecasts and plots", {
  x <- matrix(1, 20, 1)
  y <- as.numeric(1:20)
  f <- cartr(x, y)
  expect_equal(nrow(f$tree), 1L, tolerance = testthat_tolerance())
  expect_identical(f$tree$var, "<leaf>")
  expect_equal(predict(f, matrix(c(1, 5), 2)), c(10.5, 10.5))
  expect_output(print(f), "1 leaves")
  g <- factor(rep(c("a", "a", "b"), length.out = 20))
  fc <- cartr(x, g)
  expect_identical(as.character(predict(fc, x[1:2, , drop = FALSE])),
               c("a", "a"))
  expect_equal(unname(predict(fc, x[1, , drop = FALSE], "prob")[1, ]),
               c(14, 6) / 20, tolerance = testthat_tolerance())
  pf <- tempfile(fileext = ".pdf")
  grDevices::pdf(pf)
  on.exit({
    grDevices::dev.off()
    unlink(pf)
  })
  expect_identical(plot(f), f)
  expect_identical(plot(fc), fc)
  r <- rfcls(x, g, ntree = 10)
  expect_identical(plot(r), r)
})
