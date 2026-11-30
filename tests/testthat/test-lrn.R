# The shared readers of R/lrn.R (the learners' x, newx, weights and
# folds) and the refusals they name.

test_that("x and newx: matrices or data frames, the same columns", {
  x <- cbind(a = c(1, 2, 3), b = c(4, 5, 6))
  xi <- .lrnx(x, "f")
  expect_identical(xi$nm, c("a", "b"))
  expect_error(.lrnx(x[1, , drop = FALSE], "f"), "at least two rows")
  expect_error(.lrnx(list(a = 1:3), "f"), "a numeric matrix or a data frame")
  expect_error(.lrnx(data.frame(a = 1:3, b = I(list(1, 2, 3))), "f"),
               "column `b` of `x` must be numbers or categories")
  expect_error(.lrnnew(x[, 1, drop = FALSE], xi, "f"), "the 2 columns")
  z <- x
  colnames(z) <- c("b", "a")
  expect_error(.lrnnew(z, xi, "f"), "must be those of `x`, in order: a, b")
})

test_that("weights and folds", {
  expect_identical(.lrnw(NULL, 3, "f"), c(1, 1, 1))
  expect_error(.lrnw(c(1, 1), 3, "f"), "one value per row of `x`, 3")
  expect_error(.lrnw(c(1, 0, 0), 3, "f"), "positive in at least two rows")
  expect_error(.lrnfold(9, 4, 1, rep(TRUE, 4), "f"), "from 2 to the 4 rows")
  expect_error(.lrnfold(c(1, 2), 4, 1, rep(TRUE, 4), "f"),
               "one fold per row of `x`, 4")
})
