# The shared readers of R/fml.R (labels, reference groups, numbers and
# design matrices): what they return and the refusals they name.

test_that("labels: one column or several, crossed; refused when not labels", {
  expect_identical(levels(.fmlab(c("b", "a", "b"), 3, "grp", "f")), c("a", "b"))
  g <- .fmlab(data.frame(u = c("x", "y"), v = c(1, 2)), 2, "grp", "f")
  expect_identical(levels(g), c("x:1", "y:2"))
  expect_error(.fmlab(data.frame(), 2, "grp", "f"), "at least one column")
  expect_no_error(.fmlab(list(1), 1, "grp", "f"))
  expect_error(.fmlab(NULL, 2, "grp", "f"), "must be labels")
  expect_error(.fmlab(1:3, 2, "grp", "f"), "one value per row \\(2\\), not 3")
})

test_that("reference group: NULL, a label, a position; refused otherwise", {
  expect_identical(.fmref(NULL, c("a", "b"), "ref", "f"), 1L)
  expect_identical(.fmref("b", c("a", "b"), "ref", "f"), 2L)
  expect_identical(.fmref(2, c("a", "b"), "ref", "f"), 2L)
  expect_error(.fmref(c("a", "b"), c("a", "b"), "ref", "f"), "one label")
  expect_error(.fmref("z", c("a", "b"), "ref", "f"), "names no group: z")
})

test_that("numbers and design matrices", {
  expect_identical(.fmnum(c(1, Inf, 3), 3, "w", "f"), c(1, NA, 3))
  expect_error(.fmnum("a", 1, "w", "f"), "must be numeric")
  expect_error(.fmnum(1:2, 3, "w", "f"), "one value per row \\(3\\), not 2")
  m <- .fmmat(data.frame(a = 1:2, g = c("u", "v")), 2, "x", "f", fac = TRUE)
  expect_identical(colnames(m), c("a", "gv"))
  expect_identical(attr(m, "var"), c("a", "g"))
  expect_identical(dim(.fmmat(NULL, 3, "x", "f")), c(3L, 0L))
  expect_error(.fmmat(list(1), 1, "x", "f"), "a vector, a matrix")
  expect_error(.fmmat(1:2, 3, "x", "f"), "one row per case \\(3\\), not 2")
  expect_error(.fmmat(data.frame(g = "u"), 1, "x", "f"), "column `g` must be")
})
