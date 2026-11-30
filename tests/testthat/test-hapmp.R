# hapmp(): equation 11.4 of the handbook, theta + (1 - theta) pi, by hand.

test_that("hapmp gives the unseen-haplotype bounds", {
  n <- 2e5
  r <- hapmp(0, n, mthd = "cp")
  expect_equal(r[["pi"]], 1 - 0.05^(1 / n), tolerance = 1e-12)
  expect_equal(signif(r[["mp"]], 3), 1.5e-5)
  r <- hapmp(0, n)
  expect_equal(r[["pi"]], 1 / (n + 1), tolerance = 1e-14)
  r <- hapmp(0, n, theta = 1e-5)
  expect_equal(r[["mp"]], 1e-5 + (1 - 1e-5) / (n + 1), tolerance = 1e-14)
  expect_equal(r[["lr"]], 1 / r[["mp"]], tolerance = 1e-14)
})

test_that("hapmp counts and bounds an observed haplotype", {
  r <- hapmp(c(3, 7), c(1000, 500), theta = 0.001, mthd = "count")
  expect_equal(r[["mp"]], 0.001 + 0.999 * c(3 / 1000, 7 / 500),
               tolerance = 1e-14)
  r <- hapmp(3, 1000, mthd = "cp", level = 0.99)
  # the bound is where the exact one-sided test of x <= 3 has p = 0.01
  expect_equal(stats::pbinom(3, 1000, r[["pi"]]), 0.01, tolerance = 1e-8)
  expect_equal(hapmp(5, 5, mthd = "cp")[["pi"]], 1,
      tolerance = testthat_tolerance())
  expect_equal(r[["log10lr"]], -log10(r[["mp"]]),
      tolerance = testthat_tolerance())
})

test_that("hapmp refuses bad input", {
  e <- function(expr, m) expect_error(expr, m, fixed = TRUE)
  e(hapmp(0, 10, mthd = "count"), "hapmp: `x` must be above 0 with mthd")
  e(hapmp(11, 10), "hapmp: `x` must not be above `n`.")
  e(hapmp(1.5, 10), "hapmp: `x` must be a whole number.")
  e(hapmp(1, 0), "hapmp: `n` must be at least 1.")
  e(hapmp(1, 10, theta = 1), "hapmp: `theta` must be below 1.")
  e(hapmp(1, 10, level = 1), "hapmp: `level` must be in (0, 1).")
  e(hapmp(1, 10, mthd = "x"), "hapmp: `mthd` must be one of")
})
