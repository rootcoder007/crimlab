# Formulas of the search theory pages.

test_that("lateral range, POD, optimal circle and the figure list", {
  W <- 1.3
  x <- c(0.4, 1, 2)
  expect_equal(as.vector(unclass(ltrlrng(x, W = W))),
               1 - exp(-W^2 / (4 * pi * x^2)),
               tolerance = 1e-14, ignore_attr = TRUE)
  C <- c(0.5, 1, 2)
  expect_equal(srchpod(C), 1 - exp(-C), tolerance = 1e-14,
               ignore_attr = TRUE)
  expect_equal(srchpod(C, model = "invcube"),
               2 * pnorm(sqrt(2) * sqrt(pi) * C / 2) - 1, tolerance = 1e-12,
               ignore_attr = TRUE)
  o <- optcrcsrch(sigma = 2, W = 1, effort = 30)
  R <- (4 * 4 * 30 / pi)^(1 / 4)
  u <- R^2 / 8
  expect_equal(o$pos, 1 - (1 + u) * exp(-u), tolerance = 1e-12)
  s <- srchscs(c(0.5, 0.3, 0.2), c(0.8, 0.5, 0))
  pos <- sum(c(0.5, 0.3, 0.2) * c(0.8, 0.5, 0))
  expect_equal(s$pos, pos, tolerance = 1e-14)
  expect_equal(nrow(srchfig()), 36, tolerance = testthat_tolerance())
  expect_equal(sum(srchfig()$how == "model"), 28,
      tolerance = testthat_tolerance())
})
