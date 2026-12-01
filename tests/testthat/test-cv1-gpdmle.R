# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# gpdmle(): the checks of a GEV fit, the print of both types and the
# quantile plot on both sides of the xi = 0 limit

test_that("gpdmle() refuses return periods and a degenerate fit", {
  set.seed(3)
  m <- apply(matrix(rnorm(400), 40), 1, max)
  expect_error(gpdmle(m, type = "gev", rp = 1),
               "`rp` must be above 1 block", fixed = TRUE)
  expect_error(gpdmle(c(1, 1, 1, 1, 1, 2), type = "gev", rp = 10),
               "the information matrix is not positive definite at the fit",
               fixed = TRUE)
})

test_that("print shows each type and a fit that did not converge", {
  set.seed(1)
  r <- gpdmle(rexp(200), u = 0.5, rp = 50)
  expect_output(expect_invisible(print(r)), "GPD fit to .* above u = 0.5")
  r$conv <- FALSE
  expect_output(print(r), "the optimiser did not converge")
  set.seed(3)
  g <- gpdmle(apply(matrix(rnorm(400), 40), 1, max), type = "gev", rp = 10)
  out <- capture.output(print(g))
  expect_match(out[1L], "^gpdmle: GEV fit to 40 values")
  expect_false(any(grepl("above u", out, fixed = TRUE)))
})

test_that("the quantile plot draws with xi at and away from zero", {
  set.seed(1)
  r <- gpdmle(rexp(200), u = 0.5, rp = 50)
  set.seed(3)
  g <- gpdmle(apply(matrix(rnorm(400), 40), 1, max), type = "gev", rp = 10)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_identical(plot(r), r)
  r0 <- r
  r0$par$est[2L] <- 0
  expect_invisible(plot(r0))
  expect_identical(plot(g), g)
  g0 <- g
  g0$par$est[3L] <- 0
  expect_invisible(plot(g0))
})
