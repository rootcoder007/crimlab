# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# dynprb(): panels with no heterogeneity (sigma at 0, no likelihood ratio,
# a sign flip of sigma), the pooled probit without a maximum, the
# warnings and the print

cvdp <- function(n, nt, seed) {
  set.seed(seed)
  d <- data.frame(id = rep(seq_len(n), each = nt),
                  wave = rep(seq_len(nt), n))
  d$x <- rnorm(n * nt)
  e <- rnorm(n * nt)
  d$y <- 0
  for (i in seq_len(nrow(d))) {
    l <- if (d$wave[i] == 1) 0 else d$y[i - 1]
    d$y[i] <- as.numeric(0.5 * l - 0.4 * d$x[i] + e[i] > 0)
  }
  d
}

test_that("without heterogeneity sigma is 0 or above and the test is 1", {
  for (s in c(8, 11, 12, 13, 14)) {
    r <- dynprb(cvdp(40, 4, s), "id", "y", "wave", "x")
    k <- nrow(r$coef)
    expect_gte(r$coef$est[k], 0)
    expect_lt(r$coef$est[k], 1e-6)
    expect_identical(r$stat[["lr"]], 0)
    expect_identical(r$stat[["plr"]], 1)
  }
})

test_that("the pooled probit has no maximum when singular or separated", {
  expect_null(.dppool(cbind(1, 1, c(1, 2, 3, 4)), c(0, 1, 0, 1)))
  expect_null(.dppool(cbind(1, c(-2, -1, 1, 2)), c(0, 0, 1, 1)))
})

test_that("the warnings name a singular information or a failed step", {
  expect_warning(.dpwarn(list(conv = 0L), NULL, NA_real_, 12, "dynprb"),
                 "the information matrix is not positive definite",
                 fixed = TRUE)
  expect_warning(.dpwarn(list(conv = 0L), diag(2), NA_real_, 12, "dynprb"),
                 "no step raised it, or the iterations ran out", fixed = TRUE)
  expect_silent(.dpwarn(list(conv = 1L), diag(2), 0, 12, "dynprb"))
})

test_that("a fit without a covariance matrix has NA standard errors", {
  d <- cvdp(40, 4, 8)
  r <- dynprb(d, "id", "y", "wave", "x")
  a <- .dpin(d, "id", "y", "wave", "x", "dynprb")
  f <- .dpfit(a, r$pool$est, 12, 100, 1e-8)
  o <- .dpout(a, f, NULL, .dppool(a$Z, a$y), NA_real_, 12, 0.95)
  expect_true(all(is.na(o$coef$se)))
  expect_identical(o$coef$est, f$par)
})

test_that("print says when the fit did not converge", {
  r <- dynprb(cvdp(40, 4, 8), "id", "y", "wave", "x")
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_false(any(grepl("not converged", out, fixed = TRUE)))
  r$stat[["conv"]] <- 0
  expect_output(print(r), "\\(not converged\\)")
})
