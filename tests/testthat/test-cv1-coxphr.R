# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# coxphr(): the forms of `x` and their refusals, a singular information
# matrix, a stratum without events, no comparable pairs, and the print

cxd <- function() {
  list(t = c(1, 2, 3, 3, 5, 6, 7, 8, 8, 9, 12),
       e = c(0, 1, 0, 1, 1, 0, 1, 1, 0, 1, 1),
       a = c(0, 1, 0, 1, 1, 0, 1, 0, 0, 1, 0),
       z = c(3, 1, 4, 1, 5, 9, 2, 6, 5, 3, 5))
}

test_that("the covariates come as a matrix, a list or a data frame", {
  d <- cxd()
  r <- coxphr(d$t, d$e, cbind(d$a, d$z))
  expect_identical(r$coef$term, c("x1", "x2"))
  l <- coxphr(d$t, d$e, list(d$a, d$z))
  expect_identical(l$coef$term, c("x1", "x2"))
  expect_identical(l$coef$est, r$coef$est)
})

test_that("coxphr() refuses malformed covariates in words", {
  d <- cxd()
  e <- function(x, msg) expect_error(coxphr(d$t, d$e, x), msg, fixed = TRUE)
  e(stats::setNames(data.frame(d$a, d$z), c("a", "a")),
    "`x` has two columns named a")
  e(list(a = d$a, z = d$z[-1L]), "`x` must be columns of one length")
  e(data.frame(a = d$a, z = replace(d$z, 2L, Inf)),
    "column `z` of `x` must be finite")
  e(data.frame(a = d$a, z = as.Date("2020-01-01") + d$z),
    "column `z` of `x` must be numbers, text, logical or a factor")
  expect_error(coxphr(d$t, d$e, data.frame(a = d$a[-1L]), coef = c(a = 0.5)),
               "must hold covariates, one row per time (11)", fixed = TRUE)
})

test_that("a singular information matrix gives conv 0 and a warning", {
  d <- cxd()
  b <- replace(d$a, 1L, 1)
  expect_warning(r <- coxphr(d$t, d$e, cbind(a = d$a, b = b)),
                 "the information matrix is not positive definite")
  expect_identical(r$conv, 0L)
  expect_true(all(is.na(r$coef$se)))
  # a covariate seen only before the first event: no information at all
  expect_warning(s <- coxphr(d$t, d$e, cbind(a = d$a, z = c(1, rep(0, 10)))),
                 "the likelihood has no maximum in z")
  expect_identical(s$conv, 0L)
})

test_that("a stratum without events has no risk; no pairs, no concordance", {
  d <- cxd()
  st <- rep(c("p", "q"), length.out = 11L)
  r <- coxphr(d$t, ifelse(st == "q", 0, d$e), d$z, strata = st, at = 5)
  expect_true(all(r$risk$risk[r$risk$strata == "q"] == 0))
  expect_true(all(r$risk$risk[r$risk$strata == "p"] > 0))
  expect_warning(k <- coxphr(d$t, c(rep(0, 10), 1), d$a))
  expect_identical(unname(k$conc), c(NA, NA, 0, 0, 0))
})

test_that("print shows clusters, given coefficients and no convergence", {
  d <- cxd()
  cl <- rep(1:4, length.out = 11L)
  r <- coxphr(d$t, d$e, d$z, clus = cl)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^coxphr: 11 rows, 7 events, 4 clusters; efron ties$")
  f <- coxphr(d$t, d$e, data.frame(z = d$z), coef = c(z = 0.1))
  expect_output(print(f), "; coefficients as given")
  expect_warning(s <- coxphr(d$t, d$e, cbind(a = d$a, b = replace(d$a, 1, 1))))
  expect_output(print(s), "efron ties \\(not converged\\)")
})
