# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# the print methods of erlcyc(), erlinf(), erlrel() and erlisa(): each
# kind of rate, with and without patience, and each refusal of print

test_that("print.erlcyc shows a sinusoid or a step rate and the winner", {
  e <- erlcyc(lbar = 20, ra = 0.5, mu = 4, tgt = 0.2)
  out <- capture.output(r <- print(e))
  expect_identical(r, e)
  expect_match(out[1L], "^erlcyc: sinusoidal rate, mean 20, RA = 0.5")
  expect_true(any(grepl("^Winning method \\(Table 9 code ", out)))
  e$win <- 0
  expect_output(print(e), "none reliable")
  s <- erlcyc(lam = c(10, 30, 20, 5), mu = 4, tgt = 0.2, cyc = 8,
              rules = "savg", pat = 0.5, nrec = 16, nint = 8)
  out <- capture.output(print(s))
  expect_match(out[1L], "^erlcyc: step rate, mean 16.25.*, patience 0.5$")
  expect_true(any(grepl("^Share abandoning", out)))
})

test_that("print.erlinf shows the lag and damping of a sinusoid only", {
  i <- erlinf(lbar = 20, ra = 0.5, mu = 2, cyc = 24, n = 48)
  expect_output(expect_invisible(print(i)), "lag .*, damping ")
  s <- erlinf(lam = c(10, 30, 20, 5), mu = 0.7, cyc = 8, n = 8)
  out <- capture.output(print(s))
  expect_match(out, "^erlinf: mean load ")
  expect_false(grepl("damping", out, fixed = TRUE))
})

test_that("print.erlrel refuses an unknown rule and a missing winner", {
  r <- erlrel(mu = 4, rho = 2, ra = 1, plen = 2, tgt = 0.2,
              rules = c("savg", "smax"))
  expect_error(print(r, rule = "lmax"), "print: `rule` is not in the result.",
               fixed = TRUE)
  expect_output(print(r, rule = "smax"), "above 110% of target, smax")
  expect_error(print(r, what = "win"),
               "`what = \"win\"` needs the six rules savg to lmix",
               fixed = TRUE)
  w <- erlrel(mu = 4, rho = 2, ra = 1, plen = 2, tgt = 0.2)
  expect_output(print(w, what = "win"), "Winning rule: 0 none, 4 SIPP Avg")
})

test_that("print.erlisa says when the iterations did not converge", {
  s <- erlisa(lbar = 20, ra = 0, mu = 2, tgt = 0.2, pat = 0.5, nrec = 24,
              nint = 24)
  out <- capture.output(r <- print(s))
  expect_identical(r, s)
  expect_false(grepl("no convergence", out, fixed = TRUE))
  s$conv <- FALSE
  expect_output(print(s), "iterations \\(no convergence\\)")
})
