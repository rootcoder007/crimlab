# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# cgba(): an empty table of sites, the print and the forest plot

cgd <- function() {
  list(tr = data.frame(xb = c(10, 4), xa = c(3, 5), pb = c(6, 3),
                       pa = c(2, 1.5)),
       cm = data.frame(xb = c(20, 8, 5), xa = c(9, 2, 3), pb = c(10, 4, 3),
                       pa = c(4, 2, 1)))
}

test_that("cgba() refuses a table without sites", {
  d <- cgd()
  expect_error(cgba(d$tr[0, ], d$cm, yrs = c(3, 1, 4, 2)),
               "`trt` must have at least one site", fixed = TRUE)
})

test_that("print of cgba() returns the result, plot the data drawn", {
  d <- cgd()
  r <- cgba(d$tr, d$cm, yrs = c(3, 1, 4, 2))
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^cgba: comparison-group before-after, 2 of 2")
  expect_true(any(grepl("^odds ratio .*safety effectiveness", out)))
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  # plot() returns the sites drawn, as most plot methods of the package
  p <- plot(r)
  expect_named(p, c("site", "lor", "lo", "hi"))
  expect_identical(p$lor, r$tab$lor[p$site])
})
