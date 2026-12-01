# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# ebsafe(): the checks of each argument, a site with too few rows, and the
# print with and without the index of effectiveness

test_that("ebsafe() refuses malformed arguments in words", {
  e <- function(expr, msg) expect_error(expr, msg, fixed = TRUE)
  e(ebsafe(c(1, 2), 3, 0.3),
    "`pred` must have one value per value of `obs`, 2")
  e(ebsafe(c(1, 2), c(3, 3), 0.3, year = 1),
    "`year` must have one value per row, 2")
  e(ebsafe(c(1, 2), c(3, 3), 0.3, after = c(1, 0)),
    "`after` must be TRUE or FALSE for each row, 2")
  e(ebsafe(c(1, 2), c(3, 3), c(0.3, 0.4), site = c(1, 1)),
    "`k` must be the same on every row of site 1")
  e(ebsafe(c(1, 2), c(3, 3), 0.3, site = c(1, 1), after = c(TRUE, TRUE)),
    "site 1 needs rows before")
  e(ebsafe(c(1, 2), c(3, 3), 0.3, site = c(1, 1), after = c(FALSE, FALSE)),
    "site 1 needs rows after")
  e(ebsafe(c(1, 2), c(3, 3), 0.3, site = c(1, 1), year = c(5, 5)),
    "site 1 has a year twice in one period")
  e(ebsafe(c(4, 0), c(3, 3), 0.3, site = c(1, 1), after = c(FALSE, TRUE)),
    "no collisions were observed after: no index")
})

test_that("print shows the table, and the index when there is one", {
  r <- ebsafe(c(9, 11, 4, 3), c(5, 5, 5.5, 5.5), 0.3, site = c(1, 1, 1, 1),
              year = 1:4, after = c(FALSE, FALSE, TRUE, TRUE))
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_identical(out[1L], "ebsafe: empirical Bayes estimates of 1 sites")
  expect_true(any(grepl("^index of effectiveness .*% change$", out)))
  s <- ebsafe(c(12, 11, 11), c(2.5, 2.5, 2.7), k = 0.3)
  out <- capture.output(print(s))
  expect_false(any(grepl("index of effectiveness", out, fixed = TRUE)))
})
