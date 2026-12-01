# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# the FBI helpers: victims whose table has no incident, a state with no
# year to fetch, and the download itself on a local file (no network)

test_that("victims without an incident column take it from the offense", {
  off <- data.frame(offense_id = 1:2, incident_id = c(10, 20))
  t <- list(victim_offense = data.frame(victim_id = c(1, 2),
                                        offense_id = c(2, 1)),
            victim = data.frame(victim_id = 1:2, age = c(30, 40)))
  p <- .nbvic(off, t, off$offense_id, "fbinb")
  expect_identical(p$incident_id, c(20, 10))
  expect_identical(p$age, c(30, 40))
  expect_identical(attr(p, "miss"), c(0L, 0L))
})

test_that("a state whose every year has no data has no file", {
  n <- list(`initial-year` = 2020, `no-data-years` = list(2020, 2021))
  expect_null(.fbiloc(n, "VT", 2021))
  n <- list(`initial-year` = 2020, `no-data-years` = list(2020))
  r <- .fbiloc(n, "VT", 2021)
  expect_identical(nrow(r), 1L)
})

test_that("the download writes the file and restores the timeout", {
  src <- tempfile(fileext = ".txt")
  dest <- tempfile(fileext = ".txt")
  on.exit(unlink(c(src, dest)))
  writeLines(c("a", "b"), src)
  old <- getOption("timeout")
  expect_identical(.fbidl(paste0("file://", src), dest, "k1", 5), 0L)
  expect_identical(readLines(dest), c("a", "b"))
  expect_identical(getOption("timeout"), old)
})
