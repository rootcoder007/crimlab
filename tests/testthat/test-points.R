# SPDX-License-Identifier: AGPL-3.0-or-later

test_that("points come out as WKT", {
  expect_equal(cl_points(c(1, 2), c(3, 4)),
               c("POINT (1 3)", "POINT (2 4)"))
  expect_equal(cl_points(-73.95, 40.8), "POINT (-73.95 40.8)")
})

test_that("a missing coordinate gives NA, not a point at the origin", {
  expect_equal(cl_points(c(1, NA), c(3, 4)),
               c("POINT (1 3)", NA_character_))
  expect_equal(cl_points(NA_real_, NA_real_), NA_character_)
})

test_that("length zero and length mismatch behave", {
  expect_equal(cl_points(numeric(0), numeric(0)), character(0))
  expect_error(cl_points(c(1, 2), 3), "differ in length")
})

test_that("non-numeric input is refused", {
  expect_error(cl_points("a", "b"), "must be numeric")
})

test_that("no scientific notation and no trailing zeros", {
  expect_equal(cl_points(1e-7, 2), "POINT (0.0000001 2)")
  expect_equal(cl_points(100, 200), "POINT (100 200)")
})

test_that("a crs is recorded when given", {
  p <- cl_points(1, 2, crs = 4326)
  expect_equal(attr(p, "crs"), 4326)
})

test_that("a coordinate is written alone, not padded to its neighbours", {
  expect_equal(cl_points(rep(-73.95, 2), c(40.8, 40.81)),
               c("POINT (-73.95 40.8)", "POINT (-73.95 40.81)"))
  expect_equal(cl_points(c(1, 1.5), c(2, 2)),
               c("POINT (1 2)", "POINT (1.5 2)"))
})
