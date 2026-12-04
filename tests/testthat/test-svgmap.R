# SPDX-License-Identifier: GPL-3.0-or-later

pts <- data.frame(lon = c(-0.13, -0.12, -0.11),
                  lat = c(51.50, 51.51, 51.52))

test_that("a specification becomes one HTML document", {
  s <- lfspec(spobj(pts))
  h <- svgmap(s)
  expect_type(h, "character")
  expect_length(h, 1L)
  expect_match(h, "^<!DOCTYPE html>")
  expect_match(h, "</html>$")
})

test_that("there is one circle per point and no network at all", {
  h <- svgmap(lfspec(spobj(pts)))
  n <- lengths(regmatches(h, gregexpr("<circle", h, fixed = TRUE)))
  expect_identical(n, 3L)
  expect_false(grepl("http://|https://|src=", h))
})

test_that("the coordinates are carried, not just the count", {
  h <- svgmap(lfspec(spobj(pts)))
  expect_match(h, "data-lon=\"-0.13\"")
  expect_match(h, "51.5")
})

test_that("a missing coordinate is dropped rather than drawn at zero", {
  # built by hand: spobj() refuses a non-finite coordinate, which is right,
  # so the guard is exercised on the specification directly
  s <- lfspec(spobj(pts))
  s$points <- rbind(s$points, c(NA, NA))
  h <- svgmap(s)
  n <- lengths(regmatches(h, gregexpr("<circle", h, fixed = TRUE)))
  expect_identical(n, 3L)
})

test_that("the file is written and returned", {
  f <- tempfile(fileext = ".html")
  out <- svgmap(lfspec(spobj(pts)), file = f)
  expect_identical(out, f)
  expect_true(file.exists(f))
  expect_gt(file.info(f)$size, 1000)
})

test_that("input is checked", {
  expect_error(svgmap(list()), "must come from lfspec")
  s <- lfspec(spobj(pts))
  s$points <- 1:3
  expect_error(svgmap(s), "two-column matrix")
  s <- lfspec(spobj(pts))
  s$zoom <- NULL
  expect_error(svgmap(s), "needs a centre and a zoom")
})

test_that("a title is escaped, not injected", {
  s <- lfspec(spobj(pts))
  h <- svgmap(s, title = "a < b & c")
  expect_match(h, "a &lt; b &amp; c")
})
