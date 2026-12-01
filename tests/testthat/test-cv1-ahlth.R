# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# air pollution and health: the prints of attrfrac() and polbrdarea(),
# unknown pollutants in each form, PM2.5 by area, the checks of column
# names

cvarea <- function() {
  data.frame(fsa = c("A1", "B2"), exposure = c(18, 28),
             population = c(60000, 40000), brate = 0.008,
             stringsAsFactors = FALSE)
}

test_that("print.attrfrac shows the interval only when there is one", {
  a <- attrfrac(1.08, 0.7, 1.06, 1.09)
  out <- capture.output(v <- print(a))
  expect_identical(v, a)
  expect_match(out, "^Attributable fraction .*, 95% .* to ")
  b <- attrfrac(1.08, 0.7)
  expect_match(capture.output(print(b)), "exposed\\)$")
})

test_that("an unknown pollutant is named, or its class", {
  expect_error(polbrdn(28, 1, 0.008, 40000, poll = c("SO2", "O3")),
               "Unknown pollutant 'SO2,O3'", fixed = TRUE)
  expect_error(polbrdn(28, 1, 0.008, 40000, poll = list("x")),
               "Unknown pollutant 'list'", fixed = TRUE)
  expect_identical(.polkey(1), NA_character_)
  expect_error(polbrdarea(cvarea(), poll = "SO2"),
               "Unknown pollutant 'SO2'", fixed = TRUE)
})

test_that("PM2.5 by area matches polbrdn() row by row", {
  r <- polbrdarea(cvarea(), poll = "PM2.5", y = "ihd")
  b <- polbrdn(28, 1, 0.008, 40000, poll = "PM2.5", y = "ihd")
  expect_identical(r$attrcases[r$fsa == "B2"], b$attrcases)
  expect_identical(.pbakey("PM2.5", "stroke", FALSE, FALSE), c(1L, 2L))
  k <- .pbarow(1L, cvarea(), c("fsa", "exposure", "population", "brate"),
               "NO2", "allcause", FALSE, FALSE, "polbrdarea")
  expect_identical(k$attrcases, polbrdn(18, 1, 0.008, 60000)$attrcases)
})

test_that("print.polbrdarea gives the share only of positive cases", {
  t <- cvarea()
  r <- polbrdarea(t)
  out <- capture.output(v <- print(r))
  expect_identical(v, r)
  expect_match(out[1L], "^Pollution burden by area: 2 areas, .*%\\)$")
  t$brate <- 0
  z <- polbrdarea(t)
  expect_match(capture.output(print(z))[1L], "of 0 cases$")
})

test_that("column names: one, or one or more", {
  expect_error(.colnm(character(0), "x", "f", several = TRUE),
               "`x` must name one or more columns of `data`", fixed = TRUE)
  expect_error(.colnm(c("a", "b"), "x", "f"),
               "`x` must name one column of `data`", fixed = TRUE)
})
