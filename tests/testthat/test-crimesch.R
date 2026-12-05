# SPDX-License-Identifier: GPL-3.0-or-later

# The eleven columns an open incident table carries, as its default return
# gives them: one row per offence, the counts and the two coordinates.
incidents <- function() {
  data.frame(
    uid = c("a1", "a2", "a3"),
    year = c(2020L, 2020L, 2021L),
    month = c(1L, 2L, NA),
    day = c(5L, 6L, NA),
    date_single = as.Date(c("2020-01-05", NA, "2021-03-01")),
    offence_against = c("person", "property", "society"),
    offence_group = c("violent", "theft", "disorder"),
    offence_code = c("11", "23", "99"),
    location_type = c("street", "home", "shop"),
    longitude = c(-73.95, -73.96, NA),
    latitude = c(40.8, 40.81, NA),
    stringsAsFactors = FALSE
  )
}

test_that("the eleven columns come back in the internal form", {
  d <- crimesch(incidents())
  expect_s3_class(d, "data.frame")
  expect_identical(names(d)[1:12],
                   c("uid", "date", "year", "month", "day",
                     "offence_against", "offence_group", "offence_code",
                     "location_type", "longitude", "latitude", "geometry"))
  expect_identical(nrow(d), 3L)
})

test_that("the values are kept, typed and given geometry", {
  d <- crimesch(incidents())
  expect_identical(d$uid, c("a1", "a2", "a3"))
  expect_identical(d$year, c(2020L, 2020L, 2021L))
  expect_identical(d$month, c(1L, 2L, NA_integer_))
  expect_identical(d$offence_group, c("violent", "theft", "disorder"))
  expect_identical(d$longitude, c(-73.95, -73.96, NA_real_))
  expect_identical(d$geometry,
                   c("POINT (-73.95 40.8)", "POINT (-73.96 40.81)",
                     NA_character_))
})

test_that("a missing column is named, not guessed at", {
  need <- c("uid", "year", "month", "day", "date_single", "offence_against",
            "offence_group", "offence_code", "location_type", "longitude",
            "latitude")
  d <- incidents()
  for (nm in need) {
    # no name here is a regular expression
    expect_error(crimesch(d[setdiff(names(d), nm)]), nm)
  }
})

test_that("every missing column is named at once", {
  d <- incidents()
  e <- expect_error(crimesch(d[c("uid", "year", "longitude")]),
                    "month, day, date_single")
  expect_match(conditionMessage(e), "offence_against")
  expect_match(conditionMessage(e), "latitude")
})

test_that("something that is not a data frame is refused", {
  expect_error(crimesch(list()), "data frame")
  expect_error(crimesch(incidents()[[1]]), "data frame")
})

test_that("a date is built only where date_single is empty", {
  d <- incidents()
  expect_identical(crimesch(d)$date,
                   as.Date(c("2020-01-05", "2020-02-06", "2021-03-01")))
})

test_that("an incomplete date is NA, not a guess", {
  d <- incidents()
  d$day[2] <- NA_integer_
  expect_identical(crimesch(d)$date,
                   as.Date(c("2020-01-05", NA, "2021-03-01")))
})

test_that("counts and coordinates are coerced to their internal type", {
  d <- incidents()
  d$year <- as.character(d$year)
  d$longitude <- as.character(d$longitude)
  d$offence_code <- c(11L, 23L, 99L)
  out <- crimesch(d)
  expect_identical(out$year, c(2020L, 2020L, 2021L))
  expect_identical(out$longitude, c(-73.95, -73.96, NA_real_))
  expect_identical(out$offence_code, c("11", "23", "99"))
})

test_that("a column that is not what it claims is refused by name", {
  d <- incidents()
  d$latitude <- c("40.8", "north", "40.82")
  expect_error(crimesch(d), "latitude")
  d <- incidents()
  d$year <- c(2020L, 2020L, "soon")
  expect_error(crimesch(d), "year")
  d <- incidents()
  d$date_single <- c(1, 2, 3)
  expect_error(crimesch(d), "date_single")
})

test_that("a count that is not a whole number is refused by name", {
  d <- incidents()
  d$year <- c(2020, 2020.5, 2021)
  expect_error(crimesch(d), "whole numbers")
})

test_that("a date that is not a date is refused, not repaired", {
  # a month outside 1 to 12, a day outside the month, and a string R cannot
  # read as a date at all: whichever layer refuses it, nothing is invented
  for (bad in c("2020-13-05", "2020-02-30", "not a date")) {
    d <- incidents()
    d$date_single <- c(bad, "2020-02-06", "2021-03-01")
    expect_error(crimesch(d), info = bad)
  }
})

test_that("a month or day that names no date stops the reader", {
  d <- incidents()
  d$date_single <- as.Date(c(NA, NA, NA))
  d$month <- c(1L, 13L, 3L)
  expect_error(crimesch(d), "name no date")
  d <- incidents()
  d$date_single <- as.Date(c(NA, NA, NA))
  d$day <- c(5L, 32L, 1L)
  expect_error(crimesch(d), "name no date")
})

test_that("a factor column is read through its labels", {
  d <- incidents()
  d$offence_against <- factor(d$offence_against)
  out <- crimesch(d)
  expect_identical(out$offence_against,
                   c("person", "property", "society"))
})

test_that("a missing value in a text column is carried as NA", {
  d <- incidents()
  d$offence_code <- c("x", NA, "y")
  out <- crimesch(d)
  expect_identical(out$offence_code, c("x", NA, "y"))
})

test_that("other columns are carried through unchanged", {
  d <- incidents()
  d$force <- c("met", "met", "city")
  out <- crimesch(d)
  expect_identical(out$force, c("met", "met", "city"))
  expect_identical(names(out)[13], "force")
})

test_that("no rows give an empty internal frame of the same shape", {
  d <- crimesch(incidents()[0, ])
  expect_identical(nrow(d), 0L)
  expect_named(d, names(crimesch(incidents()))[1:12])
  expect_type(d$geometry, "character")
})
