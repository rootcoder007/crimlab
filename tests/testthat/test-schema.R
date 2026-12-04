# SPDX-License-Identifier: AGPL-3.0-or-later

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
  d <- cl_code_schema(incidents())
  expect_s3_class(d, "data.frame")
  expect_identical(names(d)[1:12],
                   c("uid", "date", "year", "month", "day",
                     "offence_against", "offence_group", "offence_code",
                     "location_type", "longitude", "latitude", "geometry"))
  expect_identical(nrow(d), 3L)
})

test_that("the values are kept, typed and given geometry", {
  d <- cl_code_schema(incidents())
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
    expect_error(cl_code_schema(d[setdiff(names(d), nm)]), nm)
  }
})

test_that("every missing column is named at once", {
  d <- incidents()
  e <- expect_error(cl_code_schema(d[c("uid", "year", "longitude")]),
                    "month, day, date_single")
  expect_match(conditionMessage(e), "offence_against")
  expect_match(conditionMessage(e), "latitude")
})

test_that("something that is not a data frame is refused", {
  expect_error(cl_code_schema(list()), "data frame")
  expect_error(cl_code_schema(incidents()[[1]]), "data frame")
})

test_that("a date is built only where date_single is empty", {
  d <- incidents()
  expect_identical(cl_code_schema(d)$date,
                   as.Date(c("2020-01-05", "2020-02-06", "2021-03-01")))
})

test_that("an incomplete date is NA, not a guess", {
  d <- incidents()
  d$day[2] <- NA_integer_
  expect_identical(cl_code_schema(d)$date,
                   as.Date(c("2020-01-05", NA, "2021-03-01")))
})

test_that("counts and coordinates are coerced to their internal type", {
  d <- incidents()
  d$year <- as.character(d$year)
  d$longitude <- as.character(d$longitude)
  d$offence_code <- c(11L, 23L, 99L)
  out <- cl_code_schema(d)
  expect_identical(out$year, c(2020L, 2020L, 2021L))
  expect_identical(out$longitude, c(-73.95, -73.96, NA_real_))
  expect_identical(out$offence_code, c("11", "23", "99"))
})

test_that("a column that is not what it claims is refused by name", {
  d <- incidents()
  d$latitude <- c("40.8", "north", "40.82")
  expect_error(cl_code_schema(d), "latitude")
  d <- incidents()
  d$year <- c(2020L, 2020L, "soon")
  expect_error(cl_code_schema(d), "year")
  d <- incidents()
  d$date_single <- c(1, 2, 3)
  expect_error(cl_code_schema(d), "date_single")
})

test_that("other columns are carried through unchanged", {
  d <- incidents()
  d$force <- c("met", "met", "city")
  out <- cl_code_schema(d)
  expect_identical(out$force, c("met", "met", "city"))
  expect_identical(names(out)[13], "force")
})

test_that("no rows give an empty internal frame of the same shape", {
  d <- cl_code_schema(incidents()[0, ])
  expect_identical(nrow(d), 0L)
  expect_identical(names(d),
                   names(cl_code_schema(incidents()))[1:12])
  expect_type(d$geometry, "character")
})
