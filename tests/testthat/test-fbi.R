# fbiget(), fbiblk() and nibjn() (R/fbi.R). No network: the addresses,
# the key's masking and the reading of the answers are tested on literal
# JSON shaped as the services answer (read from them on 2026-11-22); the
# NIBRS tables carry the column names of the FBI's files.

nbtabs <- function() {
  list(
    NIBRS_incident = data.frame(
      data_year = 2022, incident_id = c(1, 2, 3), agency_id = 7,
      incident_hour = c(12, 3, 22)
    ),
    NIBRS_OFFENSE = data.frame(
      data_year = 2022, offense_id = c(11, 12, 21, 31),
      incident_id = c(1, 1, 2, 3),
      offense_code = c("13A", "290", "23H", "999")
    ),
    NIBRS_OFFENSE_TYPE = data.frame(
      offense_code = c("13A", "23H", "290"),
      offense_name = c("Aggravated Assault", "All Other Larceny",
                       "Destruction/Damage/Vandalism of Property"),
      crime_against = c("Person", "Property", "Property"),
      offense_category_name = c("Assault Offenses", "Larceny/Theft Offenses",
                                "Destruction/Damage/Vandalism of Property")
    ),
    NIBRS_VICTIM = data.frame(
      data_year = 2022, victim_id = c(101, 102, 201),
      incident_id = c(1, 1, 2), age_num = c(34, 8, 61)
    ),
    NIBRS_OFFENDER = data.frame(offender_id = c(1001, 1002, 2001),
                                incident_id = c(1, 1, 9)),
    NIBRS_ARRESTEE = data.frame(arrestee_id = 5001, incident_id = 1),
    NIBRS_PROPERTY = data.frame(property_id = c(7001, 7002),
                                incident_id = c(2, 2)),
    NIBRS_VICTIM_OFFENSE = data.frame(
      victim_id = c(101, 101, 102, 201, 999),
      offense_id = c(11, 12, 11, 21, 11)
    )
  )
}

test_that("nibjn() joins at the offense, with names and counts", {
  r <- nibjn(nbtabs())
  expect_identical(r[["offense_id"]], c(11, 12, 21, 31))
  expect_identical(r[["offense_name"]][1:3],
                   c("Aggravated Assault",
                     "Destruction/Damage/Vandalism of Property",
                     "All Other Larceny"))
  expect_true(is.na(r[["offense_name"]][[4L]]))
  expect_identical(r[["crime_against"]][1:3],
                   c("Person", "Property", "Property"))
  # victims of each offense by victim_offense (the pair of victim 999 too)
  expect_identical(r[["nvic"]], c(3L, 1L, 1L, 0L))
  expect_identical(r[["nofr"]], c(2L, 2L, 0L, 0L))
  expect_identical(r[["narr"]], c(1L, 1L, 0L, 0L))
  expect_identical(r[["incident_hour"]], c(12, 12, 3, 22))
  expect_identical(
    attr(r, "unmatched"),
    c(incident = 0L, offense = 0L, victim = 0L, label = 1L, segment = 1L)
  )
  # without victim_offense, the victims of the incident
  t <- nbtabs()
  t[["NIBRS_VICTIM_OFFENSE"]] <- NULL
  expect_identical(nibjn(t)[["nvic"]], c(2L, 2L, 1L, 0L))
})

test_that("nibjn() joins at the incident and at the victim", {
  r <- nibjn(nbtabs(), "incident")
  expect_identical(r[["incident_id"]], c(1, 2, 3))
  expect_identical(r[["noff"]], c(2L, 1L, 1L))
  expect_identical(r[["nvic"]], c(2L, 1L, 0L))
  expect_identical(r[["nofr"]], c(2L, 0L, 0L))
  expect_identical(r[["narr"]], c(1L, 0L, 0L))
  expect_identical(r[["nprop"]], c(0L, 2L, 0L))
  v <- nibjn(nbtabs(), "victim")
  expect_identical(v[["victim_id"]], c(101, 101, 102, 201, 999))
  expect_identical(v[["offense_code"]], c("13A", "290", "13A", "23H", "13A"))
  expect_identical(v[["age_num"]], c(34, 34, 8, 61, NA))
  expect_identical(v[["agency_id"]], c(7, 7, 7, 7, NA))
  expect_identical(
    attr(v, "unmatched"),
    c(incident = 1L, offense = 0L, victim = 1L, label = 1L, segment = 1L)
  )
  # data_year is the victim's own
  expect_identical(sum(names(v) == "data_year"), 1L)
})

test_that("nibjn() reads the older layout and any case of names", {
  t <- nbtabs()
  names(t) <- tolower(names(t))
  off <- t[["nibrs_offense"]]
  off[["offense_type_id"]] <- c(5, 58, 7, 99)
  off[["offense_code"]] <- NULL
  names(off) <- toupper(names(off))
  t[["nibrs_offense"]] <- off
  t[["nibrs_offense_type"]][["offense_type_id"]] <- c(5, 7, 58)
  r <- nibjn(t)
  expect_identical(r[["offense_code"]], c("13A", "290", "23H", NA))
  expect_identical(attr(r, "unmatched")[["label"]], 1L)
  t[["nibrs_offense_type"]] <- NULL
  expect_error(nibjn(t), "has no column `offense_code`")
  # no offense_type: codes only
  u <- nbtabs()
  u[["NIBRS_OFFENSE_TYPE"]] <- NULL
  r <- nibjn(u)
  expect_false("offense_name" %in% names(r))
  expect_identical(attr(r, "unmatched")[["label"]], 0L)
  names(u) <- paste0(names(u), ".csv")
  expect_identical(nrow(nibjn(u, "incident")), 3L)
})

test_that("nibjn() refuses what it cannot join", {
  t <- nbtabs()
  expect_error(nibjn(1), "`tabs` must be a named list of data frames")
  expect_error(nibjn(t[[1L]]), "`tabs` must be a named list")
  expect_error(nibjn(unname(t)), "`tabs` must be a named list")
  expect_error(nibjn(list(a = 1)), "`tabs` must be a named list")
  expect_error(nibjn(t[-1L]),
               "no table `incident`, which unit \"offense\" needs")
  expect_error(nibjn(t[-2L], "victim"), "no table `offense`")
  expect_error(nibjn(t[-8L], "victim"), "no table `victim_offense`")
  expect_error(nibjn(t, "arrestee"), "`unit` must be one of")
  d <- t
  d[["NIBRS_incident"]][["incident_id"]] <- c(1, 1, 3)
  expect_error(nibjn(d), "`incident` holds a value of `incident_id` twice")
  d <- t
  d[["NIBRS_OFFENDER"]][["incident_id"]] <- NULL
  expect_error(nibjn(d), "the table `offender` has no column `incident_id`")
  d <- t
  d[["NIBRS_VICTIM_OFFENSE"]][["offense_id"]] <- NULL
  expect_error(nibjn(d), "the table `victim_offense` has no column")
})
