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

# The indexes of the Crime Data Explorer, cut down from those it served.
fbijson <- c(
  "participation.json" = paste0(
    '{"publication-year": 2025, "locations": {',
    '"united-states": {"srs": true, "nibrs": true},',
    '"vermont": {"srs": true, "nibrs": {"initial-year": 2022}},',
    '"new-york": {"srs": true, "nibrs": {"initial-year": 1980,',
    ' "no-data-years": [1986, 1987]}},',
    '"oregon": {"srs": true, "nibrs": {"initial-year": 2030}},',
    '"atlantis": {"srs": false, "nibrs": {"initial-year": 2020}}}}'
  ),
  "states/states.json" = paste0(
    '{"results": [{"state_name": "Vermont", "state_abbr": "VT"},',
    '{"state_name": "New York", "state_abbr": "NY"},',
    '{"state_name": "Oregon", "state_abbr": "OR"}]}'
  ),
  "downloads/masters.json" = paste0(
    '[{"id": "reta", "text": "Return A", "minYear": 2023, "maxYear": 2025},',
    '{"id": "shr", "minYear": 2025, "maxYear": 2025},',
    '{"id": "bad", "minYear": 2025}]'
  ),
  "downloads/hate-crime.json" = paste0(
    '{"years": {"minYear": 2024, "maxYear": 2025}, "collections": [{"id":',
    ' "hatecrime", "downloads": {"2024": "additional-datasets/hate-crime/',
    'hate_crime_2024.zip", "2025": "additional-datasets/hate-crime/',
    'hate_crime_2025.zip"}}]}'
  ),
  "downloads/leoka.json" = paste0(
    '{"collections": [{"id": "feloniously-killed", "downloads": {"2023":',
    ' "LEOKA-Felonious-2023.zip"}}, {"id": "empty", "downloads": {}}]}'
  )
)

fbimock <- function(url, what, fn) {
  k <- sub(".*/webapp/assets/JSON/", "", url)
  if (k %in% names(fbijson)) {
    return(crimlab:::.odjson(fbijson[[k]]))
  }
  stop("no network in tests: ", url)
}

test_that("fbiblk() lists the NIBRS files from the participation index", {
  local_mocked_bindings(.srjson = fbimock)
  f <- fbiblk()
  expect_named(f, c("set", "file", "state", "year", "key", "url", "bytes"))
  # Vermont 2022-2025; New York from 1985 less 1986 and 1987; Oregon's
  # first year is after the publication year; Atlantis is no state
  ny <- setdiff(1985:2025, c(1986, 1987))
  expect_identical(f[["state"]], c(rep("VT", 4), rep("NY", length(ny))))
  expect_identical(f[["year"]], c(2022:2025, ny))
  expect_identical(f[["key"]][[1L]], "nibrs/incident/2022/VT-2022.zip")
  expect_identical(
    f[["url"]][[1L]],
    paste0("https://cde.ucr.cjis.gov/LATEST/s3/signedurl?key=",
           "nibrs%2Fincident%2F2022%2FVT-2022.zip")
  )
  expect_true(all(is.na(f[["bytes"]])))
  g <- fbiblk(state = c("vt", "NY"), year = c(1985, 2023))
  expect_identical(g[["key"]], c("nibrs/incident/2023/VT-2023.zip",
                                 "nibrs/incident/1985/NY-1985.zip",
                                 "nibrs/incident/2023/NY-2023.zip"))
  expect_identical(nrow(fbiblk(state = "TX")), 0L)
})

test_that("fbiblk() lists the master, hate crime and LEOKA files", {
  local_mocked_bindings(.srjson = fbimock)
  s <- fbiblk("srs")
  expect_identical(s[["key"]], c("master_files/reta/reta-2023.zip",
                                 "master_files/reta/reta-2024.zip",
                                 "master_files/reta/reta-2025.zip",
                                 "master_files/shr/shr-2025.zip"))
  expect_true(all(is.na(s[["state"]])))
  expect_identical(fbiblk("srs", year = 2024)[["file"]], "reta")
  h <- fbiblk("hate")
  expect_identical(h[["year"]], c(2024L, 2025L))
  expect_identical(h[["key"]][[2L]],
                   "additional-datasets/hate-crime/hate_crime_2025.zip")
  l <- fbiblk("leoka")
  expect_identical(l[["key"]], "leoka/2023/LEOKA-Felonious-2023.zip")
  expect_identical(l[["file"]], "feloniously-killed")
})

test_that("fbiblk() downloads by the signed address, or refuses", {
  src <- tempfile(fileext = ".zip")
  writeBin(charToRaw("PK not a real zip"), src)
  dir <- tempfile("fbiblk")
  dir.create(dir)
  sign <- function(url, what, fn) {
    if (grepl("/s3/signedurl", url, fixed = TRUE)) {
      k <- utils::URLdecode(sub(".*key=", "", url))
      if (grepl("2025", k)) return(list())
      return(stats::setNames(list(paste0("file://", src)), k))
    }
    fbimock(url, what, fn)
  }
  local_mocked_bindings(.srjson = sign)
  g <- fbiblk("leoka", dir = dir)
  expect_identical(g[["path"]], file.path(dir, "LEOKA-Felonious-2023.zip"))
  expect_identical(g[["bytes"]], file.size(src))
  expect_match(g[["sha256"]], "^[0-9a-f]{64}$")
  expect_true(file.exists(g[["path"]]))
  expect_error(fbiblk("leoka", dir = dir), "exists; `over = TRUE`")
  expect_identical(fbiblk("leoka", dir = dir, over = TRUE)[["sha256"]],
                   g[["sha256"]])
  expect_error(fbiblk("srs", year = 2025, dir = dir),
               "the FBI does not hold the file `master_files/reta/")
})

test_that("fbiblk() lists the research-ready copies without the network", {
  a <- fbiblk("alt")
  expect_named(a, c("title", "publisher", "doi", "url"))
  expect_identical(nrow(a), 8L)
  expect_identical(a[["doi"]][[4L]], "10.3886/E118281")
  expect_true(all(startsWith(a[["url"]], "https://")))
  expect_true(all(nchar(a[["url"]]) <= 72L))
})

test_that("fbiblk() refuses what it cannot list", {
  expect_error(fbiblk("cius"), "`set` must be one of")
  expect_error(fbiblk("srs", state = "VT"),
               "fbiblk: `state` is for the set \"nibrs\" only.", fixed = TRUE)
  expect_error(fbiblk(state = "Vermont"), "two-letter state abbreviations")
  expect_error(fbiblk(state = 5), "two-letter state abbreviations")
  expect_error(fbiblk(year = 2022.5), "`year` must be a whole number")
  expect_error(fbiblk(dir = tempfile()), "`dir` must be a folder that exists")
  expect_error(fbiblk(dir = c("a", "b")), "`dir` must be a folder")
  local_mocked_bindings(.srjson = function(url, what, fn) list(a = 1))
  expect_error(fbiblk(), "a list of files it cannot read")
})
