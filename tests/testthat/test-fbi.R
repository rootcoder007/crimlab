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
  # victim 999 is missing: its pair takes incident 1 from offense 11
  expect_identical(v[["incident_id"]], c(1, 1, 1, 2, 1))
  expect_identical(v[["agency_id"]], c(7, 7, 7, 7, 7))
  expect_identical(
    attr(v, "unmatched"),
    c(incident = 0L, offense = 0L, victim = 1L, label = 1L, segment = 1L)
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
    return(.odjson(fbijson[[k]]))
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
      if (grepl("2025", k, fixed = TRUE)) return(list())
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

# Answers of the interface, cut down from those it gave for Vermont.
cdesum <- paste0(
  '{"offenses": {"rates": {"Vermont Offenses": {"01-2022": 18.39,',
  ' "02-2022": 16.42}}, "actuals": {"Vermont Offenses": {"01-2022": 119,',
  ' "02-2022": null}}}, "tooltips": {"leftYAxisHeaders":',
  ' {"yAxisHeaderRates": "Offenses per 100,000 people"},',
  ' "Percent of Population Coverage": {"Vermont": {"01-2022": 100,',
  ' "02-2022": 98.83}}}, "cde_properties": {"max_data_date":',
  ' {"UCR": "11/2026"}}}'
)
cdepe <- paste0(
  '{"rates": {"Law Enforcement Employees per 1,000 People": {"2021": 2.14,',
  ' "2022": 2.23}}, "actuals": {"Male Officers": {"2021": 969,',
  ' "2022": 957}}}'
)
cdeag <- paste0(
  '{"ESSEX": [{"ori": "VT0050000", "counties": "ESSEX", "is_nibrs": true,',
  ' "latitude": 44.565365, "agency_name": "Essex County Sheriff\'s Office",',
  ' "nibrs_start_date": "2011-01-01"}], "ORANGE": [{"ori": "VT0090200",',
  ' "counties": "ORANGE", "is_nibrs": false, "latitude": null,',
  ' "agency_name": "Bradford Police Department",',
  ' "nibrs_start_date": null}]}'
)

# Sets FBI_API_KEY (NA unsets it) and returns the value it had.
keyset <- function(v) {
  old <- Sys.getenv("FBI_API_KEY", unset = NA)
  if (is.na(v)) Sys.unsetenv("FBI_API_KEY") else Sys.setenv(FBI_API_KEY = v)
  old
}

# A stand-in for the download: records what it was given, writes body.
cdemock <- function(body, seen) {
  function(url, dest, key, wait) {
    seen$url <- url
    seen$key <- key
    writeBin(charToRaw(body), dest)
    0L
  }
}

test_that("fbiget() builds the documented addresses", {
  u <- function(...) .fbiurl(..., fn = "fbiget")
  b <- "https://api.usa.gov/crime/fbi/cde/"
  expect_identical(u("summarized", "vt", "V", 2022, 2023, "counts"),
                   paste0(b, "summarized/state/VT/V?from=01-2022&to=12-2023"))
  expect_identical(u("summarized", NULL, "HOM", 2020, 2020, "counts"),
                   paste0(b, "summarized/national/HOM?from=01-2020&to=12-2020"))
  expect_identical(
    u("arrest", "VT0090200", NULL, 2022, 2022, "totals"),
    paste0(b, "arrest/agency/VT0090200/all?type=totals&from=01-2022&to=12-2022")
  )
  expect_identical(
    u("hate", "VT", "12", 2021, 2022, "counts"),
    paste0(b, "hate-crime/state/VT/12?type=counts&from=01-2021&to=12-2022")
  )
  expect_identical(
    u("nibrs", "VT", "13A", 2022, 2022, "counts"),
    paste0(b, "nibrs/state/VT/13A?type=counts&from=01-2022&to=12-2022")
  )
  expect_identical(
    u("shr", NULL, NULL, 2022, 2022, "counts"),
    paste0(b, "shr/national?type=counts&from=01-2022&to=12-2022")
  )
  expect_identical(
    u("property", "VT", "BUR", 2022, 2022, "counts"),
    paste0(b, "supplemental/state/VT/BUR?type=counts&from=01-2022&to=12-2022")
  )
  expect_identical(u("pe", NULL, NULL, 2021, 2022, "counts"),
                   paste0(b, "pe?from=2021&to=2022"))
  expect_identical(u("pe", "VT", NULL, 2021, 2022, "counts"),
                   paste0(b, "pe/VT?from=2021&to=2022"))
  expect_identical(u("pe", "vt0090200", NULL, 2021, 2022, "counts"),
                   paste0(b, "pe/VT/VT0090200?from=2021&to=2022"))
  expect_identical(u("agency", "VT", NULL, NULL, NULL, "counts"),
                   paste0(b, "agency/byStateAbbr/VT"))
})

test_that("fbiget() sends the key in a header and keeps it out", {
  seen <- new.env()
  local_mocked_bindings(.fbidl = cdemock(cdesum, seen))
  old <- keyset("abcDEF123456")
  on.exit(keyset(old), add = TRUE)
  r <- fbiget("summarized", "VT", "V", from = 2022)
  expect_identical(seen$key, "abcDEF123456")
  expect_false(grepl("abcDEF123456", seen$url, fixed = TRUE))
  s <- attr(r, "source")
  expect_named(s, c("url", "fetched"))
  expect_identical(s[["url"]], seen$url)
  expect_false(any(grepl("abcDEF", s, fixed = TRUE)))
  expect_match(s[["fetched"]], "^[0-9]{4}-[0-9]{2}-[0-9]{2} .* UTC$")
  # the argument wins over the environment
  fbiget("summarized", "VT", "V", from = 2022, key = "other_key-1")
  expect_identical(seen$key, "other_key-1")
})

test_that("fbiget() masks the key in every refusal, given as a message", {
  k <- "abcDEF123456"
  old <- keyset(k)
  on.exit(keyset(old), add = TRUE)
  fail <- function(m) function(url, dest, key, wait) stop(m, key)
  local_mocked_bindings(
    .fbidl = fail("cannot open URL: HTTP status was '403 Forbidden' ")
  )
  e <- tryCatch(fbiget("summarized", "VT", "V", from = 2022),
                message = conditionMessage)
  expect_match(e, "refused the key (403)", fixed = TRUE)
  expect_false(grepl(k, e, fixed = TRUE))
  local_mocked_bindings(.fbidl = fail("HTTP status was '400 Bad Request' "))
  e <- tryCatch(fbiget("summarized", "VT", "V", from = 2022),
                message = conditionMessage)
  expect_match(e, "refused the request (400)", fixed = TRUE)
  expect_false(grepl(k, e, fixed = TRUE))
  local_mocked_bindings(.fbidl = fail("Timeout was reached, key "))
  e <- tryCatch(fbiget("summarized", "VT", "V", from = 2022),
                message = conditionMessage)
  expect_match(e, "did not answer within 60 seconds")
  local_mocked_bindings(.fbidl = fail("something odd, key "))
  e <- tryCatch(fbiget("summarized", "VT", "V", from = 2022),
                message = conditionMessage)
  expect_match(e, "<key>", fixed = TRUE)
  expect_false(grepl(k, e, fixed = TRUE))
  local_mocked_bindings(.fbidl = function(url, dest, key, wait) 1L)
  expect_message(r <- fbiget("summarized", "VT", "V", from = 2022),
                 "could not be downloaded")
  expect_null(r)
  local_mocked_bindings(.fbidl = cdemock("<html>", new.env()))
  expect_error(fbiget("summarized", "VT", "V", from = 2022),
               "answered with something that is not JSON")
  expect_identical(.fbimask("a k b k", "k"), "a <key> b <key>")
})

test_that("fbiget() flattens the series of an answer", {
  seen <- new.env()
  local_mocked_bindings(.fbidl = cdemock(cdesum, seen))
  old <- keyset("abc")
  on.exit(keyset(old), add = TRUE)
  r <- fbiget("summarized", "VT", "V", from = 2022)
  expect_named(r, c("table", "series", "period", "year", "month", "value"))
  expect_identical(
    unique(r[["table"]]),
    c("offenses/rates", "offenses/actuals",
      "tooltips/Percent of Population Coverage")
  )
  expect_identical(r[["period"]][1:2], c("01-2022", "02-2022"))
  expect_identical(r[["year"]][1:2], c(2022L, 2022L))
  expect_identical(r[["month"]][1:2], c(1L, 2L))
  expect_identical(r[["value"]], c(18.39, 16.42, 119, NA, 100, 98.83))
  local_mocked_bindings(.fbidl = cdemock(cdepe, seen))
  p <- fbiget("pe", "VT", from = 2021, to = 2022)
  expect_identical(p[["series"]][[3L]], "Male Officers")
  expect_identical(p[["year"]], c(2021L, 2022L, 2021L, 2022L))
  expect_true(all(is.na(p[["month"]])))
  local_mocked_bindings(.fbidl = cdemock("{}", seen))
  e <- fbiget("shr", "VT", from = 2022)
  expect_identical(nrow(e), 0L)
  expect_named(e, c("table", "series", "period", "year", "month", "value"))
})

test_that("fbiget() gives the agencies of a state", {
  seen <- new.env()
  local_mocked_bindings(.fbidl = cdemock(cdeag, seen))
  old <- keyset("abc")
  on.exit(keyset(old), add = TRUE)
  a <- fbiget("agency", "VT")
  expect_identical(a[["ori"]], c("VT0050000", "VT0090200"))
  expect_identical(a[["is_nibrs"]], c(TRUE, FALSE))
  expect_identical(a[["latitude"]], c(44.565365, NA))
  expect_identical(a[["nibrs_start_date"]], c("2011-01-01", NA))
  expect_identical(a[["agency_name"]][[1L]], "Essex County Sheriff's Office")
  local_mocked_bindings(.fbidl = cdemock("{}", seen))
  expect_identical(nrow(fbiget("agency", "VT")), 0L)
})

test_that("fbiget() refuses what it cannot ask", {
  old <- keyset("abc")
  on.exit(keyset(old), add = TRUE)
  expect_error(fbiget("crime"), "`what` must be one of")
  expect_error(fbiget(type = "rates"), "`type` must be one of")
  expect_error(fbiget("summarized", "Vermont", "V", 2022), "`place` must be")
  expect_error(fbiget("summarized", c("VT", "NY"), "V", 2022),
               "`place` must be")
  expect_error(fbiget("agency"), "must be a state for what = \"agency\"")
  expect_error(fbiget("agency", "VT0090200"), "must be a state")
  expect_error(fbiget("nibrs", "VT", from = 2022),
               "fbiget: `offense` is needed for what = \"nibrs\".",
               fixed = TRUE)
  expect_error(fbiget("shr", "VT", "V", 2022), "`offense` is not used")
  expect_error(fbiget("summarized", "VT", "VIOLENT", 2022),
               "`offense` must be one code")
  expect_error(fbiget("summarized", "VT", c("V", "P"), 2022),
               "`offense` must be one code")
  expect_error(fbiget("summarized", "VT", "V"), "`from` is needed")
  expect_error(fbiget("summarized", "VT", "V", 22), "`from` must be between")
  expect_error(fbiget("summarized", "VT", "V", 2022.5), "whole number")
  expect_error(fbiget("summarized", "VT", "V", 2023, 2022),
               "`from` must not be after `to`")
  expect_error(fbiget("summarized", "VT", "V", 2022, wait = 0),
               "`wait` must be one positive number")
  keyset("")
  expect_error(fbiget("summarized", "VT", "V", 2022),
               "no key: set the environment variable FBI_API_KEY")
  e <- tryCatch(fbiget("summarized", "VT", "V", 2022, key = "a b\r\nX: 1"),
                error = conditionMessage)
  expect_match(e, "`key` must be letters, digits, - and _ only", fixed = TRUE)
  expect_false(grepl("X: 1", e, fixed = TRUE))
  expect_error(fbiget("summarized", "VT", "V", 2022, key = NA_character_),
               "no key")
})
