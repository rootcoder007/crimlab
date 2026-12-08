# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

# The reference rows of the network clients (cli/jweb.inc): each case a
# call of the installed R package whose requests are answered from saved
# answers instead of the network, written as a line of cli/test.tsv whose
# arguments carry those answers, with the address R asked for each, as
# `resp`. The command line, clab_jrun() and every binding that reads
# cli/test.tsv then check that they ask for the same addresses and read
# the same answers into the same result. The answers are small texts in
# the form each service documents (CKAN API guide, Socrata's views
# metadata, the ArcGIS REST API, Statistics Canada's WDS user guide, the
# FBI's Crime Data Explorer, data.crimlab.dev's manifest): invented
# datasets, no personal data. From the package root:
#   Rscript dev/clref-web.R [LIB] > rows.tsv
a <- commandArgs(TRUE)
if (length(a)) .libPaths(c(a[1L], .libPaths()))
suppressPackageStartupMessages(library(crimlab))

# the JSON writer of dev/clref.R
for (e in parse("dev/clref.R")) {
  if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.name(e[[2L]]) &&
        as.character(e[[2L]]) %in% c("esc", "one", "arr", "obj", "plain", "js")) {
    eval(e, globalenv())
  }
}

# R's transport, answered from q$ans in order; the addresses kept in q$got
q <- new.env()
take <- function(url) {
  if (!length(q$ans)) stop("no saved answer left for ", url, call. = FALSE)
  x <- q$ans[[1L]]
  q$ans <- q$ans[-1L]
  q$got[[length(q$got) + 1L]] <- c(list(url = url), x)
  x
}
fake <- function(url, destfile, ...) {
  x <- take(url)
  if (isTRUE(x$tmo)) warning(sprintf("URL '%s': Timeout of 60 seconds was reached", url), call. = FALSE)
  if (!identical(x$code, 200L)) {
    warning(sprintf("URL '%s': status was '%d %s'", url, x$code, "Error"), call. = FALSE)
  }
  writeBin(charToRaw(enc2utf8(x$body)), destfile)
  invisible(0L)
}
heads <- function(url, redirect = TRUE, ...) {
  # .odpause() asks for the headers of a 429 or 503 (Retry-After): none
  if (redirect) {
    return(structure("HTTP/2 503\r\n", status = 503L))
  }
  x <- take(url)
  h <- c(sprintf("HTTP/2 %d\r\n", x$code), if (!is.null(x$loc)) sprintf("location: %s\r\n", x$loc))
  attr(h, "status") <- x$code
  h
}
swap <- function(nm, f, env) {
  unlockBinding(nm, env)
  assign(nm, f, envir = env)
  lockBinding(nm, env)
}
swap("download.file", fake, asNamespace("utils"))
swap("curlGetHeaders", heads, baseenv())

# a data frame with a list column (odls(): columns): each cell an array
jsx <- function(r) {
  if (!is.data.frame(r) || !any(vapply(r, is.list, NA))) return(js(r))
  cols <- vapply(r, function(v) {
    if (is.list(v)) paste0("[", paste(vapply(v, arr, ""), collapse = ","), "]") else arr(unname(as.vector(v)))
  }, "")
  paste0("{", paste(sprintf("%s:%s", esc(names(r)), cols), collapse = ","), "}")
}

cases <- character(0)
row <- function(.f, ans, args, val) {
  resp <- lapply(q$got, function(g) g[intersect(c("url", "code", "body", "loc", "tmo"), names(g))])
  if (length(q$ans)) stop(.f, ": answers left over", call. = FALSE)
  # srcls() asks nothing and takes no `resp`
  if (.f != "srcls") args <- c(args, list(resp = resp))
  cases[length(cases) + 1L] <<- paste(.f, obj(args), val, sep = "\t")
}
ok <- function(.f, ans, ...) {
  q$ans <- ans
  q$got <- list()
  args <- list(...)
  r <- NULL
  utils::capture.output(r <- do.call(.f, args))
  row(.f, ans, args, jsx(r))
}
bad <- function(.f, ans, ...) {
  q$ans <- ans
  q$got <- list()
  args <- list(...)
  m <- tryCatch({
    utils::capture.output(do.call(.f, args))
    NULL
  }, error = conditionMessage)
  if (is.null(m)) stop("no error from ", .f, call. = FALSE)
  row(.f, ans, args, paste0("!", gsub("\n", "\\n", m, fixed = TRUE)))
}
a200 <- function(body) list(code = 200L, body = body)

# CKAN (data.ontario.ca)
pshow <- paste0(
  '{"help":"https://data.ontario.ca/api/3/action/help_show?name=package_show",',
  '"success":true,"result":{"name":"use-of-force-example","title":"Use of force",',
  '"license_title":"Open Government Licence - Ontario","resources":[',
  '{"name":"Use of force 2024","format":"CSV","url":"https://data.ontario.ca/f/uof-2024.csv",',
  '"last_modified":"2025-03-01T12:00:00.000000","created":"2025-02-01T09:30:00.000000","size":48213},',
  '{"name":"Data dictionary","format":"XLSX","url":"https://data.ontario.ca/f/uof-dict.xlsx",',
  '"last_modified":null,"created":"2025-02-01T09:31:00.000000","size":"10240"},',
  '{"name":"Notes","format":"PDF","url":"https://data.ontario.ca/f/notes.pdf",',
  '"created":"2025-02-01T09:32:00.000000","size":12345678.5}]}}'
)
ok("ckanres", list(a200(pshow)), portal = "https://data.ontario.ca/", id = "use-of-force-example")
ok("ckanres", list(a200('{"success":true,"result":{"name":"x","resources":[]}}')),
   portal = "https://data.ontario.ca", id = "x y/z")
bad("ckanres", list(a200('{"success":false,"error":{"message":"Not found"}}')),
    portal = "https://data.ontario.ca", id = "nothing-here")
bad("ckanres", list(a200("<html>maintenance</html>")), portal = "https://data.ontario.ca", id = "a")
bad("ckanres", list(list(code = 404L, body = "")), portal = "https://data.ontario.ca", id = "a")
bad("ckanres", list(list(code = 403L, body = "")), portal = "https://data.ontario.ca", id = "a")
bad("ckanres", list(list(code = 410L, body = "")), portal = "https://data.ontario.ca", id = "a")
ok("ckanres", list(list(code = 503L, body = ""), a200(pshow)), portal = "https://data.ontario.ca",
   id = "use-of-force-example")
bad("ckanres", list(), portal = "ftp://data.ontario.ca", id = "a")
bad("ckanres", list(), portal = "https://data.ontario.ca", id = "")
psearch <- paste0(
  '{"success":true,"result":{"count":2,"results":[',
  '{"name":"use-of-force-example","title":"Use of force","license_title":"Open Government Licence - Ontario",',
  '"resources":[{"url":"a"},{"url":"b"}]},',
  '{"name":"custody-example","title":"People in custody","license_title":null,"resources":[]}]}}'
)
ok("ckanls", list(a200(psearch)), portal = "https://data.ontario.ca", q = "use of force", rows = 2)
ok("ckanls", list(a200('{"success":true,"result":{"count":0,"results":[]}}')),
   portal = "https://open.canada.ca/data", q = "police & courts")
bad("ckanls", list(), portal = "https://data.ontario.ca", q = "x", rows = 0)
bad("ckanls", list(), portal = "https://data.ontario.ca", q = "x", rows = 2.5)

# Socrata (data.cityofchicago.org)
view <- paste0(
  '{"id":"abcd-1234","name":"Arrests (example)","rowsUpdatedAt":1735689600,',
  '"columns":[{"id":1,"name":"CB_NO","dataTypeName":"text"},',
  '{"id":2,"name":"ARREST DATE","dataTypeName":"calendar_date"},{"id":3,"name":"RACE"}]}'
)
ok("socres", list(a200(view)), domain = "data.cityofchicago.org", id = "abcd-1234")
ok("socres", list(a200('{"id":"abcd-1234","name":"One","columns":[{"name":"only"}]}')),
   domain = "https://data.cityofchicago.org/", id = "abcd-1234")
bad("socres", list(a200('{"id":"other-0000","name":"x"}')), domain = "data.cityofchicago.org",
    id = "abcd-1234")
bad("socres", list(), domain = "data.cityofchicago.org", id = "ABCD-1234")

# ArcGIS (services.arcgis.com)
lay <- "https://services.arcgis.com/S9th0jAJ7bqgIRjw/arcgis/rest/services/Example/FeatureServer/0"
layj <- paste0(
  '{"currentVersion":11.3,"id":0,"name":"Example_Open_Data","type":"Feature Layer",',
  '"editingInfo":{"lastEditDate":1735689600123},"maxRecordCount":2000,',
  '"fields":[{"name":"OBJECTID","type":"esriFieldTypeOID"},{"name":"EVENT_UNIQUE_ID","type":"esriFieldTypeString"},',
  '{"name":"OCC_YEAR","type":"esriFieldTypeInteger"}]}'
)
ok("arcres", list(a200(layj), a200('{"count":423891}')), layer = lay)
ok("arcres", list(a200('{"name":"No edits","fields":[]}'), a200('{"error":{"code":400}}')), layer = lay)
bad("arcres", list(a200('{"error":{"code":499,"message":"Token Required"}}')), layer = lay)
bad("arcres", list(), layer = sub("/0$", "", lay))

# Statistics Canada (WDS)
wds <- '{"status":"SUCCESS","object":"https://www150.statcan.gc.ca/n1/tbl/csv/35100177-eng.zip"}'
ok("scres", list(a200(wds)), pid = "35-10-0177-01")
ok("scres", list(a200(sub("eng", "fra", wds))), pid = 35100177, lang = "fr")
bad("scres", list(a200('{"status":"FAILED","object":"Table not found"}')), pid = "99999999")
bad("scres", list(), pid = "3510017")
bad("scres", list(), pid = "35100177", lang = "de")

# srcls() and srcurl()
ok("srcls", list())
ok("srcurl", list(), key = "siu-reports")
ok("srcurl", list(a200(wds)), key = "statcan-crime")
ok("srcurl", list(a200(pshow)), key = "ontario-uof")
ok("srcurl", list(a200(sub('"format":"CSV"', '"format":"XLS"', pshow))), key = "ontario-uof")
ok("srcurl", list(a200(sub("abcd-1234", "ijzp-q8t2", view))), key = "cpd-crimes")
ok("srcurl", list(a200(layj), a200('{"count":12}')), key = "tps-homicides")
bad("srcurl", list(a200('{"success":true,"result":{"resources":[]}}')), key = "toronto-asr-crimes")
bad("srcurl", list(), key = "no-such-key")
bad("srcurl", list(list(code = 503L, body = ""), list(code = 503L, body = ""), list(code = 404L, body = "")),
    key = "statcan-csi")

# the service's manifest (data.crimlab.dev)
man <- paste0(
  '{"version":1,"datasets":[',
  '{"key":"statcan_indigenous/t1","db":"statcan_indigenous","table":"t1","rows":12,"bytes_gz":345,',
  '"sha256":"sha256:', strrep("ab", 32), '","columns":["geo","year","value"],',
  '"meta":{"description":"Health indicators, First Nations people living off reserve",',
  '"license":"Statistics Canada Open Licence","source":"Statistics Canada, table 41-10-0001"}},',
  '{"key":"census2021_ipp/households","db":"census2021_ipp","table":"households","rows":"30",',
  '"sha256":"', strrep("CD", 32), '","columns":["geo","n"],',
  '"meta":{"description":"Private households and dwellings by Indigenous identity",',
  '"license":"Statistics Canada Open Licence"}},',
  '{"key":"census2021_ipp/population","db":"census2021_ipp","table":"population","rows":40,',
  '"sha256":"short","columns":[],"meta":{"description":"Population by Indigenous identity"}},',
  '{"key":"ocj/caseload","db":"ocj","table":"caseload","rows":7,"columns":["court"]},',
  '"not an entry"]}'
)
ok("odls", list(a200(man)))
ok("odls", list(a200(man)), base = "https://data.crimlab.dev/")
bad("odls", list(a200('{"version":1}')))
bad("odls", list(), base = "ftp://data.crimlab.dev")
# a manifest naming a place outside the cache folder: refused before
# anything is fetched or written
for (b in c('"db":"..","table":"t1"', '"db":"../../x","table":"t1"', '"db":"/tmp","table":"t1"',
            '"db":"a","table":"b/../../c"', '"db":"a\\\\b","table":"t1"', '"db":"","table":"t1"')) {
  bad("odtab", list(a200(paste0('{"version":1,"datasets":[{"key":"k",', b, ',"sha256":"', strrep("ab", 32),
                                '"}]}'))), key = "k")
}
ok("indtabs", list(a200(man)))
ok("indtabs", list(a200(man)), pat = "HOUSEHOLD")
bad("indtabs", list(), pat = "(")
ok("indiex", list(a200(man)))
ok("indiex", list(a200(man)), name = "censushh")
ok("indiex", list(a200(man)), name = "censuspop")
bad("indiex", list(a200(man)), name = "suicide", load = TRUE)

# the FBI's Crime Data Explorer
cde <- paste0(
  '{"offenses":{"rates":{"Vermont Offenses":{"01-2020":12.5,"02-2020":null,"2021":10},',
  '"United States Offenses":{"01-2020":30.1}},"actuals":{"Vermont Offenses":{"01-2020":80}}},',
  '"populations":{"population":{"Vermont":{"01-2020":643077}}},"cde_properties":{"note":"x"}}'
)
ok("fbiget", list(a200(cde)), what = "summarized", place = "vt", offense = "V", from = 2020, to = 2021,
   key = "TESTKEY")
ok("fbiget", list(a200('{"results":{}}')), what = "arrest", place = "VT0090200", from = 2019,
   type = "totals", key = "TESTKEY")
ok("fbiget", list(a200('{"x":[1,2]}')), what = "pe", from = 2019, key = "TESTKEY")
ags <- paste0(
  '{"VT":[{"ori":"VT0010100","agency_name":"Example Police","latitude":44.5,"nibrs":true,"county":"A"},',
  '{"ori":"VT0020200","agency_name":"Other Police","latitude":null,"nibrs":false,"county":["B","C"],',
  '"extra":1}],"WY":[{"ori":"WY0010100","latitude":42,"nibrs":true}]}'
)
ok("fbiget", list(a200(ags)), what = "agency", place = "VT", key = "TESTKEY")
bad("fbiget", list(list(code = 403L, body = "")), what = "shr", from = 2020, key = "TESTKEY")
bad("fbiget", list(list(code = 400L, body = "")), what = "hate", from = 2020, key = "TESTKEY")
bad("fbiget", list(list(code = 404L, body = "")), what = "nibrs", offense = "13A", from = 2020,
    key = "TESTKEY")
bad("fbiget", list(list(tmo = TRUE, code = 0L, body = "")), what = "nibrs", offense = "13A", from = 2020,
    key = "TESTKEY")
bad("fbiget", list(), what = "agency", place = "VT0090200", key = "TESTKEY")
bad("fbiget", list(), what = "shr", offense = "V", from = 2020, key = "TESTKEY")
bad("fbiget", list(), what = "summarized", from = 2020, key = "TESTKEY")
bad("fbiget", list(), what = "summarized", offense = "V", from = 2021, to = 2020, key = "TESTKEY")
bad("fbiget", list(), what = "summarized", offense = "V", from = 2020, key = "bad key")
part <- paste0(
  '{"publication-year":2023,"locations":{"vermont":{"nibrs":{"initial-year":2019,"no-data-years":[2021]}},',
  '"new-york":{"nibrs":{"initial-year":1980,"no-data-years":[]}},',
  '"atlantis":{"nibrs":{"initial-year":2000}},"wyoming":{"nibrs":{"initial-year":2024}}}}'
)
sts <- paste0(
  '{"results":[{"state_name":"Vermont","state_abbr":"VT"},{"state_name":"New York","state_abbr":"NY"},',
  '{"state_name":"Wyoming","state_abbr":"WY"}]}'
)
ok("fbiblk", list(a200(part), a200(sts)), set = "nibrs", state = c("vt", "NY"), year = 2019:2022)
ok("fbiblk", list(a200(part), a200(sts)))
mast <- '[{"id":"return-a","minYear":2020,"maxYear":2022},{"id":"bad","minYear":2022,"maxYear":2020}]'
ok("fbiblk", list(a200(mast)), set = "srs", year = c(2021, 2030))
hate <- '{"collections":[{"id":"hate-crime","downloads":{"2022":"hate_crime_2022.zip","2023":"hate_crime_2023.zip"}}]}'
ok("fbiblk", list(a200(hate)), set = "hate")
ok("fbiblk", list(a200(sub("hate-crime", "leoka", hate))), set = "leoka")
ok("fbiblk", list(), set = "alt")
bad("fbiblk", list(), set = "srs", state = "VT")
bad("fbiblk", list(a200('{"publication-year":"2023"}'), a200(sts)), set = "nibrs")

# the release check
ok("updchk", list(list(code = 302L, loc = "https://github.com/rootcoder007/crimlab/releases/tag/v9.1.0")))
ok("updchk", list(list(code = 302L, loc = "https://github.com/rootcoder007/crimlab/releases/tag/v0.0.9")))
ok("updchk", list(list(code = 200L)))
# parts above 2^63, leading zeros and a part 0 more: compared as digits,
# never overflowed
rel <- "https://github.com/rootcoder007/crimlab/releases/tag/v"
for (v in c("9223372036854775808.0", "0.1.000000000000000000000000001",
            "0.0.99999999999999999999999", "0.1.0.0")) {
  ok("updchk", list(list(code = 302L, loc = paste0(rel, v))))
}

cat(cases, sep = "\n")
