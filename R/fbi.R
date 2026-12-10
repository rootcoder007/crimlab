# The FBI's crime data: the Crime Data Explorer's interface, its bulk
# files, and the segments of the National Incident-Based Reporting System
# joined into one table. Nothing about the data is written here but where
# to ask: the files and their years are read from the publisher at every
# call.

#' Counts from the FBI's Crime Data Explorer
#'
#' Asks the interface (API) of the FBI's Crime Data Explorer for counts
#' and rates of crime by month, of the nation, a state or an agency, and
#' returns them as a tidy table. The counts are those the FBI publishes;
#' as works of the United States government they are not subject to
#' copyright in the United States (17 U.S.C. 105), and the Explorer's own
#' terms apply to the use of the interface. `what` is one of the
#' interface's groups:
#' `"summarized"` (offenses and clearances of the Summary Reporting
#' System), `"arrest"`, `"hate"` (hate crime by bias), `"nibrs"` (offenses
#' of the National Incident-Based Reporting System), `"shr"` (expanded
#' homicide data), `"property"` (expanded property data, the supplement to
#' Return A), `"pe"` (police employees, by year) and `"agency"` (the
#' agencies of a state, with their ORI codes).
#'
#' The interface needs a key: a free one from api.data.gov
#' (<https://api.data.gov/signup/>), given as `key` or, better, in the
#' environment variable `FBI_API_KEY` (in `~/.Renviron`). The key is sent
#' as the `X-Api-Key` header, never in the address; it is not printed,
#' not kept, and not in any message or in the `source` attribute. It goes
#' only to \url{https://api.usa.gov}: R's download follows any redirect with the
#' header, so each address is first asked without the key, and one that
#' redirects is refused with the key never sent.
#'
#' The offense codes are those of the interface's documentation (its
#' OpenAPI description on the Explorer's "API" page): for `"summarized"`
#' `"V"` (violent crime), `"P"` (property crime), `"HOM"`, `"RPE"`,
#' `"ROB"`, `"ASS"`, `"BUR"`, `"LAR"`, `"MVT"`, `"ARS"`; for `"arrest"`
#' `"all"` or an arrest offense code (`"11"` murder and nonnegligent
#' homicide, ...); for `"hate"` `"all"` or a bias code (`"12"` anti-Black
#' or African American, ...); for `"nibrs"` a NIBRS offense code (`"13A"`
#' aggravated assault, `"23H"` all other larceny, ...); for `"property"`
#' an expanded property offense code. `"arrest"` and `"hate"` take
#' `"all"` when `offense` is `NULL`. A code the interface does not know is
#' refused by it (400).
#'
#' The answer is a set of series, each a value by month (`"01-2022"`) or
#' by year: its rows are flattened to `table` (where the series sits in
#' the answer, as `"offenses/rates"` or `"actuals"`), `series` (its name,
#' as `"Vermont Offenses"`), `period`, `year`, `month` and `value`. Rates
#' are per 100,000 people, as the answer's own headers say, and the
#' answer carries the population covered by the reporting agencies
#' (`"tooltips/Percent of Population Coverage"`, `"populations/..."`):
#' a count of a state where agencies do not all report is a count of
#' those that do (Maltz and Targonski 2002).
#'
#' Errors: `what` or `type` not one of the choices; `place` not a state
#' abbreviation or an ORI, or not a state for `"agency"`; `offense` missing
#' where it is needed, given where it is not used, or not a code; `from`
#' or `to` not a year of four digits, or `from` after `to`; no key, or a
#' key that is not letters, digits, - and _; the interface that refuses
#' the key (403) or the request (400), cannot be reached or answers with
#' something that is not JSON.
#'
#' Offense is the FBI's spelling, in its codes, its names and the
#' tables of its files, and so in the argument `offense`; the package
#' writes offence elsewhere.
#'
#' @param what The group of the interface: `"summarized"` (the default),
#'   `"arrest"`, `"hate"`, `"nibrs"`, `"shr"`, `"property"`, `"pe"` or
#'   `"agency"`.
#' @param place `NULL` (the nation), a state's postal abbreviation
#'   (`"VT"`) or an agency's ORI (`"VT0090200"`, as `"agency"` lists).
#' @param offense The offense (or bias) code, as above. `NULL` (the
#'   default) means `"all"` for `"arrest"` and `"hate"` and is refused
#'   for the other groups that need a code.
#' @param from,to The first and last years (`to` is `from` by default);
#'   not used for `"agency"`.
#' @param type `"counts"` (the default) or `"totals"`, for the groups that
#'   take it.
#' @param key The api.data.gov key; `NULL` reads `FBI_API_KEY`.
#' @param wait The seconds to wait for the answer. Default `60`.
#' @return A data frame: for `"agency"` a row per agency with the fields
#'   the interface gives (`ori`, `agency_name`, `agency_type_name`,
#'   `counties`, `is_nibrs`, `nibrs_start_date`, `latitude`, `longitude`,
#'   ...); otherwise `table`, `series`, `period`, `year`, `month` (`NA` for
#'   a year) and `value`. The attribute `source` holds `url` (without the
#'   key) and `fetched` (the time, UTC).
#'   When the download fails (no internet, the key refused, no answer in
#'   time), a message saying why and an invisible `NULL` (no error).
#' @references
#'   Federal Bureau of Investigation. *Crime Data Explorer*, and its API
#'   documentation (the "API" page of the Explorer). <https://cde.ucr.cjis.gov/>
#'
#'   api.data.gov. *Developer Manual*.
#'   <https://api.data.gov/docs/developer-manual/>
#'
#'   Maltz, M. D. and Targonski, J. (2002). A note on the use of
#'   county-level UCR data. *Journal of Quantitative Criminology*, 18(3),
#'   297-318. \doi{10.1023/A:1016060020848}
#'
#'   Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting
#'   (UCR) Program Data: An Opinionated Guide to FBI Data*.
#'   <https://ucrbook.com/>
#' @seealso [fbiblk()] for the bulk files; [nibjn()] to join NIBRS tables;
#'   [srcls()] for other publishers.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' \dontrun{
#' # needs the internet and a key in FBI_API_KEY
#' v <- fbiget("summarized", "VT", "V", from = 2022)
#' head(v)
#' attr(v, "source")
#' a <- fbiget("agency", "VT")
#' fbiget("pe", "VT", from = 2020, to = 2022)
#' }
#' try(fbiget("nibrs", "VT", from = 2022))
#' @section Other languages:
#' The function is in the command line (`crimlab fbiget ...`) and in the
#' Python, Go, Rust, Java and JavaScript bindings, by the same name and
#' arguments. There the request it makes and the reading of each answer
#' are the package's C++ code (cli/jweb.inc; R keeps its own reading and
#' base R's download functions, and reference cases check that both give
#' the same result from the same answers). The bytes are moved by each
#' language's standard library (Python `urllib`, Go `net/http`, Java
#' `java.net.http`, JavaScript `fetch()`); the command line and the Rust
#' crate fetch over https through noqtis when built with it, else through
#' the system's libcurl, loaded when needed, else refuse with "built
#' without HTTPS support: install noqtis and rebuild, or pass a saved
#' response" (`crimlab -V` names the transport). Each also runs from saved
#' answers (`crimlab -r FILE`, the argument `resp`) and from a fetch
#' function of the caller's. Each sends the User-Agent
#' `crimlab/<version> (+https://crimlab.dev)` and no other header of its
#' own (and `X-Api-Key`, the key, sent to api.usa.gov only), verifies
#' certificates and host names, follows redirects only to
#' the same host and never from https to http, and keeps nothing but what
#' R keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2 its
#' transport cannot reach the hosts that offer nothing newer (Statistics
#' Canada's www150.statcan.gc.ca and the Socrata portals of New York City,
#' Chicago and Los Angeles, as of November 2026); libcurl and the standard
#' libraries can. R's fetching of a large file in chunks that a later call
#' continues is R's alone: elsewhere a file comes in one request, tried
#' again as R tries it.
#' @usage
#' fbiget(
#'   what = c("summarized", "arrest", "hate", "nibrs", "shr", "property",
#'     "pe", "agency"),
#'   place = NULL,
#'   offense = NULL,
#'   from = NULL,
#'   to = from,
#'   type = c("counts", "totals"),
#'   key = NULL,
#'   wait = 60
#' )
#' @export
fbiget <- function(
  what = c("summarized", "arrest", "hate", "nibrs", "shr", "property", "pe",
           "agency"),
  place = NULL,
  offense = NULL,
  from = NULL,
  to = from,
  type = c("counts", "totals"),
  key = NULL,
  wait = 60
) {
  .soft({
    fn <- "fbiget"
    what <- .ckmarg("what", fn)
    type <- .ckmarg("type", fn)
    url <- .fbiurl(what, place, offense, from, to, type, fn)
    key <- .fbikey(key, fn)
    if (!is.numeric(wait) || length(wait) != 1L || !is.finite(wait) ||
          wait <= 0) {
      .ckstop(fn, "`wait` must be one positive number of seconds")
    }
    j <- .fbiapi(url, key, wait, fn)
    out <- if (what == "agency") .fbiags(j) else .fbitidy(j)
    attr(out, "source") <- c(
      url = url,
      fetched = format(Sys.time(), "%Y-%m-%d %H:%M:%S UTC", tz = "UTC")
    )
    out
  })
}

#' The FBI's bulk files of crime data
#'
#' Lists, and with `dir` downloads, the files of the FBI's Crime Data
#' Explorer (its "Documents & Downloads"; works of the United States
#' government, not subject to copyright in the United States, 17 U.S.C.
#' 105; the copies listed by `"alt"` carry the terms of their own
#' publishers): the NIBRS incident files of a
#' state and year (`"nibrs"`), the master files of the Summary Reporting
#' System (`"srs"`: Return A, arrests, arson, cargo theft, hate crime,
#' human trafficking, law enforcement employees, NIBRS flat files, the
#' Supplementary Homicide Reports and the Supplement to Return A), the
#' hate crime files (`"hate"`) and the files of Law Enforcement Officers
#' Killed and Assaulted (`"leoka"`). `"alt"` lists, without asking the
#' internet, the research-ready copies kept elsewhere: the series of the
#' National Archive of Criminal Justice Data at ICPSR and Jacob Kaplan's
#' concatenated files at openICPSR. Those need the user's own sign-in, and
#' the package downloads none of them.
#'
#' The list is read at every call from the indexes the Crime Data
#' Explorer's page reads (`assets/JSON/downloads/` and
#' `assets/JSON/participation.json` of the web application), so a year the
#' FBI adds is listed without a new release. A NIBRS file is listed for
#' each year from a state's first year of NIBRS data (not before 1985, as
#' the page lists them) to the page's publication year, less the years the
#' page says have no data. The files themselves are on the FBI's storage
#' behind addresses signed for 15 minutes: `url` is the address of the
#' Explorer's service that signs one, and a download asks it first. A
#' listed file the service does not hold is refused.
#'
#' The files are the FBI's, published as public information; the copies
#' at ICPSR and openICPSR are under their own terms. Data of agencies that
#' report part of the year, or not at all, are a known trap of these files
#' (Maltz and Targonski 2002): read the documentation of each.
#'
#' Errors: `set` not one of the five; `state` not two-letter state
#' abbreviations, or given for a set other than `"nibrs"`; `year` not
#' whole numbers; `dir` not a folder that exists; the Explorer that
#' cannot be reached or answers with something else; those of [srcget()].
#'
#' @param set `"nibrs"` (the default), `"srs"`, `"hate"`, `"leoka"` or
#'   `"alt"`.
#' @param state `NULL` (all), or the states of the NIBRS files: postal
#'   abbreviations such as `"VT"`.
#' @param year `NULL` (all), or the years.
#' @param dir `NULL` (list only), or the folder to download the files
#'   listed into.
#' @param over `TRUE` replaces a file already in `dir`.
#' @inheritParams ckanres
#' @return A data frame with a row per file: `set`, `file` (the collection:
#'   `"incident"` for NIBRS, the master file's id, the LEOKA collection),
#'   `state` (`NA` but for NIBRS), `year`, `key` (the file's name on the
#'   FBI's storage), `url` and `bytes` (`NA` until downloaded); with `dir`,
#'   also `path` and `sha256`. For `"alt"`: `title`, `publisher`, `doi`
#'   and `url`.
#'   Without the internet, or when the publisher does not answer, a
#'   message saying why and an invisible `NULL` (no error).
#' @references
#'   Federal Bureau of Investigation. *Crime Data Explorer: Documents &
#'   Downloads*. <https://cde.ucr.cjis.gov/>
#'
#'   Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting
#'   (UCR) Program Data: An Opinionated Guide to FBI Data*.
#'   <https://ucrbook.com/>
#'
#'   Maltz, M. D. and Targonski, J. (2002). A note on the use of
#'   county-level UCR data. *Journal of Quantitative Criminology*, 18(3),
#'   297-318. \doi{10.1023/A:1016060020848}
#' @seealso [nibjn()] to join the tables of a NIBRS file; [fbiget()] for
#'   the counts of the Explorer's interface; [srcget()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' fbiblk("alt")[, c("publisher", "doi")]
#' \donttest{
#' # needs the internet
#' f <- fbiblk("nibrs", state = "VT", year = 2022)
#' g <- fbiblk("nibrs", state = "VT", year = 2022, dir = tempdir())
#' g$sha256
#' fbiblk("srs", year = 2023)[, c("file", "key")]
#' }
#' try(fbiblk("srs", state = "VT"))
#' @section Other languages:
#' The function is in the command line (`crimlab fbiblk ...`) and in the
#' Python, Go, Rust, Java and JavaScript bindings, by the same name and
#' arguments. There the request it makes and the reading of each answer
#' are the package's C++ code (cli/jweb.inc; R keeps its own reading and
#' base R's download functions, and reference cases check that both give
#' the same result from the same answers). The bytes are moved by each
#' language's standard library (Python `urllib`, Go `net/http`, Java
#' `java.net.http`, JavaScript `fetch()`); the command line and the Rust
#' crate fetch over https through noqtis when built with it, else through
#' the system's libcurl, loaded when needed, else refuse with "built
#' without HTTPS support: install noqtis and rebuild, or pass a saved
#' response" (`crimlab -V` names the transport). Each also runs from saved
#' answers (`crimlab -r FILE`, the argument `resp`) and from a fetch
#' function of the caller's. Each sends the User-Agent
#' `crimlab/<version> (+https://crimlab.dev)` and no other header of its
#' own, verifies certificates and host names, follows redirects only to
#' the same host and never from https to http, and keeps nothing but what
#' R keeps. noqtis speaks TLS 1.3 only: until it speaks TLS 1.2 its
#' transport cannot reach the hosts that offer nothing newer (Statistics
#' Canada's www150.statcan.gc.ca and the Socrata portals of New York City,
#' Chicago and Los Angeles, as of November 2026); libcurl and the standard
#' libraries can. R's fetching of a large file in chunks that a later call
#' continues is R's alone: elsewhere a file comes in one request, tried
#' again as R tries it.
#' @export
fbiblk <- function(
  set = c("nibrs", "srs", "hate", "leoka", "alt"),
  state = NULL,
  year = NULL,
  dir = NULL,
  over = FALSE,
  wait = 600
) {
  .soft({
    fn <- "fbiblk"
    set <- .ckmarg("set", fn)
    .fbistate(state, set, fn)
    if (!is.null(year)) {
      year <- .cknum(year, "year", fn, scalar = FALSE, whole = TRUE)
    }
    .fbidir(dir, fn)
    if (set == "alt") {
      return(.fbialt())
    }
    t <- switch(
      set,
      nibrs = .fbinib(fn),
      srs = .fbisrs(fn),
      .fbicol(if (set == "hate") "hate-crime" else "leoka", set, fn)
    )
    k <- (is.null(state) | t[["state"]] %in% toupper(state)) &
      (is.null(year) | t[["year"]] %in% year)
    t <- t[k, , drop = FALSE]
    rownames(t) <- NULL
    if (!is.null(dir)) {
      t <- .fbidown(t, dir, over, wait, fn)
    }
    t
  })
}

#' Join the segments of NIBRS into one table
#'
#' The National Incident-Based Reporting System (NIBRS) records each
#' incident in segments: the incident, its offenses, victims, offenders,
#' arrestees and property, each a table of the FBI's bulk files for a
#' state and year ([fbiblk()]). `nibjn()` joins them into one table at the
#' unit of the analysis, with the names of the offenses, and counts the
#' rows that did not find their partner. Counts at one unit do not carry
#' to another: an incident with two offenses and three victims is one
#' incident, two offenses and, by the victim-offense table, as many
#' victim-offense pairs as the agency linked; the FBI's README in each
#' download warns not to assume that every offense of an incident has
#' every victim.
#'
#' `tabs` is a named list of data frames, read from the CSV files of one
#' download; the names are the file names without `.csv`, in any case,
#' with or without the `NIBRS_` prefix: `incident`, `offense`, `victim`,
#' `offender`, `arrestee`, `property`, `offense_type` and
#' `victim_offense` are used (others are ignored). Column names are read
#' in lower case. The keys are those of the FBI's database: `incident_id`
#' links every segment to its incident, `offense_id` and `victim_id` link
#' `victim_offense` to the offense and the victim, and `offense_code`
#' links an offense to its name in `offense_type`; in the files before the
#' code was carried on the offense (2010, for one) the offense has
#' `offense_type_id`, which `offense_type` turns into the code.
#'
#' The units. `"incident"`: a row per incident, with the numbers of its
#' offenses, victims, offenders, arrestees and property records
#' (`noff`, `nvic`, `nofr`, `narr`, `nprop`), each only when `tabs` holds
#' that segment. `"offense"`: a row per offense, with its incident's
#' columns, its name, `crime_against` and `offense_category_name`, the
#' number of its victims (`nvic`, by `victim_offense` when given, else by
#' `victim`) and the incident's numbers of offenders and arrestees
#' (`nofr`, `narr`), each again only when `tabs` holds the table it is
#' counted from. `"victim"`: a row per victim-offense pair, with the
#' victim's, the offense's and the incident's columns and the offense's
#' name. A column whose name the table already has (`data_year`) is kept
#' from the unit's own table; a pair whose victim is missing takes its
#' `incident_id` from its offense, and so the incident's columns.
#'
#' The attribute `unmatched` counts the rows left without a partner:
#' `incident` (rows of the unit whose incident is not in `incident`),
#' `offense` and `victim` (victim-offense pairs whose offense or victim is
#' missing), `label` (offenses whose code `offense_type` does not name)
#' and `segment` (rows of `victim`, `offender`, `arrestee` and `property`
#' whose incident is not in `incident`). A count above 0 is a download
#' cut short, a mix of years, or a table from another state.
#'
#' Errors: `tabs` not a named list of data frames; a table the unit needs
#' missing (`incident` for every unit, `offense` for `"offense"`,
#' `offense`, `victim` and `victim_offense` for `"victim"`); a key column
#' missing; a key that repeats in the table it identifies; `unit` not one
#' of the three.
#'
#' Offense is the FBI's spelling, in its codes, its names and the
#' tables of its files, and so in the units and columns here; the
#' package writes offence elsewhere.
#'
#' @param tabs The tables of one download: a named list of data frames.
#'   Nothing is fetched: the files are read by the caller ([fbiblk()]
#'   gives their address).
#' @param unit `"offense"` (the default), `"incident"` or `"victim"`.
#' @return A data frame at the unit, one row per row of the unit's table
#'   (`incident`, `offense`, or `victim_offense` for `"victim"`) in that
#'   table's order: its own columns with their types as given, then the
#'   offense's name columns (character), the counts (`noff`, `nvic`,
#'   `nofr`, `narr`, `nprop`: integer numbers of rows of that segment with
#'   the same key) and the columns of the joined tables. The attribute
#'   `unmatched` is a named integer vector, in the order `incident`,
#'   `offense`, `victim`, `label`, `segment`. For `"offense"` and
#'   `"victim"` the attribute `nolab` (integer, equal to
#'   `unmatched["label"]`) is also left on the result.
#' @references
#'   Federal Bureau of Investigation (2025). *2025.0 National
#'   Incident-Based Reporting System User Manual* (document date
#'   06/23/2025). Criminal Justice Information Services Division, Uniform
#'   Crime Reporting Program.
#'
#'   Kaplan, J. (2025). *Decoding FBI Crime Data: Uniform Crime Reporting
#'   (UCR) Program Data: An Opinionated Guide to FBI Data*.
#'   <https://ucrbook.com/>
#'
#'   Maltz, M. D. and Targonski, J. (2002). A note on the use of
#'   county-level UCR data. *Journal of Quantitative Criminology*, 18(3),
#'   297-318. \doi{10.1023/A:1016060020848}
#' @seealso [fbiblk()] for the files; [fbiget()] for the counts the
#'   interface serves.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' tabs <- list(
#'   NIBRS_incident = data.frame(incident_id = c(1, 2), agency_id = 7,
#'                               incident_hour = c(12, 3)),
#'   NIBRS_OFFENSE = data.frame(offense_id = c(11, 12, 21),
#'                              incident_id = c(1, 1, 2),
#'                              offense_code = c("13A", "290", "23H")),
#'   NIBRS_OFFENSE_TYPE = data.frame(
#'     offense_code = c("13A", "23H", "290"),
#'     offense_name = c("Aggravated Assault", "All Other Larceny",
#'                      "Destruction/Damage/Vandalism of Property"),
#'     crime_against = c("Person", "Property", "Property"),
#'     offense_category_name = c("Assault Offenses",
#'                               "Larceny/Theft Offenses",
#'                               "Destruction/Damage/Vandalism of Property")
#'   ),
#'   NIBRS_VICTIM = data.frame(victim_id = c(101, 201),
#'                             incident_id = c(1, 2), age_num = c(34, 61)),
#'   NIBRS_VICTIM_OFFENSE = data.frame(victim_id = c(101, 101, 201),
#'                                     offense_id = c(11, 12, 21))
#' )
#' nibjn(tabs)
#' nibjn(tabs, "victim")
#' nibjn(tabs, "incident")
#' try(nibjn(tabs[-1]))
#' @export
nibjn <- function(tabs, unit = c("offense", "incident", "victim")) {
  fn <- "nibjn"
  unit <- .ckmarg("unit", fn)
  t <- .nbtabs(tabs, fn)
  need <- switch(
    unit,
    incident = "incident",
    offense = c("incident", "offense"),
    c("incident", "offense", "victim", "victim_offense")
  )
  miss <- setdiff(need, names(t))
  if (length(miss)) {
    .ckstop(fn, "`tabs` has no table `%s`, which unit \"%s\" needs",
            miss[[1L]], unit)
  }
  inc <- .nbkey(t, "incident", "incident_id", fn)
  um <- c(incident = 0L, offense = 0L, victim = 0L, label = 0L,
          segment = .nbseg(t, inc, fn))
  if (unit == "incident") {
    out <- .nbcnt(t[["incident"]], t, inc, fn)
  } else {
    o <- .nbkey(t, "offense", "offense_id", fn)
    off <- .nblab(t[["offense"]], t, fn)
    um[["label"]] <- attr(off, "nolab")
    if (unit == "offense") {
      out <- .nboff(off, t, inc, o, fn)
      um[["incident"]] <- sum(is.na(match(off[["incident_id"]], inc)))
    } else {
      out <- .nbvic(off, t, o, fn)
      um[c("offense", "victim")] <- attr(out, "miss")
      attr(out, "miss") <- NULL
      um[["incident"]] <- sum(is.na(match(out[["incident_id"]], inc)))
      out <- .nbadd(out, t[["incident"]], "incident_id")
    }
  }
  rownames(out) <- NULL
  attr(out, "unmatched") <- um
  out
}

#' The tables of tabs by their short names (lower case, no NIBRS_ prefix,
#' no .csv), with lower-case column names.
#' @noRd
.nbtabs <- function(tabs, fn) {
  ok <- is.list(tabs) && !is.data.frame(tabs) && length(tabs) &&
    !is.null(names(tabs)) && all(vapply(tabs, is.data.frame, NA))
  if (!ok) {
    .ckstop(fn, "`tabs` must be a named list of data frames")
  }
  nm <- sub("^nibrs_", "", sub("\\.csv$", "", tolower(names(tabs))))
  tabs <- lapply(tabs, function(d) stats::setNames(d, tolower(names(d))))
  stats::setNames(tabs, nm)
}

#' The key column k of table nm, refused when missing or repeated.
#' @noRd
.nbkey <- function(t, nm, k, fn) {
  v <- .nbcol(t[[nm]], k, nm, fn)
  if (anyDuplicated(v[!is.na(v)])) {
    .ckstop(fn, "`%s` holds a value of `%s` twice", nm, k)
  }
  v
}

#' Column k of table d (named nm), refused when missing.
#' @noRd
.nbcol <- function(d, k, nm, fn) {
  if (!k %in% names(d)) {
    .ckstop(fn, "the table `%s` has no column `%s`", nm, k)
  }
  d[[k]]
}

#' The rows of the incident segments whose incident is not in inc.
#' @noRd
.nbseg <- function(t, inc, fn) {
  s <- intersect(c("victim", "offender", "arrestee", "property"), names(t))
  n <- vapply(s, function(nm) {
    sum(is.na(match(.nbcol(t[[nm]], "incident_id", nm, fn), inc)))
  }, 0L)
  sum(n)
}

#' The number of rows of each segment for each row of d (by incident_id).
#' @noRd
.nbcnt <- function(d, t, inc, fn,
                   seg = c(noff = "offense", nvic = "victim",
                           nofr = "offender", narr = "arrestee",
                           nprop = "property")) {
  for (k in names(seg)) {
    nm <- seg[[k]]
    if (nm %in% names(t)) {
      j <- match(.nbcol(t[[nm]], "incident_id", nm, fn), inc)
      d[[k]] <- tabulate(j, length(inc))[match(d[["incident_id"]], inc)]
    }
  }
  d
}

#' The offenses with their code (from offense_type_id where the offense
#' has none) and their name; attribute nolab: offenses without a name.
#' @noRd
.nblab <- function(off, t, fn) {
  ty <- t[["offense_type"]]
  if (!"offense_code" %in% names(off)) {
    .nbcol(off, "offense_type_id", "offense", fn)
    if (is.null(ty)) {
      .ckstop(fn, "the table `offense` has no column `offense_code`")
    }
    i <- match(off[["offense_type_id"]],
               .nbcol(ty, "offense_type_id", "offense_type", fn))
    off[["offense_code"]] <- ty[["offense_code"]][i]
  }
  if (is.null(ty)) {
    return(structure(off, nolab = 0L))
  }
  code <- as.character(.nbcol(ty, "offense_code", "offense_type", fn))
  i <- match(as.character(off[["offense_code"]]), code)
  keep <- intersect(c("offense_name", "crime_against",
                      "offense_category_name"), names(ty))
  for (k in setdiff(keep, names(off))) off[[k]] <- ty[[k]][i]
  structure(off, nolab = sum(is.na(i)))
}

#' The offense unit: the offenses, their victims, the incident's counts of
#' offenders and arrestees, and the incident's columns.
#' @noRd
.nboff <- function(off, t, inc, o, fn) {
  if ("victim_offense" %in% names(t)) {
    j <- match(.nbcol(t[["victim_offense"]], "offense_id", "victim_offense",
                      fn), o)
    off[["nvic"]] <- tabulate(j, length(o))[match(off[["offense_id"]], o)]
  } else {
    off <- .nbcnt(off, t, inc, fn, c(nvic = "victim"))
  }
  off <- .nbcnt(off, t, inc, fn, c(nofr = "offender", narr = "arrestee"))
  .nbadd(off, t[["incident"]], "incident_id")
}

#' The victim unit: a row per victim-offense pair with the victim's and the
#' offense's columns; attribute miss: pairs without offense, without victim.
#' @noRd
.nbvic <- function(off, t, o, fn) {
  vo <- t[["victim_offense"]]
  vid <- .nbkey(t, "victim", "victim_id", fn)
  p <- data.frame(
    victim_id = .nbcol(vo, "victim_id", "victim_offense", fn),
    offense_id = .nbcol(vo, "offense_id", "victim_offense", fn)
  )
  miss <- c(sum(is.na(match(p[["offense_id"]], o))),
            sum(is.na(match(p[["victim_id"]], vid))))
  p <- .nbadd(p, t[["victim"]], "victim_id")
  # a pair whose victim is missing takes its incident from the offense
  i <- match(p[["offense_id"]], o)
  if (is.null(p[["incident_id"]])) {
    p[["incident_id"]] <- off[["incident_id"]][i]
  } else {
    na <- is.na(p[["incident_id"]])
    p[["incident_id"]][na] <- off[["incident_id"]][i[na]]
  }
  p <- .nbadd(p, off, "offense_id")
  structure(p, miss = miss)
}

#' d with the columns of e that d does not have, matched by the key k.
#' @noRd
.nbadd <- function(d, e, k) {
  i <- match(d[[k]], e[[k]])
  for (nm in setdiff(names(e), names(d))) d[[nm]] <- e[[nm]][i]
  d
}

#' The states of fbiblk(): NULL, or two-letter abbreviations for NIBRS.
#' @noRd
.fbistate <- function(state, set, fn) {
  if (is.null(state)) {
    return(invisible(NULL))
  }
  if (set != "nibrs") {
    .ckstop(fn, "`state` is for the set \"nibrs\" only")
  }
  if (!is.character(state) || !length(state) ||
        !all(grepl("^[A-Za-z]{2}$", state))) {
    .ckstop(fn, "`state` must be two-letter state abbreviations")
  }
  invisible(NULL)
}

#' The folder of fbiblk(): NULL, or one that exists.
#' @noRd
.fbidir <- function(dir, fn) {
  ok <- is.null(dir) ||
    (is.character(dir) && length(dir) == 1L && !is.na(dir) && dir.exists(dir))
  if (!ok) {
    .ckstop(fn, "`dir` must be a folder that exists")
  }
  invisible(NULL)
}

#' One number of an index (a year), NA when it is not one.
#' @noRd
.fbinum <- function(v) {
  v <- suppressWarnings(as.numeric(v))
  if (length(v) == 1L) v else NA_real_
}

#' The web application of the Crime Data Explorer, and the address of its
#' service that signs a download.
#' @noRd
.fbiapp <- "https://cde.ucr.cjis.gov/LATEST"

#' The rows of the table of files.
#' @noRd
.fbirow <- function(set, file, state, year, key) {
  data.frame(
    set = rep(set, length(key)),
    file = file,
    state = state,
    year = as.integer(year),
    key = key,
    url = sprintf("%s/s3/signedurl?key=%s", .fbiapp,
                  vapply(key, .srenc, "", USE.NAMES = FALSE)),
    bytes = rep(NA_real_, length(key))
  )
}

#' One index of the web application, as lists.
#' @noRd
.fbijs <- function(f, fn) {
  .srjson(sprintf("%s/webapp/assets/JSON/%s", .fbiapp, f),
          "the list of files", fn)
}

#' The NIBRS incident files: a state's years from its first NIBRS year
#' (not before 1985, the page's first year) to the publication year, less
#' the years without data.
#' @noRd
.fbinib <- function(fn) {
  p <- .fbijs("participation.json", fn)
  st <- .fbijs("states/states.json", fn)[["results"]]
  loc <- p[["locations"]]
  py <- p[["publication-year"]]
  if (!is.list(loc) || !is.numeric(py) || !is.list(st)) {
    .ckstop(fn, "the Crime Data Explorer sent a list of files it cannot read")
  }
  nm <- vapply(st, function(x) .srchr(x[["state_name"]]), "")
  ab <- vapply(st, function(x) .srchr(x[["state_abbr"]]), "")
  nm <- gsub(" ", "-", tolower(nm), fixed = TRUE)
  r <- lapply(names(loc), function(k) {
    .fbiloc(loc[[k]][["nibrs"]], ab[match(k, nm)], py)
  })
  do.call(rbind, c(list(.fbirow("nibrs", character(0), character(0),
                                integer(0), character(0))), r))
}

#' The NIBRS files of one state (abbreviation a, its entry n of the
#' participation index) up to the publication year py.
#' @noRd
.fbiloc <- function(n, a, py) {
  y0 <- if (is.list(n)) .fbinum(n[["initial-year"]]) else NA_real_
  if (anyNA(c(a, y0)) || y0 > py) {
    return(NULL)
  }
  y <- setdiff(seq(max(y0, 1985), py), unlist(n[["no-data-years"]]))
  if (!length(y)) {
    return(NULL)
  }
  y <- as.integer(y)
  .fbirow("nibrs", "incident", a, y,
          sprintf("nibrs/incident/%d/%s-%d.zip", y, a, y))
}

#' The master files of the Summary Reporting System, by year.
#' @noRd
.fbisrs <- function(fn) {
  m <- Filter(is.list, .fbijs("downloads/masters.json", fn))
  r <- lapply(m, function(x) {
    id <- .srchr(x[["id"]])
    y0 <- .fbinum(x[["minYear"]])
    y1 <- .fbinum(x[["maxYear"]])
    if (anyNA(c(id, y0, y1)) || y1 < y0) {
      return(NULL)
    }
    y <- seq(y0, y1)
    .fbirow("srs", id, NA_character_, y,
            sprintf("master_files/%s/%s-%d.zip", id, id, as.integer(y)))
  })
  do.call(rbind, c(list(.fbirow("srs", character(0), character(0),
                                integer(0), character(0))), r))
}

#' The files of a collection index (hate-crime.json, leoka.json): one per
#' collection and year, the hate crime keys as listed, the LEOKA ones under
#' leoka/<year>/.
#' @noRd
.fbicol <- function(f, set, fn) {
  m <- .fbijs(paste0("downloads/", f, ".json"), fn)
  cl <- Filter(is.list, m[["collections"]])
  r <- lapply(cl, function(x) {
    d <- Filter(function(v) is.character(v) && length(v) == 1L,
                x[["downloads"]])
    if (!length(d)) {
      return(NULL)
    }
    k <- unlist(d, use.names = FALSE)
    if (set == "leoka") k <- sprintf("leoka/%s/%s", names(d), k)
    .fbirow(set, .srchr(x[["id"]]), NA_character_,
            suppressWarnings(as.integer(names(d))), k)
  })
  do.call(rbind, c(list(.fbirow(set, character(0), character(0),
                                integer(0), character(0))), r))
}

#' The files of t downloaded into dir, each by the address the service
#' signs for it.
#' @noRd
.fbidown <- function(t, dir, over, wait, fn) {
  t[["path"]] <- file.path(dir, basename(t[["key"]]))
  t[["sha256"]] <- NA_character_
  for (i in seq_len(nrow(t))) {
    s <- .srjson(t[["url"]][[i]], sprintf("the file `%s`", t[["key"]][[i]]),
                 fn)
    u <- if (is.list(s)) .srchr(s[[t[["key"]][[i]]]]) else NA_character_
    if (is.na(u)) {
      .ckstop(fn, "the FBI does not hold the file `%s`", t[["key"]][[i]])
    }
    g <- .clas(fn, srcget(u, t[["path"]][[i]], over = over, wait = wait))
    t[["bytes"]][[i]] <- g[["bytes"]]
    t[["sha256"]][[i]] <- g[["sha256"]]
  }
  t
}

#' The research-ready copies: NACJD's series and Kaplan's concatenated
#' files (each DOI resolved on 2026-11-22).
#' @noRd
.fbialt <- function() {
  k <- "Jacob Kaplan's Concatenated Files: "
  u <- "Uniform Crime Reporting Program Data: "
  uu <- "Uniform Crime Reporting (UCR) Program Data: "
  data.frame(
    title = c(
      "Uniform Crime Reporting Program Data Series",
      "National Incident-Based Reporting System (NIBRS) Series",
      paste0(k, u, "Offenses Known and Clearances by Arrest (Return A)"),
      paste0(k, "National Incident-Based Reporting System (NIBRS) Data"),
      paste0(k, uu, "Arrests by Age, Sex, and Race"),
      paste0(k, uu, "Hate Crime Data"),
      paste0(k, uu, "Supplementary Homicide Reports (SHR)"),
      paste0(k, u, "Law Enforcement Officers Killed and Assaulted (LEOKA)")
    ),
    publisher = c(rep("NACJD, ICPSR", 2L), rep("Kaplan, openICPSR", 6L)),
    doi = c(NA, NA, paste0("10.3886/E", c(100707, 118281, 102263, 103500,
                                         100699, 102180))),
    url = c(
      "https://www.icpsr.umich.edu/web/NACJD/series/57",
      "https://www.icpsr.umich.edu/web/NACJD/series/128",
      paste0("https://doi.org/10.3886/E", c(100707, 118281, 102263, 103500,
                                            100699, 102180))
    )
  )
}

#' The interface's address, without the key.
#' @noRd
.fbiapiurl <- "https://api.usa.gov/crime/fbi/cde"

#' The address of a request of fbiget(), its arguments checked.
#' @noRd
.fbiurl <- function(what, place, offense, from, to, type, fn) {
  pl <- .fbiplace(place, fn)
  off <- .fbioff(offense, what, fn)
  if (what == "agency") {
    if (is.na(pl[["st"]]) || !is.na(pl[["ori"]])) {
      .ckstop(fn, "`place` must be a state for what = \"agency\"")
    }
    return(sprintf("%s/agency/byStateAbbr/%s", .fbiapiurl, pl[["st"]]))
  }
  y <- .fbiyears(from, to, fn)
  if (what == "pe") {
    p <- if (is.na(pl[["st"]])) "" else paste0("/", pl[["st"]])
    if (!is.na(pl[["ori"]])) p <- sprintf("%s/%s", p, pl[["ori"]])
    return(sprintf("%s/pe%s?from=%d&to=%d", .fbiapiurl, p, y[[1L]],
                   y[[2L]]))
  }
  where <- if (!is.na(pl[["ori"]])) {
    sprintf("agency/%s", pl[["ori"]])
  } else if (!is.na(pl[["st"]])) {
    sprintf("state/%s", pl[["st"]])
  } else {
    "national"
  }
  grp <- c(summarized = "summarized", arrest = "arrest", hate = "hate-crime",
           nibrs = "nibrs", shr = "shr", property = "supplemental")[[what]]
  q <- sprintf("from=01-%d&to=12-%d", y[[1L]], y[[2L]])
  if (what != "summarized") q <- paste0("type=", type, "&", q)
  path <- if (is.na(off)) where else sprintf("%s/%s", where, off)
  sprintf("%s/%s/%s?%s", .fbiapiurl, grp, path, q)
}

#' place as a state (st) and an agency (ori), NA where not given; an ORI
#' gives its state, its first two letters.
#' @noRd
.fbiplace <- function(place, fn) {
  st <- NA_character_
  ori <- NA_character_
  if (!is.null(place)) {
    ok <- is.character(place) && length(place) == 1L && !is.na(place)
    if (ok && grepl("^[A-Za-z]{2}$", place)) {
      st <- toupper(place)
    } else if (ok && grepl("^[A-Za-z]{2}[A-Za-z0-9]{7}$", place)) {
      ori <- toupper(place)
      st <- substr(ori, 1L, 2L)
    } else {
      .ckstop(fn, paste(
        "`place` must be a state abbreviation (\"VT\") or an agency's",
        "ORI (\"VT0090200\"), or NULL"
      ))
    }
  }
  c(st = st, ori = ori)
}

#' The offense code of a request (NA where the group takes none).
#' @noRd
.fbioff <- function(offense, what, fn) {
  if (what %in% c("shr", "pe", "agency")) {
    if (!is.null(offense)) {
      .ckstop(fn, "`offense` is not used for what = \"%s\"", what)
    }
    return(NA_character_)
  }
  if (is.null(offense)) {
    if (what %in% c("arrest", "hate")) {
      return("all")
    }
    .ckstop(fn, "`offense` is needed for what = \"%s\"", what)
  }
  ok <- is.character(offense) && length(offense) == 1L
  if (!ok || !grepl("^([A-Za-z0-9*]{1,4}|all)$", offense)) {
    .ckstop(fn, "`offense` must be one code of the interface, such as \"V\"")
  }
  offense
}

#' The first and last years, four digits each, from <= to.
#' @noRd
.fbiyears <- function(from, to, fn) {
  if (is.null(from)) {
    .ckstop(fn, "`from` is needed: the first year")
  }
  from <- .cknum(from, "from", fn, min = 1000, max = 9999, whole = TRUE)
  to <- .cknum(to, "to", fn, min = 1000, max = 9999, whole = TRUE)
  if (from > to) {
    .ckstop(fn, "`from` must not be after `to`")
  }
  as.integer(c(from, to))
}

#' The key: key, or the environment variable FBI_API_KEY; letters,
#' digits, - and _ only (it goes in a header), never echoed.
#' @noRd
.fbikey <- function(key, fn) {
  if (is.null(key)) {
    key <- Sys.getenv("FBI_API_KEY", "")
  }
  if (!is.character(key) || length(key) != 1L || is.na(key) || !nzchar(key)) {
    .ckstop(fn, paste(
      "no key: set the environment variable FBI_API_KEY, or give `key`",
      "(a free key from https://api.data.gov/signup/)"
    ))
  }
  if (!grepl("^[A-Za-z0-9_-]+$", key)) {
    .ckstop(fn, "`key` must be letters, digits, - and _ only")
  }
  key
}

#' text with every occurrence of the key replaced by <key>.
#' @noRd
.fbimask <- function(text, key) gsub(key, "<key>", text, fixed = TRUE)

#' Before the key goes out: url is on the interface (https, api.usa.gov),
#' and asked without the key it does not redirect. R's libcurl connection
#' follows every redirect and sends the X-Api-Key header along wherever
#' it leads, with no way to stop it; so a URL that redirects is refused
#' and the key is never sent. (A server that redirects only a request with
#' a key is not caught; that server is the one that issued the key.)
#' @noRd
.fbikeyok <- function(url, wait) {
  if (!startsWith(url, paste0(.fbiapiurl, "/"))) {
    stop("the key is not sent: the address is not on ", .fbiapiurl,
         call. = FALSE)
  }
  h <- tryCatch(
    .fbihead(url, as.integer(ceiling(wait))),
    error = function(e) NULL
  )
  st <- attr(h, "status")
  if (!is.null(st) && st >= 300 && st < 400) {
    loc <- sub("^[Ll]ocation:[[:space:]]*", "",
               grep("^[Ll]ocation:", h, value = TRUE)[1L])
    stop("the key is not sent: api.usa.gov redirects (", st, ") to ",
         trimws(if (is.na(loc)) "another address" else loc), call. = FALSE)
  }
  invisible(TRUE)
}

#' The headers of url without following a redirect (a seam for tests).
#' @noRd
.fbihead <- function(url, wait) {
  curlGetHeaders(url, redirect = FALSE, timeout = wait)
}

#' url downloaded to dest with the key in the X-Api-Key header (the
#' download itself, apart so that a test can stand in for it).
#' @noRd
.fbidl <- function(url, dest, key, wait) {
  if (grepl("^https?://", url)) .fbikeyok(url, wait)
  to <- suppressWarnings(as.numeric(getOption("timeout", 60))[1L])
  old <- options(timeout = max(wait, to, na.rm = TRUE))
  on.exit(options(old), add = TRUE)
  h <- c(
    "User-Agent" = paste0("crimlab/", utils::packageVersion("crimlab"),
                          " (+https://crimlab.dev)"),
    "X-Api-Key" = key
  )
  # in one stream with a limit (.odstream()): the answer is read whole
  .odstream(url, dest, h, 2^31 - 1)
}

#' The JSON the interface answers at url, as lists; every failure refuses
#' in fn's name with the key masked.
#' @noRd
.fbiapi <- function(url, key, wait, fn) {
  tmp <- tempfile("clfbi")
  on.exit(unlink(tmp), add = TRUE)
  rc <- tryCatch(
    .fbidl(url, tmp, key, wait),
    error = .tlerr(identity),
    warning = function(w) w
  )
  if (inherits(rc, "condition") || !identical(as.integer(rc), 0L)) {
    m <- if (inherits(rc, "condition")) .fbimask(conditionMessage(rc), key)
    .netstop(fn, "%s", .fbiwhy(if (is.null(m)) "" else m, url, wait))
  }
  tryCatch(
    .odjson(readBin(tmp, "raw", file.size(tmp))),
    error = function(e) {
      .ckstop(fn, "api.usa.gov answered with something that is not JSON")
    }
  )
}

#' A failed request in words: the key refused (403), the request refused
#' (400), else as .odwhy() says it.
#' @noRd
.fbiwhy <- function(m, url, wait) {
  if (startsWith(m, "the key is not sent")) {
    return(m)
  }
  if (grepl("status was '403|Forbidden", m)) {
    return(paste(
      "api.usa.gov refused the key (403): check FBI_API_KEY, or ask for",
      "a key at https://api.data.gov/signup/"
    ))
  }
  if (grepl("status was '400|Bad Request", m)) {
    return(sprintf(paste(
      "api.usa.gov refused the request (400): an offense, place or year",
      "it does not serve, at %s"
    ), url))
  }
  .odwhy(m, url, "the data", wait)
}

#' The series of an answer as rows: where each sits, its name, the period
#' (and its year and month) and the value. Text leaves (headers, dates of
#' refresh) are left out.
#' @noRd
.fbitidy <- function(j) {
  r <- .fbiwalk(j, character(0))
  out <- if (length(r)) {
    do.call(rbind, r)
  } else {
    data.frame(table = character(0), series = character(0),
               period = character(0), value = numeric(0))
  }
  p <- out[["period"]]
  mm <- grepl("^[0-9]{2}-[0-9]{4}$", p)
  out[["year"]] <- suppressWarnings(as.integer(ifelse(mm, substr(p, 4L, 7L),
                                                      p)))
  out[["month"]] <- ifelse(mm, as.integer(substr(p, 1L, 2L)), NA_integer_)
  rownames(out) <- NULL
  out[c("table", "series", "period", "year", "month", "value")]
}

#' The leaves of x under path: a named list of numbers (or nulls) is a
#' series; a named list of lists is walked into.
#' @noRd
.fbiwalk <- function(x, path) {
  if (!is.list(x) || is.null(names(x)) || !length(x)) {
    return(list())
  }
  num <- vapply(x, function(v) {
    is.null(v) || (is.numeric(v) && length(v) == 1L)
  }, NA)
  if (all(num) && length(path)) {
    v <- vapply(x, function(z) if (is.null(z)) NA_real_ else z, 0)
    return(list(data.frame(
      table = paste(path[-length(path)], collapse = "/"),
      series = path[[length(path)]],
      period = names(x),
      value = unname(v)
    )))
  }
  unlist(lapply(names(x), function(k) .fbiwalk(x[[k]], c(path, k))),
         recursive = FALSE)
}

#' The agencies of an answer of agency/byStateAbbr: a row per agency, a
#' column per field (numbers, TRUE or FALSE, or text).
#' @noRd
.fbiags <- function(j) {
  a <- Filter(is.list, unlist(unname(Filter(is.list, j)), recursive = FALSE))
  f <- unique(unlist(lapply(a, names)))
  cols <- lapply(f, function(k) {
    v <- lapply(a, function(x) x[[k]])
    one <- lengths(v) == 1L
    v[!one] <- list(NA)
    if (all(vapply(v, function(z) is.numeric(z) || is.na(z), NA))) {
      as.numeric(unlist(v))
    } else if (all(vapply(v, is.logical, NA))) {
      as.logical(unlist(v))
    } else {
      vapply(v, function(z) if (is.na(z)) NA_character_ else .srchr(z), "")
    }
  })
  out <- as.data.frame(stats::setNames(cols, f), stringsAsFactors = FALSE)
  if (!length(f)) out <- data.frame(ori = character(0))
  out
}
