# The FBI's crime data: the Crime Data Explorer's interface, its bulk
# files, and the segments of the National Incident-Based Reporting System
# joined into one table. Nothing about the data is written here but where
# to ask: the files and their years are read from the publisher at every
# call.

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
#' (`noff`, `nvic`, `nofr`, `narr`, `nprop`). `"offense"`: a row per
#' offense, with its incident's columns, its name, `crime_against` and
#' `offense_category_name`, the number of its victims (`nvic`, by
#' `victim_offense` when given) and the incident's numbers of offenders
#' and arrestees. `"victim"`: a row per victim-offense pair, with the
#' victim's, the offense's and the incident's columns and the offense's
#' name. A column whose name the table already has (`data_year`) is kept
#' from the unit's own table.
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
#' @param tabs The tables of one download: a named list of data frames.
#' @param unit `"offense"` (the default), `"incident"` or `"victim"`.
#' @return A data frame at the unit, with the attribute `unmatched`, a
#'   named integer vector.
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
#' @examples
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
#' offense's columns; attribute miss: pairs without offense, without
#' victim.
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
