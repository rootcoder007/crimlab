#' Person-year table of a restrictive confinement release
#'
#' Reduces a placement-level release of Ontario's restrictive confinement
#' records (table a01 of the open data, one row per person, fiscal year,
#' pair of regions and alert configuration, with a count of placements) to
#' one row per person and fiscal year, carrying placement volatility
#' ([plcvol()]), alert complexity ([alrtcx()]) and the covariates of
#' Ruhela (2026): gender, age group, fiscal year and regional cluster (the
#' regions the person-year's records name, sorted and joined by `" + "`).
#'
#' `x` is the table, or a key of the open data service read by [odtab()].
#' Columns are found by `cols`, whose defaults are the names the release
#' has always used, matched without regard to case or underscores, so the
#' publisher's `end_fiscal_year` finds `EndFiscalYear`. The fiscal years
#' are those in the data; `years` keeps some of them. Identifiers are
#' reassigned every fiscal year in the release, so the person-year is the
#' unit, never the person.
#'
#' Rows missing any column used are dropped and counted (attribute
#' `drop`); an alert flag that is neither yes nor no (nor 1 or 0) is a
#' missing one. Alert complexity counts the six configurations the release
#' shows (`keep`), as the published analysis does.
#'
#' \strong{Setting and notation.} A release row \eqn{r} carries a
#' person-year \eqn{(i, t)} (identifier and fiscal year), the regions
#' \eqn{A_r} at placement and \eqn{B_r} of the most recent placement,
#' the flags \eqn{(f_{r1}, f_{r2}, f_{r3})}{(f_r1, f_r2, f_r3)} of `mh`,
#' `sr`, `sw` and the placement count \eqn{N_r} (`np`). For the rows
#' \eqn{R_{it}}{R_it} of person-year \eqn{(i, t)}, \eqn{n = |R_{it}|}{n
#' = |R_it|}, \eqn{\mathrm{np} = \sum_{r \in R_{it}} N_r}{np = sum_(r in
#' R_it) N_r}, `within`, `across`, `vm` are \eqn{v} of [plcvol()] and
#' `ac`, `cx`, `anyal` those of [alrtcx()] on the same rows, and
#' \deqn{\mathrm{rc} = \mathrm{join}\big(\mathrm{sort}\{A_r, B_r : r \in
#' R_{it}\}, \text{" + "}\big)}{rc = the distinct A_r and B_r of R_it,
#' sorted (radix, C locale) and joined by " + "}
#' (the distinct regions, sorted bytewise); `gender` and `age` are those
#' of the first row of the person-year. The printed yearly means are
#' \eqn{\bar{\mathrm{cx}}_t}{mean cx_t} and \eqn{\bar v_t}{mean vm_t}
#' over the person-years of year \eqn{t}; the pooled mean over years is
#' \eqn{\sum_t m_t \bar v_t / \sum_t m_t}{sum_t m_t vbar_t / sum_t m_t},
#' \eqn{m_t} the person-years of year \eqn{t}, that is the mean over all
#' person-years: `proof("otpyr")`.
#'
#' \strong{Algorithm.} The columns are matched, the rows with any used
#' column missing (or a flag in none of the accepted forms) dropped, so
#' both counts see the same rows; [plcvol()] and [alrtcx()] run on the
#' kept rows with the key (identifier, year), and their person-years
#' must agree. One ordering of the rows, \eqn{O(n \log n)}{O(n log n)};
#' nothing is estimated, so there is no variance.
#'
#' \strong{Assumptions.} An identifier names one person within a fiscal
#' year only (the release reassigns them); rows of the release are
#' complete records of placements. The release has no dates, so `across`
#' rests on the order `ord` imposes.
#'
#' The release is the Ontario Ministry of the Solicitor General's, in the
#' Ontario Data Catalogue under the Open Government Licence - Ontario (see
#' [ckanres()]); the package holds none of it. With a key, `x` is loaded
#' by [odtab()] (its requests, checks and errors); with a data frame
#' nothing is fetched.
#'
#' @param x A data frame, or the key of a table of the open data service.
#' @param cols The column names: a named character vector with any of
#'   `year`, `id`, `ra`, `rb`, `gender`, `age`, `mh`, `sr`, `sw`, `np`
#'   (the placements of the row), overriding the defaults.
#' @param years `NULL` for every fiscal year in `x`, or the years to keep.
#' @param ord The order of the records for [plcvol()] (default
#'   `"region"`).
#' @param keep The alert configurations counted by [alrtcx()]: three-digit
#'   codes of the flags `mh`, `sr`, `sw` in that order, 1 for yes (default
#'   the six of the release, `c("100", "010", "110", "011", "111", "000")`).
#' @param base The data service, for a key (see [odtab()]).
#' @return A data frame of class `otpyr`, one row per person-year, in the
#'   order [plcvol()] gives them: `id`
#'   (the identifier of the release), `year` (the fiscal year), `n` (rows
#'   of the release), `np` (placements, the sum of the column `np`),
#'   `within`, `across` and `vm` (the changes of region within a record,
#'   between records, and their sum, as [plcvol()] counts them), `ac`
#'   (distinct alert configurations among `keep`), `cx` (1 when `ac` is 2
#'   or more, else 0) and `anyal` (1 when any record carries an alert), as
#'   [alrtcx()] counts them, `gender` and `age` (those of the person-year's
#'   first row) and `rc` (the regional cluster). Attributes: `years` (the
#'   fiscal years kept), `drop` (the rows dropped) and `ord`. Printing
#'   shows, per fiscal year, the person-years and the means of `cx` and
#'   `vm`.
#'
#'   The counts describe records, not people: a high volatility or
#'   complexity is a feature of how placements were recorded in a year,
#'   not a finding about the person behind an identifier.
#'   Without the internet, or when the publisher does not answer, a
#'   message saying why and an invisible `NULL` (no error).
#' @inherit plcvol references
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' d <- data.frame(
#'   EndFiscalYear = c(2025, 2025, 2025, 2026, 2026),
#'   UniqueIndividual_ID = c("a", "a", "b", "a", "c"),
#'   Region_AtTimeOfPlacement = c("East", "West", "East", "North", "East"),
#'   Region_MostRecentPlacement = c("East", "West", "East", "East", "East"),
#'   Gender = "Male", Age_Category = "25 to 49",
#'   MentalHealth_Alert = c("Yes", "No", "No", "No", "Yes"),
#'   SuicideRisk_Alert = "No", SuicideWatch_Alert = "No",
#'   Number_Of_Placements = c(3, 1, 2, 4, 1)
#' )
#' otpyr(d)
#' @export
otpyr <- function(
  x,
  cols = NULL,
  years = NULL,
  ord = "region",
  keep = c("100", "010", "110", "011", "111", "000"),
  base = getOption("crimlab.data", "https://data.crimlab.dev")
) {
  .soft({
    fn <- "otpyr"
    d <- .otin(x, .otcn(cols, fn), base, fn)
    ok <- .otok(d, years, fn)
    d <- d[ok, , drop = FALSE]
    key <- list(id = d$id, year = d$year)
    v <- .clas(fn, plcvol(d$ra, d$rb, key, ord = ord))
    a <- .clas(fn, alrtcx(d[c("mh", "sr", "sw")], key, keep = keep))
    pk <- c("id", "year", "n")
    if (!identical(unclass(v)[pk], unclass(a)[pk])) {
      .ckstop(fn, "the two counts do not cover the same person-years")
    }
    k <- paste(d$id, d$year, sep = "\r")
    first <- !duplicated(k)
    out <- data.frame(
      v[c("id", "year", "n")],
      np = as.vector(tapply(as.numeric(d$np), factor(k, unique(k)), sum)),
      v[c("within", "across", "vm")],
      a[c("ac", "cx", "anyal")],
      gender = d$gender[first],
      age = d$age[first],
      rc = .otrc(d$ra, d$rb, k),
      stringsAsFactors = FALSE
    )
    structure(
      out,
      class = c("otpyr", "data.frame"),
      years = sort(unique(d$year)),
      drop = sum(!ok),
      ord = ord
    )
  })
}

#' @export
print.otpyr <- function(x, ...) {
  yrs <- attr(x, "years")
  cat(
    "otpyr: ",
    nrow(x),
    " person-years, fiscal years ",
    paste(range(yrs), collapse = "-"),
    " (",
    length(yrs),
    ")",
    if (attr(x, "drop") > 0) sprintf(", %d rows dropped", attr(x, "drop")),
    "\n",
    sep = ""
  )
  tab <- data.frame(
    year = yrs,
    py = as.vector(table(factor(x$year, yrs))),
    cx = as.vector(tapply(x$cx, factor(x$year, yrs), mean)),
    vm = as.vector(tapply(x$vm, factor(x$year, yrs), mean))
  )
  print(tab, row.names = FALSE, digits = 4)
  invisible(x)
}

#' otpyr(): the release (a data frame, or a key of the service) reduced to
#' the columns named cn, renamed to their short names
#' @noRd
.otin <- function(x, cn, base, fn) {
  if (is.character(x) && length(x) == 1L) {
    x <- .clas(fn, odtab(x, cols = unname(cn), base = base))
  }
  if (!is.data.frame(x)) {
    .ckstop(fn, "`x` must be a data frame or a table key")
  }
  .cktxtdf(x, "x", fn)
  d <- x[.odcol(unname(cn), names(x), fn)]
  names(d) <- names(cn)
  d
}

#' otpyr(): the rows kept, complete and in the years asked. A flag that is
#' neither yes nor no is a missing one: the record is dropped here, so that
#' both counts see the same records.
#' @noRd
.otok <- function(d, years, fn) {
  fl <- .acflags(d[c("mh", "sr", "sw")], fn)
  ok <- stats::complete.cases(d) & rowSums(is.na(fl)) == 0L
  if (!is.null(years)) {
    if (!is.atomic(years) || !length(years)) {
      .ckstop(fn, "`years` must be NULL or the fiscal years to keep")
    }
    ok <- ok & d$year %in% years
  }
  if (!any(ok)) {
    .ckstop(fn, "no row has every column present in the years asked")
  }
  ok
}

#' The column names, defaults overridden by cols.
#' @noRd
.otcn <- function(cols, fn) {
  cn <- c(
    year = "EndFiscalYear",
    id = "UniqueIndividual_ID",
    ra = "Region_AtTimeOfPlacement",
    rb = "Region_MostRecentPlacement",
    gender = "Gender",
    age = "Age_Category",
    mh = "MentalHealth_Alert",
    sr = "SuicideRisk_Alert",
    sw = "SuicideWatch_Alert",
    np = "Number_Of_Placements"
  )
  if (is.null(cols)) {
    return(cn)
  }
  if (
    !is.character(cols) ||
      is.null(names(cols)) ||
      !all(names(cols) %in% names(cn))
  ) {
    .ckstop(fn, "`cols` must be named by %s", toString(names(cn)))
  }
  cn[names(cols)] <- cols
  cn
}

#' The regional cluster of each person-year: its regions, sorted, joined.
#' @noRd
.otrc <- function(ra, rb, k) {
  f <- factor(k, unique(k))
  r <- split(c(as.character(ra), as.character(rb)), c(f, f))
  vapply(
    r,
    function(z) paste(sort(unique(z), method = "radix"), collapse = " + "),
    "",
    USE.NAMES = FALSE
  )
}
