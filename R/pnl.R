# Panels of people over time: the reshaping of a wide panel, criminal
# careers, and group-based trajectories. The command line and the other
# languages compute the same in C++ (cli/jpnl.inc).

#' Reshape a wide panel to one row per person and period, and back
#'
#' A panel survey is often released wide: one row per person and one
#' column per item and period, the period written in the column's name,
#' as `DESTROY_CY14`, `ASSAULT_CY15` (an item, a separator `"_"`, a
#' prefix `"CY"` and the period, here the calendar year in which the
#' respondent was 14 and 15 in the recidivism file of the National
#' Longitudinal Survey of Youth 1997, ICPSR 34562). `wdlng()` turns such a
#' table into one row per person and period, with one column per item: the
#' form that [crcar()] and [gbtrj()] take. With `long = FALSE` it does the
#' reverse.
#'
#' A column's name is read as `<item><sep><prefix><period>` (`pos =
#' "end"`, the default) or `<prefix><period><sep><item>` (`pos =
#' "start"`), the period being one or more digits, read as a number (so
#' `"04"` is the period 4). `sep` and `prefix` are plain text, not
#' patterns, and either may be empty. A column whose name does not have
#' that form, and is neither `id` nor in `keep`, is left out and listed in
#' the attribute `"unparsed"` of the result: a variable measured once
#' (sex, year of birth) belongs in `keep`, which repeats it on every row of
#' the person.
#'
#' Every person gets a row for every period found in any column name; an
#' item not measured in a period (a question asked in some years only) is
#' `NA` there, so missing periods stay visible. With `codes = TRUE` (the
#' default) a text column whose values are all labelled codes, as
#' `"(1) Yes"`, or empty, becomes the numbers of the codes, an empty value
#' `NA`: the form of the ICPSR text exports.
#'
#' Back to wide (`long = FALSE`), each column other than `id`, `time` and
#' `keep` becomes one column per period, named in the same pattern (the
#' period written as R writes the number); `keep` takes each person's
#' first value.
#'
#' Errors: `d` not a data frame; `id`, `time` or a `keep` name that is
#' not a column; `sep` or `prefix` not one piece of text; no column whose
#' name has the pattern; two columns for one item and period; an item
#' named as `id`, `time` or a `keep` column; a person
#' with two rows for one period (`long = FALSE`); `time` not numeric.
#'
#' @param d The panel: a data frame.
#' @param id The name of the column that identifies a person.
#' @param sep The text between the item and the prefix of the period.
#' @param prefix The text before the period's digits (`""` for none).
#' @param pos `"end"` (the period at the end of the name, the default) or
#'   `"start"`.
#' @param long `TRUE` (the default) for wide to long, `FALSE` for long to
#'   wide.
#' @param time The name of the period column: made in the long result,
#'   read when `long = FALSE`.
#' @param keep `NULL` or the names of columns measured once per person,
#'   repeated on each of the person's rows.
#' @param codes `TRUE` (the default) turns labelled codes such as
#'   `"(0) No"` into their numbers.
#' @return With `long = TRUE`, a data frame of one row per person and
#'   period, in the order of the persons and then of the periods: `id`,
#'   `time`, the `keep` columns, then one column per item in the order of
#'   their first column; attribute `"unparsed"`, the names left out. With
#'   `long = FALSE`, a data frame of one row per person: `id`, `keep`, then
#'   for each item one column per period.
#' @references
#'   United States Department of Justice, Office of Justice Programs,
#'   Bureau of Justice Statistics (2014). *Recidivism in the National
#'   Longitudinal Survey of Youth 1997 - Standalone Data (Rounds 1 to
#'   13)*, ICPSR 34562, version 1. Inter-university Consortium for
#'   Political and Social Research. \doi{10.3886/ICPSR34562.v1}
#' @seealso [crcar()] and [gbtrj()] for the long form; [trnmat()] for
#'   moves between states.
#' @examples
#' d <- data.frame(
#'   PUBID = 1:3, SEX = c("(1) Male", "(2) Female", "(1) Male"),
#'   DESTROY_CY14 = c("(0) No", "(1) Yes", ""),
#'   DESTROY_CY15 = c("(1) Yes", "(0) No", "(0) No"),
#'   ASSAULT_CY15 = c("(0) No", "", "(1) Yes")
#' )
#' l <- wdlng(d, id = "PUBID", keep = "SEX")
#' l
#' attr(wdlng(d, id = "PUBID"), "unparsed")
#' wdlng(l, id = "PUBID", keep = "SEX", long = FALSE)
#' try(wdlng(d, id = "ID"))
#' @export
wdlng <- function(
  d,
  id,
  sep = "_",
  prefix = "CY",
  pos = c("end", "start"),
  long = TRUE,
  time = "time",
  keep = NULL,
  codes = TRUE
) {
  fn <- "wdlng"
  pos <- .ckmarg("pos", fn)
  long <- .ckflag(long, "long", fn)
  codes <- .ckflag(codes, "codes", fn)
  .pnldf(d, fn)
  .pnltxt(id, "id", fn)
  .pnlcol(d, c(id, keep), fn)
  .pnltxt(sep, "sep", fn)
  .pnltxt(prefix, "prefix", fn)
  .pnltxt(time, "time", fn)
  if (!long) {
    return(.pnlwide(d, id, time, keep, sep, prefix, pos, fn))
  }
  nm <- setdiff(names(d), c(id, keep))
  p <- .pnlsplit(nm, sep, prefix, pos)
  ok <- !is.na(p[["item"]])
  if (!any(ok)) {
    .ckstop(fn, "no column name has the form %s", .pnlform(sep, prefix, pos))
  }
  tk <- as.numeric(p[["tok"]][ok])
  if (anyDuplicated(.clkey(p[["item"]][ok], tk))) {
    .ckstop(fn, "two columns hold one item for one period")
  }
  if (any(p[["item"]][ok] %in% c(id, time, keep))) {
    .ckstop(fn, "an item has the name of `id`, `time` or a `keep` column")
  }
  tm <- sort(unique(tk))
  n <- nrow(d)
  k <- length(tm)
  r <- data.frame(rep(d[[id]], each = k), rep(tm, n))
  names(r) <- c(id, time)
  for (j in keep) {
    r[[j]] <- .pnlcodes(rep(d[[j]], each = k), codes)
  }
  src <- nm[ok]
  it <- p[["item"]][ok]
  at <- match(tk, tm)
  for (v in unique(it)) {
    col <- rep(NA, n * k)
    for (s in which(it == v)) {
      col[(seq_len(n) - 1L) * k + at[[s]]] <- .pnlv(d[[src[[s]]]])
    }
    r[[v]] <- .pnlcodes(col, codes)
  }
  structure(r, unparsed = nm[!ok])
}

# Long to wide: one row per person, one column per item and period.
.pnlwide <- function(d, id, time, keep, sep, prefix, pos, fn) {
  .pnlcol(d, time, fn)
  t <- d[[time]]
  if (!is.numeric(t)) {
    .ckstop(fn, "`time` must name a numeric column")
  }
  key <- .clkey(d[[id]])
  if (anyDuplicated(.clkey(d[[id]], t))) {
    .ckstop(fn, "a person has two rows for one period")
  }
  u <- !duplicated(key)
  r <- d[u, c(id, keep), drop = FALSE]
  row.names(r) <- NULL
  at <- match(key, key[u])
  tm <- sort(unique(t[!is.na(t)]))
  for (v in setdiff(names(d), c(id, time, keep))) {
    x <- .pnlv(d[[v]])
    for (s in tm) {
      w <- which(t == s)
      col <- rep(NA, sum(u))
      col[at[w]] <- x[w]
      nm <- if (pos == "end") {
        paste0(v, sep, prefix, as.character(s))
      } else {
        paste0(prefix, as.character(s), sep, v)
      }
      r[[nm]] <- col
    }
  }
  r
}

# The item and the period token of each name (NA where the name does not
# have the pattern): the shortest item (end) or the longest run of digits
# (start) that leaves a match.
.pnlsplit <- function(nm, sep, prefix, pos) {
  q <- function(s) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", s)
  re <- if (pos == "end") {
    paste0("^(.+?)", q(sep), q(prefix), "([0-9]+)$")
  } else {
    paste0("^", q(prefix), "([0-9]+)", q(sep), "(.+)$")
  }
  hit <- grepl(re, nm, perl = TRUE)
  a <- sub(re, "\\1", nm, perl = TRUE)
  b <- sub(re, "\\2", nm, perl = TRUE)
  item <- if (pos == "end") a else b
  tok <- if (pos == "end") b else a
  item[!hit] <- NA_character_
  tok[!hit] <- NA_character_
  list(item = item, tok = tok)
}

# The pattern of the names, for a refusal.
.pnlform <- function(sep, prefix, pos) {
  if (pos == "end") {
    sprintf("<item>%s%s<period>", sep, prefix)
  } else {
    sprintf("%s<period>%s<item>", prefix, sep)
  }
}

# A column's values as a plain vector (a factor by its labels).
.pnlv <- function(x) {
  if (is.factor(x)) as.character(x) else x
}

# Labelled codes "(k) label" as the numbers k, an empty value NA, when a
# text column holds nothing else; any other column as it is.
.pnlcodes <- function(x, codes = TRUE) {
  x <- .pnlv(x)
  if (!codes || !is.character(x)) {
    return(x)
  }
  re <- "^\\((-?[0-9]+)\\).*$"
  v <- x[!is.na(x) & x != ""]
  if (!all(grepl(re, v, perl = TRUE))) {
    return(x)
  }
  .pnlcod(x)
}

# The code of each value: a number as it is, "(k) label" as k, anything
# else (an empty value among them) NA.
.pnlcod <- function(x) {
  x <- .pnlv(x)
  if (is.numeric(x) || is.logical(x)) {
    return(as.numeric(x))
  }
  re <- "^\\((-?[0-9]+)\\).*$"
  hit <- !is.na(x) & grepl(re, x, perl = TRUE)
  r <- rep(NA_real_, length(x))
  r[hit] <- as.numeric(sub(re, "\\1", x[hit], perl = TRUE))
  num <- !hit & !is.na(x) & grepl("^-?[0-9]+(\\.[0-9]+)?$", x, perl = TRUE)
  r[num] <- as.numeric(x[num])
  r
}

# A data frame, or the refusal.
.pnldf <- function(d, fn, what = "d") {
  if (!is.data.frame(d)) {
    .ckstop(fn, "`%s` must be a data frame", what)
  }
  .cktxtdf(d, what, fn)
}

# Every name a column of d, or the refusal.
.pnlcol <- function(d, nm, fn) {
  if (!is.character(nm) || anyNA(nm)) {
    .ckstop(fn, "column names must be text")
  }
  miss <- setdiff(nm, names(d))
  if (length(miss)) {
    .ckstop(fn, "no column named %s", toString(miss))
  }
  invisible(nm)
}

# One piece of text (possibly empty), or the refusal.
.pnltxt <- function(x, what, fn) {
  if (!is.character(x) || length(x) != 1L || is.na(x)) {
    .ckstop(fn, "`%s` must be one piece of text", what)
  }
  .cktxt(x, what, fn)
}
