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

#' Criminal careers from a person-period table
#'
#' The criminal career paradigm splits the volume of crime into who takes
#' part (participation), how often those who take part offend while they
#' are active (frequency, `lambda`), when they start (onset), how long
#' they go on (career length) and when they stop (desistance), and asks
#' how the offences are spread over people (Blumstein, Cohen, Roth and
#' Visher 1986; Piquero, Farrington and Blumstein 2003). `crcar()`
#' computes these from one row per person and period (a year, or an age),
#' with the number of offences in the period, or 0 and 1 for none and
#' some: the long form [wdlng()] makes from a wide panel.
#'
#' Per person, over the periods observed (a period with `y` missing is
#' not observed): `onset` and `lastoff`, the periods of the first and the
#' last offence; `career = lastoff - onset`; `active`, the periods with an
#' offence; `total`, the offences; `lambda = total / active`, offences per
#' active period; `gap`, the longest time between two successive periods
#' with offences; `chronic`, `total` at least `chr` (5 by default: the
#' "chronic" offenders of Wolfgang, Figlio and Sellin 1972 had five or
#' more police contacts). `status` follows a stated rule: `"never"`
#' without an offence; `"desisted"` when the last `k` periods observed
#' (3 by default) hold no offence; `"active"` otherwise.
#'
#' Desistance here is a statement about the periods observed and nothing
#' more: the data end at `last`, and a person seen to the age of 25 who
#' has `"desisted"` by this rule may offend at 30. Desistance is a
#' process, and a rule of `k` clean periods is one of several measures of
#' it (Laub and Sampson 2001; Bushway, Piquero, Broidy, Cauffman and
#' Mazerolle 2001); the share called desisters grows as `k` shrinks.
#'
#' For the population, by period: `n` observed, `off` with an offence,
#' participation `prev = off / n`, cumulative participation `cum` (the
#' share of those observed in the period who have offended in it or in an
#' earlier observed period), `lambda`, offences per offender in the
#' period, and `rate = prev * lambda`, offences per person, which by age
#' is the aggregate age-crime curve (Farrington 1986). `top` is the share
#' of all offences due to the top fractions of people, with the Gini
#' coefficient, by [cconc()].
#'
#' Errors: `d` not a data frame; `id`, `time` or `y` not a column;
#' `time` not numbers without missing values; `y` not counts from 0 (or
#' labelled codes, or missing); a person with two rows for one period;
#' `k` not a whole number from 1; `chr` not a number from 1; `top` not
#' shares above 0 and at most 1.
#'
#' @param d The person-period table: a data frame.
#' @param id The name of the column that identifies a person.
#' @param y The name of the column of offences in the period: counts
#'   from 0, or 0 and 1; `NA` for a period not observed.
#' @param time The name of the column of periods (years or ages):
#'   numbers.
#' @param k The clean periods at the end of observation that make a
#'   person a desister: a whole number from 1.
#' @param chr The offences that make a person chronic: a number from 1.
#' @param top The fractions of people, from the most active, whose share
#'   of the offences is reported: numbers above 0, at most 1.
#' @return An object of class `crcar`, a list: `per`, one row per person
#'   in the order of their first row (`id`, `nobs`, `first`, `last`,
#'   `ever`, `onset`, `lastoff`, `career`, `active`, `total`, `lambda`,
#'   `gap`, `chronic`, `status`; `NA` where not defined, and all but
#'   `nobs`, 0, `NA` for a person with no period observed); `pop`, one row
#'   per period (`time`, `n`, `off`, `prev`, `cum`, `lambda`, `rate`);
#'   `top` (`frac`, `units`, `share`, as [cconc()] gives it; `NULL`
#'   without offences); `stat`, a named vector: `persons` (with a period
#'   observed), `offenders`, `prev`, `lambda` (offences per active period,
#'   all people), `mean` (offences per offender), `chronic` (persons),
#'   `chrshare` (their share of the offences) and `gini`; and `k`.
#' @references
#'   Blumstein, A., Cohen, J., Roth, J. A. and Visher, C. A. (eds.)
#'   (1986). *Criminal Careers and "Career Criminals"*.
#'   National Academy Press, Washington, DC. \doi{10.17226/922}
#'
#'   Piquero, A. R., Farrington, D. P. and Blumstein, A. (2003). The
#'   criminal career paradigm. *Crime and Justice*, 30, 359-506.
#'   \doi{10.1086/652234}
#'
#'   Wolfgang, M. E., Figlio, R. M. and Sellin, T. (1972). *Delinquency in
#'   a Birth Cohort*. University of Chicago Press, Chicago.
#'   ISBN 978-0-226-90553-2.
#'
#'   Farrington, D. P. (1986). Age and crime. *Crime and Justice*, 7,
#'   189-250. \doi{10.1086/449114}
#'
#'   Laub, J. H. and Sampson, R. J. (2001). Understanding desistance from
#'   crime. *Crime and Justice*, 28, 1-69. \doi{10.1086/652208}
#'
#'   Bushway, S. D., Piquero, A. R., Broidy, L. M., Cauffman, E. and
#'   Mazerolle, P. (2001). An empirical framework for studying desistance
#'   as a process. *Criminology*, 39(2), 491-516.
#'   \doi{10.1111/j.1745-9125.2001.tb00931.x}
#' @seealso [wdlng()] for the long form; [cconc()] for the concentration;
#'   [agemix()] for the age-crime curve of a mixture of types; [gbtrj()]
#'   for groups of trajectories.
#' @examples
#' d <- data.frame(
#'   id = rep(1:4, each = 6), age = rep(14:19, 4),
#'   n = c(0, 1, 2, 0, 0, 0,  0, 0, 0, 0, 0, 0,
#'         1, 3, 2, 4, 1, 2,  0, NA, 1, 0, NA, NA)
#' )
#' r <- crcar(d, id = "id", y = "n", time = "age", k = 2)
#' r$per
#' r$pop
#' r$stat
#' try(crcar(d, id = "id", y = "n", time = "age", k = 0))
#' @export
crcar <- function(
  d,
  id,
  y,
  time = "time",
  k = 3,
  chr = 5,
  top = c(0.05, 0.1, 0.2)
) {
  fn <- "crcar"
  a <- .crcin(d, id, y, time, fn)
  k <- .cknum(k, "k", fn, min = 1, whole = TRUE)
  chr <- .cknum(chr, "chr", fn, min = 1)
  top <- .cknum(top, "top", fn, scalar = FALSE, positive = TRUE, max = 1)
  per <- .crcper(a, k, chr)
  tot <- per[["total"]][per[["nobs"]] > 0]
  off <- sum(per[["ever"]], na.rm = TRUE)
  cc <- if (sum(tot) > 0) {
    .clas(fn, cconc(tot, fracs = top, nsim = 0))
  }
  chs <- per[["chronic"]] %in% TRUE
  stat <- c(
    persons = length(tot),
    offenders = off,
    prev = off / length(tot),
    lambda = sum(tot) / sum(per[["active"]], na.rm = TRUE),
    mean = sum(tot) / off,
    chronic = sum(chs),
    chrshare = sum(per[["total"]][chs]) / sum(tot),
    gini = if (is.null(cc)) NA_real_ else cc[["stat"]][["gini"]]
  )
  stat[!is.finite(stat)] <- NA_real_
  structure(
    list(per = per, pop = .crcpop(a), top = cc[["top"]], stat = stat,
         k = k),
    class = "crcar"
  )
}

#' @export
print.crcar <- function(x, ...) {
  s <- x[["stat"]]
  cat("crcar: ", s[["persons"]], " persons, ", s[["offenders"]],
      " offenders, desistance after ", x[["k"]], " clean periods\n",
      sep = "")
  print(s)
  print(x[["pop"]], row.names = FALSE)
  invisible(x)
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

# The person-period table of crcar() and gbtrj(): id keys, times and
# outcomes, rows ordered by person (first appearance) and then by time.
.crcin <- function(d, id, y, time, fn) {
  .pnldf(d, fn)
  for (w in c("id", "y", "time")) {
    .pnltxt(get(w), w, fn)
  }
  .pnlcol(d, c(id, time, y), fn)
  t <- d[[time]]
  if (!is.numeric(t) || anyNA(t) || !all(is.finite(t))) {
    .ckstop(fn, "`time` must name a column of numbers, none missing")
  }
  v <- .pnlcod(d[[y]])
  if (any(v < 0, na.rm = TRUE) || !all(is.finite(v[!is.na(v)])) ||
        (!is.numeric(d[[y]]) && anyNA(v[!is.na(d[[y]]) & d[[y]] != ""]))) {
    .ckstop(fn, "`y` must name a column of counts from 0, or NA")
  }
  key <- .clkey(d[[id]])
  if (anyDuplicated(.clkey(d[[id]], t))) {
    .ckstop(fn, "a person has two rows for one period")
  }
  u <- unique(key)
  p <- match(key, u)
  o <- order(p, t)
  list(id = d[[id]][!duplicated(key)], p = p[o], t = as.numeric(t[o]),
       y = v[o], np = length(u))
}

# One row per person: the measures of crcar().
.crcper <- function(a, k, chr) {
  s <- split(seq_along(a[["p"]]), factor(a[["p"]], seq_len(a[["np"]])))
  m <- vapply(s, function(i) .crc1(a[["t"]][i], a[["y"]][i], k, chr),
              numeric(13L))
  m <- matrix(m, nrow = 13L)
  st <- c("never", "desisted", "active")[m[13L, ] + 1L]
  data.frame(
    id = a[["id"]], nobs = m[1L, ], first = m[2L, ], last = m[3L, ],
    ever = m[4L, ] == 1, onset = m[5L, ], lastoff = m[6L, ],
    career = m[7L, ], active = m[8L, ], total = m[9L, ], lambda = m[10L, ],
    gap = m[11L, ], chronic = m[12L, ] == 1, status = st
  )
}

# The measures of one person from times t (increasing) and offences v.
.crc1 <- function(t, v, k, chr) {
  ob <- !is.na(v)
  t <- t[ob]
  v <- v[ob]
  n <- length(t)
  if (!n) {
    return(c(0, rep(NA_real_, 12L)))
  }
  of <- t[v > 0]
  na <- length(of)
  tot <- sum(v)
  if (!na) {
    return(c(n, t[[1L]], t[[n]], 0, NA, NA, NA, 0, tot, NA, NA, 0, 0))
  }
  lo <- of[[na]]
  gap <- if (na > 1L) max(diff(of)) else NA_real_
  st <- if (sum(t > lo) >= k) 1 else 2
  c(n, t[[1L]], t[[n]], 1, of[[1L]], lo, lo - of[[1L]], na, tot,
    tot / na, gap, as.numeric(tot >= chr), st)
}

# One row per period: participation, cumulative participation, frequency
# and the rate of offending of crcar().
.crcpop <- function(a) {
  ob <- !is.na(a[["y"]])
  t <- a[["t"]][ob]
  v <- a[["y"]][ob]
  p <- a[["p"]][ob]
  # an offence at or before each row's period, within its person (rows
  # are in time order within a person)
  ev <- as.logical(stats::ave(as.numeric(v > 0), p, FUN = cummax))
  tm <- sort(unique(t))
  g <- match(t, tm)
  n <- tabulate(g, length(tm))
  off <- tabulate(g[v > 0], length(tm))
  sy <- as.numeric(rowsum(v, g, reorder = TRUE))
  data.frame(
    time = tm, n = n, off = off, prev = off / n,
    cum = tabulate(g[ev], length(tm)) / n,
    lambda = ifelse(off > 0, sy / off, NA_real_), rate = sy / n
  )
}
