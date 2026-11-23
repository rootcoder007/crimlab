# The National Crime Victimization Survey: its files joined on the
# official keys, and victimisation rates the way the Bureau of Justice
# Statistics computes them. ncvrt() is computed the same in C++
# (cli/jpnl.inc); ncvjn() is R only.

#' Join the household, person and incident files of the NCVS
#'
#' The National Crime Victimization Survey (NCVS) of the United States
#' comes as three files: one record per household per interview, one per
#' person aged 12 or older per interview, one per victimisation reported.
#' A household is identified by `IDHH`, a person by `IDPER`, and an
#' interview (a reporting period: households are interviewed every six
#' months for three years) by `YEARQ`, the year and quarter; a household
#' or person record is unique only with `YEARQ` (Shook-Sa, Couzens and
#' Berzofsky 2015, section 1). `ncvjn()` joins them at the unit asked for
#' and attaches the weights of that unit under plain names, with the
#' series count of the Bureau of Justice Statistics (BJS).
#'
#' `unit = "incident"`: a row per record of `inc`, with the columns of
#' the person record (`IDPER`, `YEARQ`) and of the household record
#' (`IDHH`, `YEARQ`) that `inc` does not already have. `unit =
#' "person"`: a row per record of `per`, with its household's columns and
#' `nvic` and `vwt`, the series-adjusted count of the person's
#' victimisations in that interview and the sum of their series-adjusted
#' weights (0 without any). `unit = "household"`: a row per record of
#' `hh`, with `nvic` and `vwt` over every victimisation reported in the
#' household in that interview, personal ones included.
#'
#' The weights (collection-year weights, the ones BJS uses for annual
#' estimates): `whh`, the household weight `WGTHHCY`; `wper`, the person
#' weight `WGTPERCY`; `wvic`, the victimisation weight `WGTVICCY`; `nser`,
#' the series count; and `wser = wvic * nser`, the series-adjusted
#' victimisation weight. A series is six or more similar victimisations
#' the respondent cannot tell apart, recorded once; BJS counts it as the
#' number reported (`V4016`), at most `cap` (10), and as 6 when the number
#' is not known (`V4016` 997 or 998). A record is not a series when
#' `V4017` is 1 or 8, `V4018` 2 or 8, or `V4019` 1 or 8 (Shook-Sa,
#' Couzens and Berzofsky 2015, appendix A; Lauritsen et al. 2012). With
#' the concatenated file of ICPSR 38604, `wser` equals its `SERIES_WEIGHT`;
#' its `SERIES_IWEIGHT`, when present, is kept as `winc`. For
#' `unit = "person"` and `"household"`, `year` is the collection year,
#' the year of `YEARQ`; the incident unit has no `year` column.
#'
#' Coded variables may be numbers or the labelled text of the ICPSR
#' exports (`"(1) 1-5 incidents (not a \"series\")"`): the number in
#' brackets is the code.
#'
#' Errors: a table that is not a data frame; a key or weight column
#' missing; `per` missing for `unit = "person"`, `hh` for `unit =
#' "household"`; `cap` not a whole number from 6.
#'
#' @param inc The incident file: a data frame with `IDHH`, `IDPER`,
#'   `YEARQ`, `WGTVICCY` and `V4016` to `V4019`.
#' @param per `NULL` or the person file: `IDHH`, `IDPER`, `YEARQ`,
#'   `WGTPERCY`.
#' @param hh `NULL` or the household file: `IDHH`, `YEARQ`, `WGTHHCY`.
#' @param unit `"incident"` (the default), `"person"` or `"household"`.
#' @param cap The most victimisations a series counts for: a whole number
#'   from 6, 10 by default (BJS since 2012).
#' @return A data frame at the unit, with the weights named above, and the
#'   attribute `"unmatched"`: a named count, for `unit = "incident"` the
#'   incidents without a person record (`per`) and without a household
#'   record (`hh`); for the other units the incidents without a record of
#'   the unit (`inc`) and, for `"person"`, the person records without a
#'   household record (`hh`).
#' @references
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC.
#'
#'   Lauritsen, J. L., Owens, J. G., Planty, M., Rand, M. R. and Truman,
#'   J. L. (2012). *Methods for Counting High-Frequency Repeat
#'   Victimizations in the National Crime Victimization Survey*. NCJ
#'   237308. Bureau of Justice Statistics, Washington, DC.
#'
#'   United States, Bureau of Justice Statistics (2023). *National Crime
#'   Victimization Survey, Concatenated File, \[United States\],
#'   1992-2022*. ICPSR 38604, version 1. Inter-university Consortium for
#'   Political and Social Research. \doi{10.3886/ICPSR38604.v1}
#' @seealso [ncvrt()] for victimisation rates; [rptvic()] for repeat
#'   victimisation.
#' @examples
#' hh <- data.frame(IDHH = c("h1", "h2"), YEARQ = 2022.1,
#'                  WGTHHCY = c(1500, 1700))
#' per <- data.frame(IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p2", "p3"),
#'                   YEARQ = 2022.1, WGTPERCY = c(1400, 1600, 1800))
#' inc <- data.frame(
#'   IDHH = c("h1", "h1", "h2"), IDPER = c("p1", "p1", "p3"),
#'   YEARQ = 2022.1, WGTVICCY = c(2800, 2800, 3600),
#'   V4016 = c(1, 12, 1), V4017 = c("(1) 1-5 incidents", "(2) 6 or more",
#'   "(1) 1-5 incidents"), V4018 = c(NA, "(1) Similar", NA),
#'   V4019 = c(NA, "(2) No (is a series)", NA), V4529 = c(17, 20, 56)
#' )
#' ncvjn(inc, per, hh)
#' ncvjn(inc, per, hh, unit = "person")
#' try(ncvjn(inc, unit = "person"))
#' @export
ncvjn <- function(
  inc,
  per = NULL,
  hh = NULL,
  unit = c("incident", "person", "household"),
  cap = 10
) {
  fn <- "ncvjn"
  unit <- .ckmarg("unit", fn)
  cap <- .cknum(cap, "cap", fn, min = 6, whole = TRUE)
  inc <- .ncvinc(inc, cap, fn)
  if (!is.null(per)) {
    per <- .ncvtab(per, "per", c("IDHH", "IDPER", "YEARQ", "WGTPERCY"), fn)
    per[["wper"]] <- .pnlcod(per[["WGTPERCY"]])
  }
  if (!is.null(hh)) {
    hh <- .ncvtab(hh, "hh", c("IDHH", "YEARQ", "WGTHHCY"), fn)
    hh[["whh"]] <- .pnlcod(hh[["WGTHHCY"]])
  }
  if (unit == "incident") {
    a <- .ncvadd(inc, per, c("IDPER", "YEARQ"))
    b <- .ncvadd(a[[1L]], hh, c("IDHH", "YEARQ"))
    return(structure(b[[1L]], unmatched = c(per = a[[2L]], hh = b[[2L]])))
  }
  tab <- if (unit == "person") per else hh
  if (is.null(tab)) {
    .ckstop(fn, "`%s` is needed for unit \"%s\"",
            if (unit == "person") "per" else "hh", unit)
  }
  ks <- if (unit == "person") c("IDPER", "YEARQ") else c("IDHH", "YEARQ")
  s <- .ncvsum(inc, tab, ks)
  tab[["nvic"]] <- s[["n"]]
  tab[["vwt"]] <- s[["w"]]
  um <- c(inc = s[["out"]])
  if (unit == "person") {
    b <- .ncvadd(tab, hh, c("IDHH", "YEARQ"))
    tab <- b[[1L]]
    um <- c(um, hh = b[[2L]])
  }
  tab[["year"]] <- floor(.pnlcod(tab[["YEARQ"]]))
  structure(tab, unmatched = um)
}

#' Victimisation rates from the NCVS, the way BJS computes them
#'
#' The rate of a type of crime per 1,000 persons aged 12 or older
#' (personal crimes) or per 1,000 households (property crimes), by
#' collection year and by a characteristic of the victim, with standard
#' errors that respect the survey's design (Bureau of Justice Statistics
#' 2017).
#'
#' With \eqn{v_l} the series-adjusted victimisation weight of victimisation
#' \eqn{l} (`WGTVICCY` times the series count, see [ncvjn()]) and
#' \eqn{w_i} the weight of person or household interview \eqn{i}
#' (`WGTPERCY` or `WGTHHCY`), the rate of crime \eqn{C} in domain
#' \eqn{D} is
#' \deqn{R_{C,D} = 1000 \frac{\sum_{l \in C, D} v_l}{\sum_{i \in D}
#'   w_i}}{R = 1000 sum(v) / sum(w)}
#' (Shook-Sa, Couzens and Berzofsky 2015, section 3.1.3). For the
#' variance it is written as the weighted mean of
#' \eqn{y_i = \sum_{l \in i, C} v_l / w_i} over the interviews, the
#' victimisations moved onto the person or household record that reported
#' them, and the mean's standard error is computed by Taylor
#' linearisation with the pseudo-stratum `V2117` as stratum and the
#' half-sample code `V2118` as first-stage unit, as the guide sets out:
#' [svymx()] does it, with the year's interviews of positive weight as the
#' sample and the groups of `by` as domains. Each year is estimated on
#' its own, so the year groups the guide adds for pooled years are not
#' needed.
#'
#' The types of crime are those of BJS, from the type-of-crime code
#' `V4529` (BJS, "NCVS type of crime" recodes): `"violent"` (codes 1 to
#' 20), `"rsa"` rape or sexual assault (1-4, 15, 16, 18, 19),
#' `"robbery"` (5-10), `"aggasl"` aggravated assault (11-13), `"smpasl"`
#' simple assault (14, 17, 20), `"vxsa"` violent crime excluding simple
#' assault, `"ptheft"` personal theft (21-23), `"personal"` (1-23);
#' `"property"` (31-33, 40, 41, 54-59), `"burglary"` burglary or
#' trespassing (31-33), `"mvt"` motor vehicle theft (40, 41) and
#' `"theft"` (54-59). Or give the codes themselves, all personal (up to
#' 23) or all property (31 on). Victimisations outside the United States
#' (`V4022` 1) are left out, as in BJS's reports (Thompson and Tapp
#' 2023), unless `abroad = TRUE`.
#'
#' `flag` marks an estimate BJS would call unreliable: a relative
#' standard error above 30 percent, or 10 or fewer victimisations in the
#' numerator counted with their series (Shook-Sa, Couzens and Berzofsky
#' 2015, section 4.3).
#'
#' BJS's published standard errors come from replicate weights (Fay's
#' balanced repeated replication), which the public file does not carry,
#' or from generalised variance functions, whose parameters the guide
#' gives for 1993 to 2012 only; the Taylor standard errors here are the
#' direct method the public file supports (evaluated by Williams et al.
#' 2014), and differ from the published ones in the second digit. Rates
#' are estimates of a survey of victims' reports, not counts of crime
#' (Lohr 2019).
#'
#' Errors: a table that is not a data frame or lacks a column needed;
#' `type` not one of the names nor codes of one kind; `by` not a column
#' of `pop`; `year` not numbers; no interview of positive weight in a
#' year; and those of [svymx()].
#'
#' @param inc The incident file: `IDHH`, `IDPER`, `YEARQ`, `WGTVICCY`,
#'   `V4016` to `V4019`, `V4529` and `V4022`.
#' @param pop The person file (for personal crimes: `IDPER`, `YEARQ`,
#'   `WGTPERCY`, `V2117`, `V2118`) or the household file (for property
#'   crimes: `IDHH`, `YEARQ`, `WGTHHCY`, `V2117`, `V2118`).
#' @param type The type of crime: one of the names above, or `V4529`
#'   codes.
#' @param by `NULL` or the name of a column of `pop` whose values are the
#'   domains (sex, age group, region).
#' @param year `NULL` (every collection year of `pop`) or the years.
#' @param abroad `TRUE` keeps the victimisations outside the United
#'   States.
#' @inheritParams ncvjn
#' @inheritParams svymx
#' @return A data frame with a row per year and domain: `year`, `group`
#'   (with `by`), `rate` per 1,000, `se`, `lo` and `hi` (the symmetric
#'   interval \eqn{rate \pm t \cdot se}, Student's t on the design's
#'   degrees of freedom, not cut at 0: for a rare crime or a small domain
#'   `lo` can be below 0), `cv` (percent), `nvic` (the
#'   victimisations in the numerator, with their series), `n` (the
#'   interviews), `df` and `flag`; attribute `"unmatched"`, the
#'   victimisations of the type with no interview of positive weight to
#'   carry them (left out).
#' @references
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC.
#'
#'   Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky,
#'   M., Smiley-McDonald, H. and Krebs, C. (2014). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. Report prepared for the
#'   Bureau of Justice Statistics, Washington, DC.
#'
#'   Lauritsen, J. L., Owens, J. G., Planty, M., Rand, M. R. and Truman,
#'   J. L. (2012). *Methods for Counting High-Frequency Repeat
#'   Victimizations in the National Crime Victimization Survey*. NCJ
#'   237308. Bureau of Justice Statistics, Washington, DC.
#'
#'   Thompson, A. and Tapp, S. N. (2023). *Criminal Victimization, 2022*.
#'   NCJ 307089. Bureau of Justice Statistics, Washington, DC.
#'
#'   Bureau of Justice Statistics (2017). *National Crime Victimization
#'   Survey, 2016: Technical Documentation*. NCJ 251442. Washington, DC.
#'
#'   Lohr, S. L. (2019). *Measuring Crime: Behind the Statistics*.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780429201189}
#' @seealso [ncvjn()] to join the files; [svymx()] for the variance;
#'   [svypci()] and [svyqual()] for intervals and release rules.
#' @examples
#' set.seed(3)
#' np <- 400
#' pop <- data.frame(
#'   IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
#'   seq_len(np)), YEARQ = rep(c(2021.1, 2022.1), each = np / 2),
#'   WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
#'   V2118 = rep(1:2, each = 10, length.out = np),
#'   V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
#' )
#' v <- sample(np, 60)
#' inc <- data.frame(
#'   IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
#'   WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
#'   V4019 = NA, V4529 = sample(c(1:23, 31:59), 60, TRUE), V4022 = 3
#' )
#' ncvrt(inc, pop, "violent")
#' ncvrt(inc, pop, "violent", by = "V3018", year = 2022)
#' try(ncvrt(inc, pop, "burglary"))
#' @export
ncvrt <- function(
  inc,
  pop,
  type = "violent",
  by = NULL,
  year = NULL,
  abroad = FALSE,
  cap = 10,
  level = 0.95
) {
  fn <- "ncvrt"
  cap <- .cknum(cap, "cap", fn, min = 6, whole = TRUE)
  abroad <- .ckflag(abroad, "abroad", fn)
  tc <- .ncvtype(type, fn)
  if (!is.null(by)) .pnltxt(by, "by", fn)
  inc <- .ncvinc(inc, cap, fn, c("V4529", if (!abroad) "V4022"))
  pers <- tc[["personal"]]
  ks <- if (pers) c("IDPER", "YEARQ") else c("IDHH", "YEARQ")
  wn <- if (pers) "WGTPERCY" else "WGTHHCY"
  pop <- .ncvtab(pop, "pop", c(ks, wn, "V2117", "V2118", by), fn)
  keep <- .pnlcod(inc[["V4529"]]) %in% tc[["codes"]]
  if (!abroad) {
    cod <- .pnlcod(inc[["V4022"]])
    keep <- keep & (is.na(cod) | cod != 1)
  }
  w <- .pnlcod(pop[[wn]])
  yr <- floor(.pnlcod(pop[["YEARQ"]]))
  pos <- !is.na(w) & w > 0
  s <- .ncvsum(inc[keep, , drop = FALSE], pop[pos, , drop = FALSE], ks)
  ys <- if (is.null(year)) {
    sort(unique(yr[pos]))
  } else {
    .cknum(year, "year", fn, scalar = FALSE)
  }
  g <- NULL
  if (!is.null(by)) {
    g <- as.character(.pnlv(pop[[by]]))[pos]
    g[is.na(g)] <- "(missing)"
  }
  r <- lapply(ys, function(t) {
    .ncvyr(s, w[pos], yr[pos], pop[pos, , drop = FALSE], g, t, level, fn)
  })
  r <- do.call(rbind, r)
  row.names(r) <- NULL
  structure(r, unmatched = s[["out"]])
}

# The type-of-crime codes of BJS (bjs.ojp.gov, "NCVS type of crime"
# recodes of V4529), and whether they are personal crimes.
.ncvtoc <- list(
  violent = 1:20,
  rsa = c(1:4, 15L, 16L, 18L, 19L),
  robbery = 5:10,
  aggasl = 11:13,
  smpasl = c(14L, 17L, 20L),
  vxsa = c(1:13, 15L, 16L, 18L, 19L),
  ptheft = 21:23,
  personal = 1:23,
  property = c(31:33, 40L, 41L, 54:59),
  burglary = 31:33,
  mvt = 40:41,
  theft = 54:59
)

# The codes of type (a name or codes) and whether they are personal.
.ncvtype <- function(type, fn) {
  if (is.character(type) && length(type) == 1L && !is.na(type)) {
    i <- pmatch(type, names(.ncvtoc), nomatch = 0L)
    if (i == 0L) {
      .ckstop(fn, "`type` must be one of %s, or type-of-crime codes",
              toString(dQuote(names(.ncvtoc), FALSE)))
    }
    cd <- .ncvtoc[[i]]
  } else {
    cd <- .cknum(type, "type", fn, scalar = FALSE, min = 1, whole = TRUE)
  }
  if (!(all(cd <= 23) || all(cd >= 31))) {
    .ckstop(fn, "`type` mixes personal (1 to 23) and property codes (31 on)")
  }
  list(codes = cd, personal = all(cd <= 23))
}

# A table of the survey with the columns nm, or the refusal.
.ncvtab <- function(d, what, nm, fn) {
  .pnldf(d, fn, what)
  miss <- setdiff(nm, names(d))
  if (length(miss)) {
    .ckstop(fn, "`%s` has no column %s", what, toString(miss))
  }
  d
}

# The incident file with wvic, nser, wser (and winc): the series count
# of the BJS guide, appendix A.
.ncvinc <- function(inc, cap, fn, more = NULL) {
  nm <- c("IDHH", "IDPER", "YEARQ", "WGTVICCY", sprintf("V401%d", 6:9))
  inc <- .ncvtab(inc, "inc", c(nm, more), fn)
  v <- lapply(inc[sprintf("V401%d", 6:9)], .pnlcod)
  one <- v[[2L]] %in% c(1, 8) | v[[3L]] %in% c(2, 8) | v[[4L]] %in% c(1, 8)
  n <- v[[1L]]
  n[n %in% c(997, 998)] <- NA_real_
  n <- pmin(n, cap)
  n[is.na(n)] <- 6
  inc[["wvic"]] <- .pnlcod(inc[["WGTVICCY"]])
  inc[["nser"]] <- ifelse(one, 1, n)
  inc[["wser"]] <- inc[["wvic"]] * inc[["nser"]]
  if (!is.null(inc[["SERIES_IWEIGHT"]])) {
    inc[["winc"]] <- .pnlcod(inc[["SERIES_IWEIGHT"]])
  }
  inc
}

# Text keys of the columns ks of a table (YEARQ as the number it holds).
.ncvkey <- function(d, ks) {
  v <- lapply(ks, function(k) {
    x <- .pnlv(d[[k]])
    if (k == "YEARQ") as.character(.pnlcod(x)) else as.character(x)
  })
  do.call(.clkey, v)
}

# d with the columns of tab it lacks, matched on ks; and the rows of d
# without a match (NA without tab).
.ncvadd <- function(d, tab, ks) {
  if (is.null(tab)) {
    return(list(d, NA_integer_))
  }
  i <- match(.ncvkey(d, ks), .ncvkey(tab, ks))
  for (nm in setdiff(names(tab), names(d))) {
    d[[nm]] <- .pnlv(tab[[nm]])[i]
  }
  list(d, sum(is.na(i)))
}

# Per record of tab (keys ks): the series counts n and series-adjusted
# weights w of its incidents, summed in the incidents' order; and out,
# the incidents of no record.
.ncvsum <- function(inc, tab, ks) {
  i <- match(.ncvkey(inc, ks), .ncvkey(tab, ks))
  ok <- !is.na(i)
  n <- numeric(nrow(tab))
  w <- numeric(nrow(tab))
  for (j in which(ok)) {
    n[[i[[j]]]] <- n[[i[[j]]]] + inc[["nser"]][[j]]
    w[[i[[j]]]] <- w[[i[[j]]]] + inc[["wser"]][[j]]
  }
  list(n = n, w = w, out = sum(!ok))
}

# The rates of one year t by svymx(): the interviews of the year with
# their weights w, design and groups g.
.ncvyr <- function(s, w, yr, pop, g, t, level, fn) {
  u <- yr == t
  if (!any(u, na.rm = TRUE)) {
    .ckstop(fn, "no interview of positive weight in %s", format(t))
  }
  u <- u & !is.na(u)
  y <- s[["w"]][u] / w[u]
  st <- as.character(.pnlv(pop[["V2117"]]))[u]
  ps <- as.character(.pnlv(pop[["V2118"]]))[u]
  r <- .clas(fn, svymx(y, w[u], st, ps, stat = "mean", by = g[u],
                       level = level))
  e <- r[["est"]]
  nv <- if (is.null(g)) {
    sum(s[["n"]][u])
  } else {
    vapply(e[["dom"]], function(k) sum(s[["n"]][u][g[u] == k]), 0)
  }
  out <- data.frame(year = t)
  if (!is.null(g)) out <- data.frame(year = t, group = e[["dom"]])
  out[c("rate", "se", "lo", "hi")] <- 1000 * e[c("est", "se", "lo", "hi")]
  out[["cv"]] <- e[["cv"]]
  out[["nvic"]] <- unname(nv)
  out[["n"]] <- e[["n"]]
  out[["df"]] <- e[["df"]]
  out[["flag"]] <- e[["cv"]] > 30 | out[["nvic"]] <= 10
  out
}
