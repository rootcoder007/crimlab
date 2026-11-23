# The National Crime Victimization Survey: its files joined on the
# official keys; victimisation rates, totals and percentages the way the
# Bureau of Justice Statistics computes them, with Taylor or replication
# standard errors, pooled years and tests of differences; generalised
# variance functions; and the plots of its reports. ncvrt(), ncvpc(),
# ncvdf() and ncvgvf() are computed the same in C++ (cli/jpnl.inc);
# ncvjn() and ncvplt() are R only.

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

#' Victimisation rates and totals from the NCVS, the way BJS computes them
#'
#' The rate of a type of crime per 1,000 persons aged 12 or older
#' (personal crimes) or per 1,000 households (property crimes), or the
#' number of victimisations, by collection year (or pooled years) and by a
#' characteristic of the victim, with standard errors that respect the
#' survey's design, intervals and the reliability flag of the Bureau of
#' Justice Statistics (BJS).
#'
#' With \eqn{v_l} the series-adjusted victimisation weight of victimisation
#' \eqn{l} (`WGTVICCY` times the series count, see [ncvjn()]) and
#' \eqn{w_i} the weight of person or household interview \eqn{i}
#' (`WGTPERCY` or `WGTHHCY`), the total and the rate of crime \eqn{C} in
#' domain \eqn{D} are
#' \deqn{\hat t_{C,D} = \sum_{l \in C, D} v_l, \qquad R_{C,D} = 1000
#'   \frac{\sum_{l \in C, D} v_l}{\sum_{i \in D} w_i}}{t = sum(v), R =
#'   1000 sum(v) / sum(w)}
#' (Shook-Sa, Couzens and Berzofsky 2015, sections 3.1.1 and 3.1.3). The
#' victimisations are first moved onto the interview that reported them,
#' the four steps of the guide's section 2.2: those of the type (and in
#' the United States) are picked, summed per interview with their series
#' counts, the sums merged onto the person or household file (0 for an
#' interview without any), and divided by the interview's weight, the
#' victimisation adjustment factor of its section 2.2.4 times the count.
#' With \eqn{y_i = \sum_{l \in i, C} v_l}{y_i = sum of the v of
#' interview i}, \eqn{x_i = w_i} and \eqn{X = \sum_{i \in D} w_i}{X = sum
#' of the w of D}, the linearised values of the rate are \eqn{z_i = (y_i -
#' R x_i) / X}{z_i = (y_i - R x_i) / X} inside the domain and 0 outside it,
#' those of the total \eqn{z_i = y_i}; with \eqn{Z_{hj}}{Z_hj} the sum of
#' the \eqn{z_i} of first-stage unit \eqn{j} of stratum \eqn{h} and
#' \eqn{\bar Z_h}{Zbar_h} their mean over its \eqn{n_h} units, the Taylor
#' variance is
#' \deqn{V_{TSL} = \sum_h \frac{n_h}{n_h - 1} \sum_{j = 1}^{n_h} (Z_{hj} -
#'   \bar Z_h)^2}{V = sum_h n_h / (n_h - 1) sum_j (Z_hj - Zbar_h)^2}
#' (Williams et al. 2015, section 2.2.2), the pseudo-stratum `V2117` as
#' stratum and the half-sample `V2118` as first-stage unit: [svymx()]
#' computes it, with the interviews of positive weight as the sample and
#' the groups of `by` as domains, so that no first-stage unit is dropped
#' (the guide's section 3). The incident file carries no record of a
#' first-stage unit where nobody was victimised, which is why the guide
#' adds dummy records for totals (its section 2.1); here the person or
#' household file supplies every unit. The rate multiplies the estimate
#' and its standard error by 1,000.
#'
#' Pooled years (`pool`, each element the years of one estimate) are
#' estimated together: the total over the years, and the rate of all their
#' victimisations over all their interviews (an average annual rate). The
#' same first-stage units are used for every year of a Year Group, so the
#' years of a group are correlated and those of different groups are
#' independent: the strata are then the pairs (Year Group, `V2117`),
#' written `group:V2117`, with `V2118` within them (Williams et al. 2015,
#' exhibits 2.2A and 2.2.2A; Shook-Sa, Couzens and Berzofsky 2015,
#' section 2.1). `ygrp` gives the first year of each Year Group and, last,
#' the year after the last one: its default `c(1993, 1997, 2006, 2016)` is
#' the three groups of the sources, 1993 to 1996 (Williams et al.; the
#' guide's design variables start in 1994), 1997 to 2005 and 2006 to 2015
#' (the guide, section 2.1, which places 2013 to 2015 in the third group).
#' The sources give no group for the years from 2016 on, when a new sample
#' of first-stage units was phased in: a pooled estimate with such a year
#' is refused unless `ygrp` is given with boundaries the user takes from
#' the survey's documentation. A single year needs no Year Group.
#'
#' `var = "brr"` gives the standard error by balanced repeated replication
#' (Williams et al. 2015, section 2.2.3): each half-sample takes one of the
#' two first-stage units of every stratum, the weights of that unit are
#' multiplied by \eqn{2 - k} and those of the other by \eqn{k}, the
#' estimate is computed again on each of the \eqn{G} half-samples, and
#' \deqn{V_{BRR} = \frac{1}{G (1 - k)^2} \sum_{g = 1}^{G} (\hat\theta_g -
#'   \hat\theta)^2.}{V = sum_g (theta_g - theta)^2 / (G (1 - k)^2).}
#' With \eqn{k = 0} (`fay = 0`, the default) the weights are doubled and
#' set to zero and \eqn{V_{BRR}} is the formula of Williams et al.; a
#' \eqn{k} between 0 and 1 is Fay's method, which BJS uses (Tapp and Coen
#' 2025, Methodology; Wolter 2007, chapter 3). The sources name Fay's
#' method but no coefficient, so the default is the construction they
#' write out. The half-samples are in full orthogonal balance: with the
#' \eqn{H} strata in the order they first appear and \eqn{G} the smallest
#' power of 2 above \eqn{H}, half-sample \eqn{g} takes the first unit of
#' stratum \eqn{h} (in the order the units first appear) when
#' \eqn{(-1)^{b(g - 1, h)} = 1}{(-1)^b(g - 1, h) = 1}, \eqn{b(g - 1, h)}
#' the number of bits that \eqn{g - 1} and \eqn{h} share, the entry of
#' row \eqn{g} and column \eqn{h + 1} of Sylvester's Hadamard matrix of
#' order \eqn{G} (Wolter 2007, chapter 3). The half-samples come from
#' `V2117` and `V2118` (or the strata of the Year Groups), as Williams et
#' al. built them, so no replicate weights are needed; every stratum must
#' have exactly two first-stage units. For a total, BRR and Taylor give
#' the same variance.
#'
#' `flag` marks an estimate BJS would call unreliable: a percent relative
#' standard error `cv` above `cvmax`, or 10 or fewer victimisations in the
#' estimate (`nvic`), counted with their series as the guide prescribes
#' (Shook-Sa, Couzens and Berzofsky 2015, section 4). The default `cvmax
#' = 30` is the rule Williams et al. (2015, section 3.3) and the guide
#' (sections 4.1 and 4.3) recommend; `cvmax = 50` gives the rule printed in
#' BJS's bulletins ("Estimate is based on 10 or fewer sample cases, or
#' coefficient of variation is greater than 50%", Tapp and Coen 2025).
#' The guide also recommends that an estimate that rounds to 0 at the
#' digits shown not be displayed (BJS prints a dash, section 4): the
#' result is a plain data frame, so that rule is left to the table that
#' shows it.
#'
#' The interval: with \eqn{q} the quantile of Student's t at `level` on
#' the design's degrees of freedom `df` (first-stage units less strata;
#' BJS and Williams et al. use the normal 1.96),
#' `ci = "log"` (the default) is the log-transform interval Williams et
#' al. (2015, section 4) recommend for rates and totals,
#' \deqn{\hat\theta \exp(-q\, s / \hat\theta), \qquad \hat\theta \exp(q\, s
#'   / \hat\theta),}{theta exp(-q s / theta), theta exp(q s / theta),}
#' \eqn{s} the standard error: never below 0, and a point at 0 for an
#' estimate of 0. `ci = "wald"` is \eqn{\hat\theta \pm q s}{theta +/- q
#' s}, which for a rare crime or a small domain can go below 0.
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
#' The Taylor standard errors from the public file are the direct method
#' Williams et al. (2015) evaluated and recommend; BJS's bulletins give
#' standard errors from replicate weights or from generalised variance
#' functions ([ncvgvf()]), which differ from these in the second digit.
#' Rates are estimates of a survey of victims' reports, not counts of
#' crime (Lohr 2019).
#'
#' Errors: a table that is not a data frame or lacks a column needed;
#' `type` not one of the names nor codes of one kind; `by` not a column
#' of `pop`; `year` not numbers; `year` and `pool` both given; no
#' interview of positive weight in a year or pool; a pooled year outside
#' the Year Groups of `ygrp`, or `ygrp` not increasing whole numbers;
#' `fay` outside 0 (included) to 1 (excluded); `cvmax` not positive; with
#' `var = "brr"`, a stratum without exactly two first-stage units; and
#' those of [svymx()] (a stratum with one first-stage unit among them).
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
#' @param year `NULL` (every collection year of `pop`) or the years, each
#'   estimated on its own.
#' @param abroad `TRUE` keeps the victimisations outside the United
#'   States.
#' @param est `"rate"` (the default) or `"total"`, the number of
#'   victimisations.
#' @param pool `NULL`, or the years to pool: a vector of years (one
#'   estimate) or a list of them (one estimate each, named by the list's
#'   names or else by their years, `"2009-2011"`).
#' @param var `"tsl"` (Taylor linearisation, the default) or `"brr"`
#'   (balanced repeated replication).
#' @param fay Fay's coefficient \eqn{k} for `var = "brr"`: from 0
#'   (included, the default) to 1 (excluded).
#' @param cvmax The largest percent relative standard error of an estimate
#'   not flagged: 30 by default.
#' @param ci `"log"` (the default) or `"wald"`.
#' @param ygrp The first year of each Year Group and the year after the
#'   last: increasing whole numbers.
#' @inheritParams ncvjn
#' @inheritParams svymx
#' @return A data frame with a row per year (or pool) and domain: `year`
#'   (or `pool`, the label of the years), `group` (with `by`), `rate` per
#'   1,000 (or `total`), `se`, `lo` and `hi`, `cv` (percent), `nvic` (the
#'   victimisations in the estimate, with their series), `n` (the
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
#'   M., Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. NCJ 249242. Bureau of
#'   Justice Statistics, Washington, DC.
#'
#'   Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*.
#'   NCJ 310547. Bureau of Justice Statistics, Washington, DC.
#'
#'   Wolter, K. M. (2007). *Introduction to Variance Estimation*, 2nd ed.
#'   Springer. \doi{10.1007/978-0-387-35099-8}
#'
#'   Lauritsen, J. L., Owens, J. G., Planty, M., Rand, M. R. and Truman,
#'   J. L. (2012). *Methods for Counting High-Frequency Repeat
#'   Victimizations in the National Crime Victimization Survey*. NCJ
#'   237308. Bureau of Justice Statistics, Washington, DC.
#'
#'   Thompson, A. and Tapp, S. N. (2023). *Criminal Victimization, 2022*.
#'   NCJ 307089. Bureau of Justice Statistics, Washington, DC.
#'
#'   Lohr, S. L. (2019). *Measuring Crime: Behind the Statistics*.
#'   Chapman and Hall/CRC, Boca Raton. \doi{10.1201/9780429201189}
#' @seealso [ncvjn()] to join the files; [ncvpc()] for percentages,
#'   [ncvdf()] for the test of a difference, [ncvgvf()] for generalised
#'   variance functions and [ncvplt()] to draw the results; [svymx()] for
#'   the variance.
#' @examples
#' set.seed(3)
#' np <- 400
#' pop <- data.frame(
#'   IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
#'   seq_len(np)), YEARQ = rep(c(2009.1, 2010.1), each = np / 2),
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
#' # the rate per 1,000 with the log interval, which stays above 0
#' ncvrt(inc, pop, "violent")
#' ncvrt(inc, pop, "violent", by = "V3018", year = 2010)
#' # the two years pooled, the number of victimisations by replication
#' ncvrt(inc, pop, "violent", est = "total", pool = 2009:2010, var = "brr")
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
  level = 0.95,
  est = c("rate", "total"),
  pool = NULL,
  var = c("tsl", "brr"),
  fay = 0,
  cvmax = 30,
  ci = c("log", "wald"),
  ygrp = c(1993, 1997, 2006, 2016)
) {
  fn <- "ncvrt"
  o <- .ncvopt(fn, level, fay, cvmax, ygrp)
  o$kind <- .ckmarg("est", fn)
  o$var <- .ckmarg("var", fn)
  o$ci <- .ckmarg("ci", fn)
  d <- .ncvdat(inc, pop, type, by, abroad, cap, fn)
  us <- .ncvset(d, year, pool, fn)
  r <- do.call(rbind, lapply(us, function(u) .ncvone(d, u, o, fn)))
  row.names(r) <- NULL
  structure(r, unmatched = d$out)
}

#' Percentages of NCVS victimisations with a characteristic
#'
#' The percentage of the victimisations of a type of crime that have a
#' characteristic (reported to the police, committed with a weapon), by
#' collection year (or pooled years) and by a characteristic of the
#' victim, with its Taylor or replication standard error, the logit
#' interval and the reliability flag of the Bureau of Justice Statistics.
#'
#' With \eqn{v_l} the series-adjusted victimisation weight of victimisation
#' \eqn{l} (see [ncvjn()]), \eqn{D} the victimisations of the type in the
#' domain and \eqn{A} those of them whose column `chr` holds one of the
#' codes `val`, the percentage is
#' \deqn{P = 100 \hat p, \qquad \hat p = \frac{\sum_{l \in A, D}
#'   v_l}{\sum_{l \in D} v_l}}{P = 100 p, p = sum_A,D v / sum_D v}
#' (Shook-Sa, Couzens and Berzofsky 2015, section 3.1.2). A victimisation
#' whose `chr` is missing or another code counts in the denominator only.
#' As for [ncvrt()], the victimisations are summed onto the interview that
#' reported them, \eqn{y_i} those with the characteristic and \eqn{x_i}
#' all of the type, so that the person or household file gives every
#' first-stage unit (the guide's dummy records, its section 2.1); the
#' linearised values of the ratio are \eqn{z_i = (y_i - \hat p x_i) /
#' \sum_D x_i}{z_i = (y_i - p x_i) / sum_D x} in the domain and 0 outside
#' it, and their Taylor variance is that of [ncvrt()] (Williams et al.
#' 2015, section 2.2.2), here by [svymx()]. `var = "brr"`, `pool` and the
#' Year Groups `ygrp` are those of [ncvrt()]. With `fay = 0` a
#' half-sample that keeps none of a small domain's victimisations has no
#' percentage, and the standard error is then `NaN`: Fay's coefficient
#' above 0 keeps every unit in every half-sample, the reason BJS uses it
#' for rare outcomes (Tapp and Coen 2025, Methodology).
#'
#' The interval is the logit-transform interval of Williams et al. (2015,
#' section 4.1): with \eqn{s} the standard error of \eqn{\hat p}, \eqn{z =
#' \log(\hat p / (1 - \hat p))}{z = log(p / (1 - p))}, \eqn{s_z = s /
#' (\hat p (1 - \hat p))}{s_z = s / (p (1 - p))} and \eqn{q} Student's t
#' at `level` on the design's degrees of freedom (Williams et al. use
#' 1.96), the limits are
#' \deqn{\frac{100}{1 + e^{-(z - q s_z)}}, \qquad \frac{100}{1 + e^{-(z +
#'   q s_z)}},}{100 / (1 + exp(-(z - q s_z))), 100 / (1 + exp(-(z + q
#'   s_z))),}
#' their \eqn{100 e^{z}/(1 + e^{z})}{100 exp(z) / (1 + exp(z))} written so
#' that it does not overflow; they stay within 0 and 100, and a
#' percentage of exactly 0 or 100 gives the point 0 or 100.
#'
#' `rse` is the percent relative standard error of \eqn{\log P}{log P}
#' when \eqn{P \le 50}{P <= 50} and of \eqn{\log(100 - P)}{log(100 - P)}
#' when \eqn{P > 50}, with \eqn{S} the standard error of \eqn{P}:
#' \deqn{100 \frac{S}{P\, |\log(P / 100)|}, \qquad 100 \frac{S}{(100 -
#'   P)\, |\log(1 - P / 100)|}}{100 S / (P |log(P / 100)|), 100 S / ((100
#'   - P) |log(1 - P / 100)|)}
#' (Williams et al. 2015, section 3.4). `flag` marks an estimate with
#' `rse` above `cvmax` or not defined (a percentage of 0 or 100), or with
#' 10 or fewer victimisations in the denominator counted with their
#' series (`nvic`): the rule of Williams et al. (2015, section 3.4 and
#' exhibit 5) and the guide (section 4.2) with `cvmax = 30`. `cv` is the
#' plain percent relative standard error of \eqn{P}, which these sources
#' set aside for percentages because it grows without bound near 0. A
#' domain without a victimisation of the type has no percentage: its row
#' holds `NaN` and is flagged.
#'
#' Errors: those of [ncvrt()]; `chr` not one piece of text or not a column
#' of `inc`; `val` not numbers.
#'
#' @param chr The name of the column of `inc` that holds the
#'   characteristic (`"V4399"`, reported to the police, say).
#' @param val The codes of `chr` that have the characteristic: numbers (a
#'   labelled value `"(1) Yes"` is read as its code).
#' @inheritParams ncvrt
#' @return A data frame with a row per year (or pool) and domain: `year`
#'   (or `pool`), `group` (with `by`), `pc` (percent), `se`, `lo`, `hi`,
#'   `cv`, `rse`, `nvic` (the victimisations of the denominator, with
#'   their series), `df` and `flag`; attribute `"unmatched"` as for
#'   [ncvrt()].
#' @references
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC.
#'
#'   Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky,
#'   M., Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. NCJ 249242. Bureau of
#'   Justice Statistics, Washington, DC.
#'
#'   Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*.
#'   NCJ 310547. Bureau of Justice Statistics, Washington, DC.
#' @seealso [ncvrt()] for rates and totals, [ncvgvf()] for percentages
#'   from published variance functions, [ncvplt()] to draw them.
#' @examples
#' set.seed(3)
#' np <- 400
#' pop <- data.frame(
#'   IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
#'   seq_len(np)), YEARQ = 2010.1, WGTPERCY = runif(np, 800, 1600),
#'   V2117 = rep(1:10, length.out = np),
#'   V2118 = rep(1:2, each = 10, length.out = np),
#'   V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
#' )
#' v <- sample(np, 80)
#' inc <- data.frame(
#'   IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = 2010.1,
#'   WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
#'   V4019 = NA, V4529 = sample(1:20, 80, TRUE), V4022 = 3,
#'   V4399 = sample(c("(1) Yes", "(2) No"), 80, TRUE)
#' )
#' # the percentage of violent victimisations reported to the police
#' ncvpc(inc, pop, "V4399", 1)
#' ncvpc(inc, pop, "V4399", 1, by = "V3018")
#' @export
ncvpc <- function(
  inc,
  pop,
  chr,
  val = 1,
  type = "violent",
  by = NULL,
  year = NULL,
  abroad = FALSE,
  cap = 10,
  level = 0.95,
  pool = NULL,
  var = c("tsl", "brr"),
  fay = 0,
  cvmax = 30,
  ygrp = c(1993, 1997, 2006, 2016)
) {
  fn <- "ncvpc"
  o <- .ncvopt(fn, level, fay, cvmax, ygrp)
  o$kind <- "pc"
  o$var <- .ckmarg("var", fn)
  .pnltxt(chr, "chr", fn)
  val <- .cknum(val, "val", fn, scalar = FALSE)
  d <- .ncvdat(inc, pop, type, by, abroad, cap, fn, chr, val)
  us <- .ncvset(d, year, pool, fn)
  r <- do.call(rbind, lapply(us, function(u) .ncvone(d, u, o, fn)))
  row.names(r) <- NULL
  structure(r, unmatched = d$out)
}

#' Test of the difference between two NCVS estimates
#'
#' Whether two victimisation rates or totals of the National Crime
#' Victimization Survey differ: two years, two poolings of years, or two
#' groups of victims in the same years, with the covariance of the two
#' estimates taken from the design.
#'
#' The hypothesis is \eqn{H_0: \theta_a = \theta_b}{H0: theta_a =
#' theta_b} against \eqn{\theta_a \neq \theta_b}{theta_a != theta_b},
#' tested by
#' \deqn{z = \frac{|\hat\theta_a - \hat\theta_b|}{\sqrt{\widehat
#'   V(\hat\theta_a - \hat\theta_b)}}}{z = |theta_a - theta_b| / sqrt(V(theta_a
#'   - theta_b))}
#' against the standard normal, \eqn{p = 2 \Phi(-z)}{p = 2 pnorm(-z)}
#' (Williams et al. 2015, sections 2.5 and 2.6). The variance of the
#' difference is estimated directly: the two estimates are domains of one
#' Taylor linearisation over the interviews of the years of `a` and `b`
#' (see [ncvrt()]), each interview's linearised value that of \eqn{a} less
#' that of \eqn{b}, so that \eqn{\widehat V(\hat\theta_a - \hat\theta_b) =
#' \widehat V(\hat\theta_a) + \widehat V(\hat\theta_b) - 2 \widehat
#' C(\hat\theta_a, \hat\theta_b)}{V(a - b) = V(a) + V(b) - 2 C(a, b)} with
#' the covariance the shared first-stage units carry. The strata are those
#' of the Year Groups of `ygrp`, as for pooled years in [ncvrt()]: years
#' of one group share their first-stage units and are correlated (2004
#' and 2005), years of different groups are independent (2001 and 2011);
#' 2005 and 2006, across the phase-in of a new sample, are in different
#' groups, the approximation the sources make (Williams et al. 2015,
#' section 2.2). Two groups in the same single year need no Year Group.
#' BJS notes that its estimates for 2006 should not be compared to other
#' years (Tapp and Coen 2025, figure 1); the test does not refuse them.
#'
#' Without `by` the two estimates are those of the years `a` and `b`; with
#' `by` and no `grp`, one row per group compares the group in `a` with
#' itself in `b`; with `grp` of two groups, `grp[1]` in `a` is compared
#' with `grp[2]` in `b`, which may be the same years (two groups of one
#' year, as in the guide to generalised variance functions, section 3.1).
#'
#' Errors: those of [ncvrt()]; `a` or `b` not whole numbers; `grp` without
#' `by`, or not one or two labels; `a` and `b` sharing a year for the same
#' group (an estimate compared with itself); an estimate without an
#' interview of positive weight.
#'
#' @param a,b The years of the two estimates: one year each, or the years
#'   pooled for each.
#' @param grp `NULL`, or with `by` the group compared (one label) or the
#'   groups of `a` and of `b` (two labels).
#' @inheritParams ncvrt
#' @return A data frame with a row per comparison: `a` and `b` (the labels
#'   of the years), `ga` and `gb` (the groups, with `by`), `ea` and `eb`
#'   (the rates per 1,000 or totals), `sea` and `seb` (their standard
#'   errors), `diff` (\eqn{\hat\theta_a - \hat\theta_b}{theta_a -
#'   theta_b}), `se` (its standard error), `z` and `p`.
#' @references
#'   Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky,
#'   M., Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. NCJ 249242. Bureau of
#'   Justice Statistics, Washington, DC.
#'
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC.
#'
#'   Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*.
#'   NCJ 310547. Bureau of Justice Statistics, Washington, DC.
#' @seealso [ncvrt()] for the estimates, [ncvgvf()] for the test from
#'   published variance functions, [ncvplt()] to compare p-values.
#' @examples
#' set.seed(3)
#' np <- 600
#' pop <- data.frame(
#'   IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
#'   seq_len(np)), YEARQ = rep(c(2004.1, 2005.1, 2011.1), each = np / 3),
#'   WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
#'   V2118 = rep(1:2, each = 10, length.out = np),
#'   V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
#' )
#' v <- sample(np, 90)
#' inc <- data.frame(
#'   IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
#'   WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
#'   V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
#' )
#' # 2004 and 2005 share their first-stage units; 2011 is independent
#' ncvdf(inc, pop, 2004, 2005)
#' ncvdf(inc, pop, c(2004, 2005), 2011, est = "total")
#' ncvdf(inc, pop, 2011, 2011, by = "V3018",
#'       grp = c("(1) Male", "(2) Female"))
#' @export
ncvdf <- function(
  inc,
  pop,
  a,
  b,
  type = "violent",
  by = NULL,
  grp = NULL,
  est = c("rate", "total"),
  abroad = FALSE,
  cap = 10,
  ygrp = c(1993, 1997, 2006, 2016)
) {
  fn <- "ncvdf"
  kind <- .ckmarg("est", fn)
  ygrp <- .ncvyg(ygrp, fn)
  a <- sort(unique(.cknum(a, "a", fn, scalar = FALSE, whole = TRUE)))
  b <- sort(unique(.cknum(b, "b", fn, scalar = FALSE, whole = TRUE)))
  if (!is.null(grp) && is.null(by)) .ckstop(fn, "`grp` needs `by`")
  if (!is.null(grp) && (!is.atomic(grp) || !length(grp) ||
                          length(grp) > 2L || anyNA(grp))) {
    .ckstop(fn, "`grp` must be one or two groups")
  }
  d <- .ncvdat(inc, pop, type, by, abroad, cap, fn)
  ys <- sort(union(a, b))
  s <- d$yr %in% ys
  if (!any(s)) {
    .ckstop(fn, "no interview of positive weight in %s", .ncvlab(ys))
  }
  st <- .ncvst(d, s, ys, ygrp, fn)
  prs <- .ncvprs(d$g[s], grp, by)
  same <- vapply(prs, function(p) identical(p[[1L]], p[[2L]]), NA)
  if (length(intersect(a, b)) && any(same)) {
    .ckstop(fn, "`a` and `b` share years of the same group")
  }
  r <- lapply(prs, function(p) .ncvdf1(d, s, st, a, b, p, kind, fn))
  r <- do.call(rbind, r)
  row.names(r) <- NULL
  r
}

#' NCVS standard errors from generalised variance functions
#'
#' The standard error, interval and relative standard error of a published
#' victimisation total, percentage or rate of the National Crime
#' Victimization Survey from the parameters of its generalised variance
#' functions (GVFs), single-year or pooled, and the GVF test of the
#' difference between two estimates. It works on summary numbers: no
#' microdata.
#'
#' The variance of a total \eqn{\hat t}{t}, a percentage \eqn{\hat p}{p}
#' of a domain of \eqn{\hat N}{N} victimisations, and a rate \eqn{\hat
#' r}{r} per \eqn{n_p} (1,000 for BJS's rates) of a domain of \eqn{\hat
#' N}{N} persons or households are
#' \deqn{V_t = a \hat t^2 + b \hat t + c\, \hat t \sqrt{\hat t},}{V_t = a t^2
#'   + b t + c t sqrt(t),}
#' \deqn{V_p = b \frac{\hat p (100 - \hat p)}{\hat N} + c \frac{\hat p
#'   (\sqrt{100 \hat p} - \hat p)}{\sqrt{\hat N}},}{V_p = b p (100 - p) /
#'   N + c p (sqrt(100 p) - p) / sqrt(N),}
#' \deqn{V_r = b \frac{\hat r (n_p - \hat r)}{\hat N} + c \frac{\hat r
#'   (\sqrt{n_p \hat r} - \hat r)}{\sqrt{\hat N}}}{V_r = b r (n_p - r) / N
#'   + c r (sqrt(n_p r) - r) / sqrt(N)}
#' (Couzens et al., sections 3.1.1 to 3.1.3; the second terms as the
#' guide's worked examples 5 to 12 compute them), with \eqn{a}, \eqn{b}
#' and \eqn{c} the Census Bureau's parameters of the year, the type of
#' crime (personal or property) and the kind of estimate (overall or
#' domain). The standard error is \eqn{\sqrt{V}}{sqrt(V)}: `NaN` when
#' \eqn{V} is negative, which a negative \eqn{a} gives a very large total.
#' `cv` is its percent relative standard error, \eqn{100 \sqrt{V} /
#' \hat\theta}{100 sqrt(V) / theta}.
#'
#' For an estimate pooled over \eqn{n_Y} years the parameters are those
#' of the years combined with \eqn{\hat\rho}{rho}, the correlation of the
#' two most recent years of the set (`rhoy`):
#' \deqn{a_p = \bar a \frac{n_Y + \hat\rho (3 n_Y - 4)}{n_Y^2}, \quad b_p
#'   = \bar b \frac{n_Y + \hat\rho (3 n_Y - 4)}{n_Y}, \quad c_p = \bar c
#'   \frac{n_Y + \hat\rho (3 n_Y - 4)}{n_Y^{3/2}},}{a_p = mean(a) (n_Y +
#'   rho (3 n_Y - 4)) / n_Y^2, b_p = mean(b) (n_Y + rho (3 n_Y - 4)) /
#'   n_Y, c_p = mean(c) (n_Y + rho (3 n_Y - 4)) / n_Y^1.5,}
#' \eqn{\bar a}{mean(a)} the mean of the years' \eqn{a} (Couzens et al.,
#' section 3.2.1). Give a list for `a`, `b` or `c` to pool: one vector of
#' the years' values per estimate; a single number is the same in every
#' year. A single year (\eqn{n_Y = 1}) takes its parameters as they are.
#' A pooled total is the total over the years (an annual average is it
#' and its standard error divided by \eqn{n_Y}).
#'
#' The interval: with \eqn{q} the normal quantile at `level` (1.96 at
#' 95%), `ci = "wald"` is \eqn{\hat\theta \pm q \sqrt{V}}{theta +/- q
#' sqrt(V)}, the interval of BJS's bulletins (Tapp and Coen 2025,
#' Methodology), and `ci = "log"` (the default) the range-preserving one
#' that Williams et al. (2015, section 4.1) recommend: the log-transform
#' interval of [ncvrt()] for totals and rates, the logit interval of
#' [ncvpc()] for percentages.
#'
#' `test = TRUE` compares the two estimates of `x`:
#' \deqn{z = \frac{|\hat\theta_1 - \hat\theta_2|}{\sqrt{V_1 + V_2 - 2
#'   \hat\rho \sqrt{V_1 V_2}}},}{z = |theta_1 - theta_2| / sqrt(V_1 + V_2 -
#'   2 rho sqrt(V_1 V_2)),}
#' with \eqn{\hat\rho}{rho} (`rho`) the crime-specific correlation of two
#' consecutive years, and \eqn{p = 2 \Phi(-z)}{p = 2 pnorm(-z)} from the
#' normal. The guide sets \eqn{\hat\rho = 0}{rho = 0} for two domains of
#' one year, two pooled estimates, two years that are not consecutive and
#' two types of crime (Couzens et al., section 3.1.1).
#'
#' The parameters (and the correlations) are published by year: the
#' direct-variance guide prints those of 1993 to 2012 (Shook-Sa, Couzens
#' and Berzofsky 2015, appendix B.4), and later ones come with the
#' documentation of each year's public file. None is bundled: give the
#' ones of the estimate.
#'
#' Errors: `b` or `c` not given; `x` not numbers of 0 or more, a
#' percentage above 100 or a rate above `np`; `n` missing for a
#' percentage or a rate, or not positive; `a`, `b` or `c` not one value
#' (or one vector of years) per estimate, or the vectors of an estimate
#' of different lengths; `rhoy` or `rho` outside -1 to 1; `level` not
#' strictly between 0 and 1; `test = TRUE` without exactly two
#' estimates.
#'
#' @param x The estimates: totals, percentages (0 to 100) or rates per
#'   `np`.
#' @param n For percentages and rates, \eqn{\hat N}{N}: the victimisations
#'   of the domain (percentages) or its persons or households (rates); one
#'   per estimate (or one for all).
#' @param a,b,c The GVF parameters: a number per estimate (or one for
#'   all), or a list of the years' values of each pooled estimate. `a` is
#'   used for totals only.
#' @param est `"total"` (the default), `"pc"` or `"rate"`.
#' @param np The base of a rate: 1,000 by default.
#' @param rhoy The correlation of the two most recent years of each pooled
#'   estimate: one per estimate (or one for all).
#' @param test `TRUE` to test the difference between the two estimates.
#' @param rho The correlation \eqn{\hat\rho}{rho} of the test.
#' @param level The confidence level of the interval.
#' @param ci `"log"` (the default) or `"wald"`.
#' @return With `test = FALSE`, a data frame with a row per estimate:
#'   `est`, `a`, `b` and `c` (the parameters used, pooled for a pooled
#'   estimate), `se`, `lo`, `hi` and `cv`. With `test = TRUE`, one row:
#'   `ea`, `sea`, `eb`, `seb`, `diff` (the first less the second), `se`
#'   (its standard error), `z` and `p`.
#' @references
#'   Couzens, G. L., Shook-Sa, B., Lee, P. and Berzofsky, M. *Users' Guide
#'   to the National Crime Victimization Survey (NCVS) Generalized
#'   Variance Functions*. RTI International, for the Bureau of Justice
#'   Statistics, Washington, DC.
#'
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC.
#'
#'   Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky,
#'   M., Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. NCJ 249242. Bureau of
#'   Justice Statistics, Washington, DC.
#'
#'   Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*.
#'   NCJ 310547. Bureau of Justice Statistics, Washington, DC.
#' @seealso [ncvrt()], [ncvpc()] and [ncvdf()] for the estimates and tests
#'   from the microdata; [ncvplt()] to compare the two.
#' @examples
#' # violent victimisations in 2012, the overall personal-crime parameters
#' ncvgvf(6842593, a = -0.00025343, b = 6439, c = 3.704)
#' # 2011 against 2012, two consecutive years: rho = 0.11
#' ncvgvf(c(5812523, 6842593), a = c(-0.00060211, -0.00025343),
#'        b = c(2439, 6439), c = c(9.511, 3.704), test = TRUE, rho = 0.11)
#' # household burglaries of 2010 to 2012, pooled
#' ncvgvf(10554559, a = list(c(-0.00020353, -0.00028723, -0.00020722)),
#'        b = list(c(2450, 4182, 2345)), c = list(c(2.035, 2.809, 2.116)),
#'        rhoy = 0.14)
#' # the rate of simple assault in 2012 per 1,000 persons
#' ncvgvf(18.2, 261996322, b = 6439, c = 3.704, est = "rate")
#' @export
ncvgvf <- function(
  x,
  n = NULL,
  a = 0,
  b,
  c,
  est = c("total", "pc", "rate"),
  np = 1000,
  rhoy = 0,
  test = FALSE,
  rho = 0,
  level = 0.95,
  ci = c("log", "wald")
) {
  fn <- "ncvgvf"
  # c() in this frame needs the argument c given: checked first
  if (missing(b) || missing(c)) .ckstop(fn, "`b` and `c` must be given")
  kind <- .ckmarg("est", fn)
  ci <- .ckmarg("ci", fn)
  test <- .ckflag(test, "test", fn)
  x <- .cknum(x, "x", fn, scalar = FALSE, min = 0)
  k <- length(x)
  np <- .cknum(np, "np", fn, positive = TRUE)
  if (kind != "total") n <- .ncvgn(x, n, kind, np, fn)
  rhoy <- .ncvrep(.cknum(rhoy, "rhoy", fn, scalar = FALSE, min = -1,
                         max = 1), k, "rhoy", fn)
  rho <- .cknum(rho, "rho", fn, min = -1, max = 1)
  level <- .cknum(level, "level", fn)
  if (!(level > 0 && level < 1)) {
    .ckstop(fn, "`level` must be strictly between 0 and 1")
  }
  if (test && k != 2L) {
    .ckstop(fn, "`test = TRUE` compares two estimates: `x` must have two")
  }
  p <- .ncvgpar(list(a = a, b = b, c = c), k, rhoy, fn)
  v <- .ncvgv(kind, x, n, p, np)
  se <- rep(NaN, k)
  se[v >= 0] <- sqrt(v[v >= 0])
  if (test) return(.ncvgt(x, v, se, rho))
  q <- stats::qnorm(0.5 + level / 2)
  iv <- if (ci == "wald") {
    list(lo = x - q * se, hi = x + q * se)
  } else if (kind == "pc") {
    .ncvlgt(x, se, q)
  } else {
    .ncvci(x, se, q, "log")
  }
  cv <- rep(NA_real_, k)
  cv[x != 0] <- 100 * se[x != 0] / x[x != 0]
  data.frame(est = x, a = p$a, b = p$b, c = p$c, se = se, lo = iv$lo,
             hi = iv$hi, cv = cv)
}

#' Plots of NCVS estimates: trends and comparisons of methods
#'
#' Two plots of the results of [ncvrt()], [ncvpc()], [ncvgvf()] and
#' [ncvdf()]: the estimates over the years with their intervals, the
#' figure of BJS's bulletins, and the comparison of two methods' relative
#' standard errors or p-values against the line of equality, the figure of
#' the evaluation of direct variance estimation.
#'
#' `type = "trend"` draws the estimate of each year (or pool) of `x`, a
#' result of [ncvrt()] or [ncvpc()], with its interval, one line per
#' group; an estimate whose `flag` is set carries a "!", the mark of BJS's
#' tables ("Interpret data with caution", Tapp and Coen 2025), explained
#' in the key.
#'
#' `type = "cmp"` puts the percent relative standard errors (`cv`) of `y`
#' against those of `x`, row by row, with the 45-degree line of equality:
#' estimates on the line have the same precision by both methods
#' (Williams et al. 2015, exhibits 2.3A, 2.3B and 2.4A, Taylor against
#' GVF or replication). When both results have p-values (`p`, from
#' [ncvdf()] or [ncvgvf()] with `test = TRUE`), the p-values are compared
#' instead (exhibits 2.5A and 2.6A). The two results must hold the same
#' estimates in the same order.
#'
#' The plot draws with the package's style ([plotopt()], [blpal()]):
#' groups differ in colour, line type and point shape.
#'
#' Errors: `x` (or `y`) not a result of these functions with the columns
#' the plot needs; `y` missing for `type = "cmp"`, or with other rows than
#' `x`; those of the style options.
#'
#' @param x A result of [ncvrt()] or [ncvpc()] (`"trend"`), or of any of
#'   the four (`"cmp"`, on the horizontal axis).
#' @param y For `type = "cmp"`, the result on the vertical axis.
#' @param type `"trend"` (the default) or `"cmp"`.
#' @param ... Passed to the base-graphics call that draws the frame.
#' @param main `NULL` (a title from the data) or the title.
#' @param col `NULL` or colours, which override the palette.
#' @param pal `NULL` (the session palette) or a palette of [blpal()].
#' @return Invisibly, the data drawn: for `"trend"`, `x` (the year or
#'   pool), `series`, `y` (the estimate), `lo`, `hi` and `flag`; for
#'   `"cmp"`, `x` and `y`.
#' @references
#'   Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky,
#'   M., Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. NCJ 249242. Bureau of
#'   Justice Statistics, Washington, DC.
#'
#'   Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*.
#'   NCJ 310547. Bureau of Justice Statistics, Washington, DC.
#' @seealso [ncvrt()], [ncvpc()], [ncvgvf()], [ncvdf()].
#' @examples
#' set.seed(3)
#' np <- 600
#' pop <- data.frame(
#'   IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
#'   seq_len(np)), YEARQ = rep(2009:2011 + 0.1, each = np / 3),
#'   WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:10, length.out = np),
#'   V2118 = rep(1:2, each = 10, length.out = np),
#'   V3018 = sample(c("(1) Male", "(2) Female"), np, TRUE)
#' )
#' v <- sample(np, 90)
#' inc <- data.frame(
#'   IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
#'   WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
#'   V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
#' )
#' r <- ncvrt(inc, pop, by = "V3018")
#' ncvplt(r)
#' # Taylor against replication, as in exhibit 2.3A
#' ncvplt(r, ncvrt(inc, pop, by = "V3018", var = "brr"), type = "cmp")
#' @export
ncvplt <- function(
  x,
  y = NULL,
  type = c("trend", "cmp"),
  ...,
  main = NULL,
  col = NULL,
  pal = NULL
) {
  fn <- "ncvplt"
  type <- .ckmarg("type", fn)
  if (type == "trend") {
    return(.ncvtrd(x, fn, main, col, pal, ...))
  }
  nm <- c(deparse(substitute(x))[[1L]], deparse(substitute(y))[[1L]])
  nm[nchar(nm) > 24L] <- c("x", "y")[nchar(nm) > 24L]
  .ncvcmp(x, y, nm[[1L]], nm[[2L]], fn, main, col, pal, ...)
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

# The checks shared by ncvrt() and ncvpc(): level (svymx() checks it),
# Fay's coefficient, the flag's bound and the Year Groups.
.ncvopt <- function(fn, level, fay, cvmax, ygrp) {
  fay <- .cknum(fay, "fay", fn, min = 0, max = 1)
  if (fay >= 1) .ckstop(fn, "`fay` must be below 1")
  cvmax <- .cknum(cvmax, "cvmax", fn, positive = TRUE)
  list(level = level, fay = fay, cvmax = cvmax, ygrp = .ncvyg(ygrp, fn))
}

# The Year Groups: the first year of each and the year after the last.
.ncvyg <- function(ygrp, fn) {
  y <- .cknum(ygrp, "ygrp", fn, scalar = FALSE, whole = TRUE)
  if (length(y) < 2L || any(diff(y) <= 0)) {
    .ckstop(fn, "`ygrp` must be two or more increasing years")
  }
  y
}

# The interviews of positive weight of pop with what the estimates need:
# weight w, collection year yr, pseudo-stratum st and half-sample ps as
# text, group g (NULL without by), the series-adjusted weights vw and
# counts nv of their victimisations of the type and, with chr, the
# weights va of those with the characteristic; out, the victimisations of
# the type with no interview to carry them.
.ncvdat <- function(inc, pop, type, by, abroad, cap, fn, chr = NULL,
                    val = NULL) {
  cap <- .cknum(cap, "cap", fn, min = 6, whole = TRUE)
  abroad <- .ckflag(abroad, "abroad", fn)
  tc <- .ncvtype(type, fn)
  if (!is.null(by)) .pnltxt(by, "by", fn)
  inc <- .ncvinc(inc, cap, fn, c("V4529", if (!abroad) "V4022", chr))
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
  pos <- !is.na(w) & w > 0
  pp <- pop[pos, , drop = FALSE]
  s <- .ncvsum(inc[keep, , drop = FALSE], pp, ks)
  d <- list(w = w[pos], yr = floor(.pnlcod(pp[["YEARQ"]])),
            st = as.character(.pnlv(pp[["V2117"]])),
            ps = as.character(.pnlv(pp[["V2118"]])), vw = s[["w"]],
            nv = s[["n"]], out = s[["out"]])
  if (!is.null(by)) {
    g <- as.character(.pnlv(pp[[by]]))
    g[is.na(g)] <- "(missing)"
    d[["g"]] <- g
  }
  if (!is.null(chr)) {
    hit <- keep & .pnlcod(inc[[chr]]) %in% val
    d[["va"]] <- .ncvsum(inc[hit, , drop = FALSE], pp, ks)[["w"]]
  }
  d
}

# The years of each estimate: every year of the data or of `year`, each
# on its own, or the pools of `pool`, with their labels.
.ncvset <- function(d, year, pool, fn) {
  if (is.null(pool)) {
    ys <- if (is.null(year)) {
      sort(unique(d[["yr"]]))
    } else {
      .cknum(year, "year", fn, scalar = FALSE)
    }
    return(lapply(ys, function(t) list(lab = t, yrs = t, pool = FALSE)))
  }
  if (!is.null(year)) .ckstop(fn, "`year` and `pool` cannot both be given")
  if (!is.list(pool)) pool <- list(pool)
  if (!length(pool)) .ckstop(fn, "`pool` must hold years")
  nm <- names(pool)
  lapply(seq_along(pool), function(k) {
    y <- .cknum(pool[[k]], "pool", fn, scalar = FALSE, whole = TRUE)
    y <- sort(unique(y))
    lab <- if (is.null(nm) || is.na(nm[[k]]) || !nzchar(nm[[k]])) {
      .ncvlab(y)
    } else {
      nm[[k]]
    }
    list(lab = lab, yrs = y, pool = TRUE)
  })
}

# The label of some years: "2010", "2009-2011", "2001+2011".
.ncvlab <- function(y) {
  f <- vapply(y, format, "")
  if (length(y) > 1L && all(diff(y) == 1)) {
    return(paste0(f[[1L]], "-", f[[length(f)]]))
  }
  paste(f, collapse = "+")
}

# The strata of the interviews s for the years yrs: V2117 in one year,
# else the Year Group with it ("2:12"), after checking that every year
# has a group.
.ncvst <- function(d, s, yrs, ygrp, fn) {
  st <- d[["st"]][s]
  if (length(yrs) < 2L) {
    return(st)
  }
  k <- findInterval(yrs, ygrp)
  out <- which(k < 1L | k >= length(ygrp))
  if (length(out)) {
    .ckstop(fn, "year %s is in no Year Group of `ygrp` (%s to %s)",
            format(yrs[[out[[1L]]]]), format(ygrp[[1L]]),
            format(ygrp[[length(ygrp)]] - 1))
  }
  k <- k[match(d[["yr"]][s], yrs)]
  ifelse(is.na(st), NA_character_, paste(k, st, sep = ":"))
}

# The rows of one estimate (the years of u) of ncvrt() or ncvpc().
.ncvone <- function(d, u, o, fn) {
  s <- d[["yr"]] %in% u[["yrs"]]
  if (!any(s)) {
    .ckstop(fn, "no interview of positive weight in %s", format(u[["lab"]]))
  }
  st <- .ncvst(d, s, u[["yrs"]], o[["ygrp"]], fn)
  if (o[["kind"]] == "pc") {
    return(.ncvpc1(d, s, st, u, o, fn))
  }
  .ncvrt1(d, s, st, u, o, fn)
}

# The year (or pool) and group columns of rows for the domains dom.
.ncvhd <- function(u, dom, grp) {
  lab <- rep(u[["lab"]], length(dom))
  h <- if (u[["pool"]]) data.frame(pool = lab) else data.frame(year = lab)
  if (grp) h[["group"]] <- dom
  h
}

# A rate or total of the interviews s, by svymx().
.ncvrt1 <- function(d, s, st, u, o, fn) {
  w <- d[["w"]][s]
  g <- if (!is.null(d[["g"]])) d[["g"]][s]
  rt <- o[["kind"]] == "rate"
  r <- .clas(fn, svymx(d[["vw"]][s] / w, w, st, d[["ps"]][s],
                       stat = if (rt) "mean" else "total", by = g,
                       level = o[["level"]]))
  e <- r[["est"]]
  se <- e[["se"]]
  cv <- e[["cv"]]
  if (o[["var"]] == "brr") {
    se <- .ncvbrr(d[["vw"]][s], if (rt) w, g, e[["dom"]], e[["est"]], st,
                  d[["ps"]][s], o[["fay"]], fn)
    cv <- .ncvcv(e[["est"]], se)
  }
  nv <- if (is.null(g)) {
    sum(d[["nv"]][s])
  } else {
    vapply(e[["dom"]], function(k) sum(d[["nv"]][s][g == k]), 0)
  }
  m <- if (rt) 1000 else 1
  out <- .ncvhd(u, e[["dom"]], !is.null(g))
  out[[o[["kind"]]]] <- m * e[["est"]]
  out[["se"]] <- m * se
  q <- stats::qt(0.5 + o[["level"]] / 2, e[["df"]])
  iv <- .ncvci(out[[o[["kind"]]]], out[["se"]], q, o[["ci"]])
  out[["lo"]] <- iv[["lo"]]
  out[["hi"]] <- iv[["hi"]]
  out[["cv"]] <- cv
  out[["nvic"]] <- unname(nv)
  out[["n"]] <- e[["n"]]
  out[["df"]] <- e[["df"]]
  out[["flag"]] <- is.na(cv) | cv > o[["cvmax"]] | out[["nvic"]] <= 10
  out
}

# A percentage of the interviews s: the ratio of svymx(), each domain
# without a victimisation of the type a row of NaN. Such a domain's
# interviews add 0 to both sums, so they are counted with another domain
# for svymx(), which refuses a ratio of 0 over 0.
.ncvpc1 <- function(d, s, st, u, o, fn) {
  w <- d[["w"]][s]
  vw <- d[["vw"]][s]
  va <- d[["va"]][s]
  g <- if (!is.null(d[["g"]])) d[["g"]][s]
  gg <- if (is.null(g)) rep("all", length(w)) else g
  lev <- sort(unique(gg), method = "radix")
  ok <- vapply(lev, function(k) sum(vw[gg == k]), 0) > 0
  th <- rep(NaN, length(lev))
  se <- th
  if (any(ok)) {
    g2 <- gg
    g2[!(gg %in% lev[ok])] <- lev[ok][[1L]]
    r <- .clas(fn, svymx(va / w, w, st, d[["ps"]][s], stat = "ratio",
                         den = vw / w, by = if (!is.null(g)) g2,
                         level = o[["level"]]))
    e <- r[["est"]]
    i <- match(lev[ok], e[["dom"]])
    th[ok] <- e[["est"]][i]
    se[ok] <- e[["se"]][i]
    if (o[["var"]] == "brr") {
      se[ok] <- .ncvbrr(va, vw, g, lev[ok], th[ok], st, d[["ps"]][s],
                        o[["fay"]], fn)
    }
  } else {
    e <- .clas(fn, svymx(numeric(length(w)), w, st, d[["ps"]][s],
                         stat = "total", level = o[["level"]]))[["est"]]
  }
  df <- e[["df"]][[1L]]
  out <- .ncvhd(u, lev, !is.null(g))
  out[["pc"]] <- 100 * th
  out[["se"]] <- 100 * se
  iv <- .ncvlgt(out[["pc"]], out[["se"]],
                stats::qt(0.5 + o[["level"]] / 2, df))
  out[["lo"]] <- iv[["lo"]]
  out[["hi"]] <- iv[["hi"]]
  out[["cv"]] <- .ncvcv(out[["pc"]], out[["se"]])
  out[["rse"]] <- .ncvrse(out[["pc"]], out[["se"]])
  out[["nvic"]] <- unname(vapply(lev, function(k) {
    sum(d[["nv"]][s][gg == k])
  }, 0))
  out[["df"]] <- df
  out[["flag"]] <- is.na(out[["rse"]]) | out[["rse"]] > o[["cvmax"]] |
    out[["nvic"]] <= 10
  out
}

# The percent relative standard error, NA for an estimate of 0.
.ncvcv <- function(e, se) {
  cv <- 100 * se / abs(e)
  cv[which(e == 0)] <- NA_real_
  cv
}

# The interval of an estimate e >= 0 with standard error se and quantile
# q: Wald's, or the log-transform interval of Williams et al. (2015,
# section 4.1), a point at 0 for an estimate of 0.
.ncvci <- function(e, se, q, ci) {
  if (ci == "wald") {
    return(list(lo = e - q * se, hi = e + q * se))
  }
  h <- q * se / e
  lo <- e * exp(-h)
  hi <- e * exp(h)
  z <- which(e == 0)
  lo[z] <- 0
  hi[z] <- 0
  list(lo = lo, hi = hi)
}

# The logit-transform interval of a percentage p with standard error se
# (Williams et al. 2015, section 4.1), a point at 0 or 100 at the ends.
.ncvlgt <- function(p, se, q) {
  f <- p / 100
  z <- log(f / (1 - f))
  h <- q * (se / 100) / (f * (1 - f))
  lo <- 100 / (1 + exp(-(z - h)))
  hi <- 100 / (1 + exp(-(z + h)))
  e0 <- which(p == 0)
  e1 <- which(p == 100)
  lo[e0] <- 0
  hi[e0] <- 0
  lo[e1] <- 100
  hi[e1] <- 100
  list(lo = lo, hi = hi)
}

# The percent relative standard error of log(p) (p <= 50) or of
# log(100 - p) (Williams et al. 2015, section 3.4); NaN at 0 and 100.
.ncvrse <- function(p, se) {
  r <- rep(NaN, length(p))
  i <- which(p <= 50)
  j <- which(p > 50)
  r[i] <- 100 * se[i] / (p[i] * abs(log(p[i] / 100)))
  r[j] <- 100 * se[j] / ((100 - p[j]) * abs(log(1 - p[j] / 100)))
  r
}

# The standard errors by balanced repeated replication (Williams et al.
# 2015, section 2.2.3) of the totals of num (den NULL) or the ratios of
# num to den in the domains lev of g (NULL: one domain), whose estimates
# are th: the half-samples of .ncvfr() on the strata st and first-stage
# units ps, Fay's coefficient fay.
.ncvbrr <- function(num, den, g, lev, th, st, ps, fay, fn) {
  pk <- .clkey(st, ps)
  up <- unique(pk)
  pi <- match(pk, up)
  hs <- st[match(up, pk)]
  sk <- unique(hs)
  h <- match(hs, sk)
  m <- tabulate(h, length(sk))
  b <- which(m != 2L)
  if (length(b)) {
    .ckstop(fn, "`var = \"brr\"` needs two first-stage units in every %s",
            sprintf("stratum: stratum %s has %d", sk[[b[[1L]]]], m[[b[[1L]]]]))
  }
  fr <- .ncvfr(h, length(sk), fay)
  ng <- nrow(fr)
  vapply(seq_along(lev), function(k) {
    s <- if (is.null(g)) TRUE else g == lev[[k]]
    tn <- as.vector(rowsum(num * s, pi))
    td <- if (!is.null(den)) as.vector(rowsum(den * s, pi))
    tg <- vapply(seq_len(ng), function(r) {
      x <- sum(fr[r, ] * tn)
      if (is.null(den)) x else x / sum(fr[r, ] * td)
    }, 0)
    sqrt(sum((tg - th[[k]])^2) / (ng * (1 - fay)^2))
  }, 0)
}

# The factors of the first-stage units (columns; h their strata, the
# first unit of a stratum the one that appears first) in each half-sample
# (rows): 2 - fay or fay, by the rows of Sylvester's Hadamard matrix of
# the smallest order above the number of strata nh, its column h + 1 for
# stratum h (full orthogonal balance).
.ncvfr <- function(h, nh, fay) {
  ng <- 2L
  while (ng < nh + 1L) ng <- 2L * ng
  a <- outer(seq_len(ng) - 1L, seq_len(nh), bitwAnd)
  b <- 0L
  while (any(a > 0L)) {
    b <- b + a %% 2L
    a <- a %/% 2L
  }
  one <- matrix(!duplicated(h), ng, length(h), byrow = TRUE)
  ifelse((b[, h, drop = FALSE] %% 2L == 0L) == one, 2 - fay, fay)
}

# The pairs of groups compared by ncvdf(): none without by, grp, or each
# group with itself.
.ncvprs <- function(g, grp, by) {
  if (is.null(by)) {
    return(list(c(NA_character_, NA_character_)))
  }
  if (!is.null(grp)) {
    return(list(rep_len(as.character(grp), 2L)))
  }
  lapply(sort(unique(g), method = "radix"), function(k) c(k, k))
}

# One test of ncvdf(): the estimate of the years a (group p[1]) against
# that of b (group p[2]), as two domains of one svymx() over the
# interviews s.
.ncvdf1 <- function(d, s, st, a, b, p, kind, fn) {
  yr <- d[["yr"]][s]
  w <- d[["w"]][s]
  g <- d[["g"]][s]
  ina <- yr %in% a & (if (is.null(g)) TRUE else g == p[[1L]])
  inb <- !ina & yr %in% b & (if (is.null(g)) TRUE else g == p[[2L]])
  for (x in list(list(ina, a, p[[1L]]), list(inb, b, p[[2L]]))) {
    if (any(x[[1L]])) next
    if (is.null(g)) {
      .ckstop(fn, "no interview of positive weight in %s", .ncvlab(x[[2L]]))
    }
    .ckstop(fn, "group %s has no interview of positive weight in %s",
            x[[3L]], .ncvlab(x[[2L]]))
  }
  lab <- ifelse(ina, "a", ifelse(inb, "b", "-"))
  rt <- kind == "rate"
  r <- .clas(fn, svymx(d[["vw"]][s] / w, w, st, d[["ps"]][s],
                       stat = if (rt) "mean" else "total", by = lab,
                       ref = "b"))
  e <- r[["est"]]
  k <- r[["cmp"]]
  m <- if (rt) 1000 else 1
  ia <- match("a", e[["dom"]])
  ib <- match("b", e[["dom"]])
  kc <- match("a", k[["dom"]])
  out <- data.frame(a = .ncvlab(a), b = .ncvlab(b))
  if (!is.null(g)) {
    out[["ga"]] <- p[[1L]]
    out[["gb"]] <- p[[2L]]
  }
  out[["ea"]] <- m * e[["est"]][[ia]]
  out[["sea"]] <- m * e[["se"]][[ia]]
  out[["eb"]] <- m * e[["est"]][[ib]]
  out[["seb"]] <- m * e[["se"]][[ib]]
  out[["diff"]] <- m * k[["diff"]][[kc]]
  out[["se"]] <- m * k[["se"]][[kc]]
  out[["z"]] <- abs(out[["diff"]]) / out[["se"]]
  out[["p"]] <- 2 * stats::pnorm(-out[["z"]])
  out
}

# The bases of percentages and rates for ncvgvf(), and x within its range.
.ncvgn <- function(x, n, kind, np, fn) {
  if (is.null(n)) .ckstop(fn, "`n` is needed for est = \"%s\"", kind)
  n <- .cknum(n, "n", fn, scalar = FALSE, positive = TRUE)
  n <- .ncvrep(n, length(x), "n", fn)
  top <- if (kind == "pc") 100 else np
  if (any(x > top)) {
    .ckstop(fn, "`x` must be at most %s for est = \"%s\"", format(top), kind)
  }
  n
}

# v recycled to the k estimates: one value, or one per estimate.
.ncvrep <- function(v, k, what, fn) {
  if (length(v) != 1L && length(v) != k) {
    .ckstop(fn, "`%s` must have one value per estimate, or one", what)
  }
  rep_len(v, k)
}

# The GVF parameters of each of the k estimates: as given for one year,
# pooled over the years of a list (Couzens et al., section 3.2.1).
.ncvgpar <- function(ps, k, rhoy, fn) {
  pl <- lapply(names(ps), function(nm) .ncvgp1(ps[[nm]], k, nm, fn))
  names(pl) <- names(ps)
  dv <- function(nm, ny) switch(nm, a = ny^2, b = ny, c = ny^1.5)
  out <- lapply(pl, function(z) numeric(k))
  for (j in seq_len(k)) {
    v <- lapply(pl, `[[`, j)
    ny <- max(lengths(v))
    if (any(lengths(v) != 1L & lengths(v) != ny)) {
      .ckstop(fn, "`a`, `b` and `c` must give an estimate one number of years")
    }
    f <- ny + rhoy[[j]] * (3 * ny - 4)
    for (nm in names(pl)) {
      y <- rep_len(v[[nm]], ny)
      out[[nm]][[j]] <- if (ny == 1L) y else sum(y) / ny * f / dv(nm, ny)
    }
  }
  out
}

# One GVF parameter as a list of the years' values of each estimate.
.ncvgp1 <- function(v, k, nm, fn) {
  if (is.list(v)) {
    if (length(v) != 1L && length(v) != k) {
      .ckstop(fn, "`%s` must have one vector of years per estimate, or one",
              nm)
    }
    return(rep_len(lapply(v, .cknum, nm, fn, scalar = FALSE), k))
  }
  as.list(.ncvrep(.cknum(v, nm, fn, scalar = FALSE), k, nm, fn))
}

# The GVF variances of the estimates x (Couzens et al., section 3.1).
.ncvgv <- function(kind, x, n, p, np) {
  if (kind == "total") {
    return(p[["a"]] * x^2 + p[["b"]] * x + p[["c"]] * x * sqrt(x))
  }
  t <- if (kind == "pc") 100 else np
  p[["b"]] * x * (t - x) / n + p[["c"]] * x * (sqrt(t * x) - x) / sqrt(n)
}

# The GVF test of the two estimates x with variances v and standard
# errors se, the correlation rho (Couzens et al., section 3.1).
.ncvgt <- function(x, v, se, rho) {
  s <- NaN
  if (all(v >= 0)) {
    u <- v[[1L]] + v[[2L]] - 2 * rho * sqrt(v[[1L]] * v[[2L]])
    if (u >= 0) s <- sqrt(u)
  }
  d <- x[[1L]] - x[[2L]]
  z <- abs(d) / s
  data.frame(ea = x[[1L]], sea = se[[1L]], eb = x[[2L]], seb = se[[2L]],
             diff = d, se = s, z = z, p = 2 * stats::pnorm(-z))
}

# The trend of ncvplt(): each group's estimates over the years with their
# intervals, a flagged one marked "!".
.ncvtrd <- function(x, fn, main, col, pal, ...) {
  tn <- intersect(c("year", "pool"), names(x))
  vn <- intersect(c("rate", "total", "pc"), names(x))
  if (!is.data.frame(x) || !length(tn) || !length(vn) ||
        !all(c("lo", "hi") %in% names(x))) {
    .ckstop(fn, "`x` must be a result of ncvrt() or ncvpc() for %s",
            "type = \"trend\"")
  }
  n <- nrow(x)
  v <- as.numeric(x[[vn[[1L]]]])
  lo <- as.numeric(x[["lo"]])
  hi <- as.numeric(x[["hi"]])
  g <- if (is.null(x[["group"]])) rep("", n) else as.character(x[["group"]])
  fl <- if (is.null(x[["flag"]])) logical(n) else x[["flag"]] %in% TRUE
  gf <- factor(g, levels = unique(g))
  k <- nlevels(gf)
  cl <- .pcols(k, col, pal, fn)
  ttl <- c(rate = "Victimization rate", total = "Number of victimizations",
           pc = "Percent of victimizations")[[vn[[1L]]]]
  yl <- c(rate = "Rate per 1,000", total = "Victimizations",
          pc = "Percent")[[vn[[1L]]]]
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  xs <- .pxfrm(x[[tn[[1L]]]], .prange(v, lo, hi), .pmain(main, ttl, fn),
               if (tn[[1L]] == "year") "Year" else "Years", yl, ...)
  dx <- if (k > 1L) (as.integer(gf) - (k + 1) / 2) * 0.06 else numeric(n)
  for (i in seq_len(k)) {
    s <- which(gf == levels(gf)[[i]])
    s <- s[order(xs[s])]
    w <- s[is.finite(lo[s]) & is.finite(hi[s])]
    .pint(xs[w] + dx[w], lo[w], xs[w] + dx[w], hi[w], cl[[i]], 1)
    graphics::lines(xs[s] + dx[s], v[s], type = "o", col = cl[[i]], lty = i,
                    pch = .ppch(i), lwd = 2)
  }
  if (any(fl)) {
    graphics::text(xs[fl] + dx[fl], v[fl], "!", pos = 4, font = 2)
  }
  if (k > 1L || any(fl)) {
    gk <- if (k > 1L) seq_len(k) else integer()
    nf <- if (any(fl)) NA
    .pkey("topright", c(levels(gf)[gk], if (any(fl)) "! interpret with care"),
          c(cl[gk], if (any(fl)) "black"), lty = c(gk, nf),
          pch = c(.ppch(gk), nf))
  }
  invisible(data.frame(x = x[[tn[[1L]]]], series = g, y = v, lo = lo,
                       hi = hi, flag = fl, stringsAsFactors = FALSE))
}

# The comparison of ncvplt(): the percent RSEs (or p-values) of y against
# those of x, with the line of equality.
.ncvcmp <- function(x, y, xn, yn, fn, main, col, pal, ...) {
  if (!is.data.frame(x)) {
    .ckstop(fn, "`x` must be a result of ncvrt(), ncvpc(), ncvgvf() or %s",
            "ncvdf()")
  }
  if (is.null(y)) .ckstop(fn, "`y` is needed for type = \"cmp\"")
  if (!is.data.frame(y) || nrow(y) != nrow(x)) {
    .ckstop(fn, "`y` must be a result with the rows of `x`")
  }
  vn <- if ("p" %in% names(x) && "p" %in% names(y)) "p" else "cv"
  if (!(vn %in% names(x) && vn %in% names(y))) {
    .ckstop(fn, "`x` and `y` must both have percent RSEs (`cv`) or %s",
            "p-values (`p`)")
  }
  u <- as.numeric(x[[vn]])
  v <- as.numeric(y[[vn]])
  lim <- if (vn == "p") c(0, 1) else .prange(0, u, v)
  lab <- if (vn == "p") "p-value" else "Percent RSE"
  op <- .ppar()
  on.exit(graphics::par(op), add = TRUE)
  .pfrm(lim, lim, .pmain(main, paste0(lab, ": ", yn, " against ", xn), fn),
        paste0(lab, ", ", xn), paste0(lab, ", ", yn), ...)
  graphics::abline(0, 1, lty = 2, col = "#636363")
  w <- is.finite(u) & is.finite(v)
  graphics::points(u[w], v[w], pch = 19, col = .pcols(1L, col, pal, fn))
  invisible(data.frame(x = u, y = v))
}
