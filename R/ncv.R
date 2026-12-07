# The National Crime Victimization Survey: its files joined on the
# official keys; victimisation rates, totals and percentages the way the
# Bureau of Justice Statistics computes them, with Taylor or replication
# standard errors, pooled years and tests of differences; generalised
# variance functions; estimates for states and other areas with BJS's
# evaluation criteria; and the plots of its reports. ncvrt(), ncvpc(),
# ncvdf(), ncvgvf() and ncvst() are computed the same in C++
# (cli/jpnl.inc); ncvjn() and ncvplt() are R only.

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
#' Couzens and Berzofsky 2015, appendix A; Lauritsen et al. 2012). In
#' symbols, the series count and the series-adjusted weight of
#' victimisation \eqn{l} are
#' \deqn{s_l = \begin{cases} 1 & \textrm{not a series,} \\
#'   \min(V4016_l, \mathrm{cap}) & \textrm{a series, } V4016_l
#'   \textrm{ known,} \\ 6 & \textrm{a series, } V4016_l \textrm{ 997,
#'   998 or missing,} \end{cases} \qquad w^{ser}_l = \mathrm{WGTVICCY}_l
#'   \, s_l.}{nser = 1 (not a series), min(V4016, cap) (a series, V4016
#'   known), 6 (a series, V4016 997, 998 or missing); wser = WGTVICCY
#'   nser.}
#' With
#' the concatenated file of ICPSR 38604, `wser` equals its `SERIES_WEIGHT`;
#' its `SERIES_IWEIGHT`, when present, is kept as `winc`. For
#' `unit = "person"` and `"household"`, `year` is the collection year,
#' the year of `YEARQ`; the incident unit has no `year` column.
#'
#' Coded variables may be numbers or the labelled text of the ICPSR
#' exports (`"(1) 1-5 incidents (not a \"series\")"`): the number in
#' brackets is the code.
#'
#' Notation, algorithm and assumptions: records \eqn{l} of `inc`
#' matched to interviews by (`IDHH`, `IDPER`, `YEARQ`) or (`IDHH`,
#' `YEARQ`); one keyed merge, nothing estimated.
#' It assumes the keys identify interviews as the codebook says and that
#' the series rule above is BJS's for the years joined.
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' stratum and `V2118` (BJS's half-sample code) as the first-stage unit:
#' [svymx()]
#' computes it, with the interviews of positive weight as the sample and
#' the groups of `by` as domains, so that no first-stage unit is dropped
#' (the guide's section 3). The incident file carries no record of a
#' first-stage unit where nobody was victimised, which is why the guide
#' adds dummy records for totals (its section 2.1); here the person or
#' household file supplies every unit. The rate multiplies the estimate
#' and its standard error by 1,000. BJS's design variables `V2117` and
#' `V2118` are not available for the first half of 1993 or for 2016 (Tapp
#' and Coen 2025, Methodology; Berg and Tapp 2024): no direct standard
#' error can be computed for those periods from them. An estimate with
#' an interview whose `V2117` or `V2118` is missing is therefore given
#' alone: `se`, `lo`, `hi`, `cv` and `df` are `NA`, and `flag` is `TRUE`
#' for 10 or fewer victimisations and `NA` otherwise (the relative
#' standard error is not known); a warning names the years and the
#' attribute `"note"` holds its text, and the other estimates of the call
#' are not affected, so that a series over 1993 to today is one call. BJS
#' itself publishes those years with standard errors that do not come
#' from the design variables. [ncvgvf()] gives
#' one from the parameters of a generalised variance function (`a`, `b`,
#' `c`; its bundled ones are those published for 1993 to 2014).
#'
#' Pooled years (`pool`, each element the years of one estimate) are
#' estimated together. With \eqn{Y} the years pooled, a pooled total is
#' the total of all of them, \eqn{\hat t_Y = \sum_{y \in Y} \hat
#' t_y}{t_Y = sum of the t_y} (divide it and its standard error by the
#' number of years for an annual average), and a pooled rate is the
#' victimisations of all the years over the interviews of all the years,
#' \eqn{R_Y = 1000 \sum_y \hat t_y / \sum_y \hat N_y}{R_Y = 1000 sum of
#' the t_y / sum of the N_y}, an average annual rate, the years weighted
#' by their populations. The
#' same first-stage units are used for every year of a Year Group, so the
#' years of a group are correlated and those of different groups are
#' independent: the strata are then the pairs (Year Group, `V2117`),
#' written `group:V2117`, with `V2118` within them (Williams et al. 2015,
#' exhibits 2.2A and 2.2.2A; Shook-Sa, Couzens and Berzofsky 2015,
#' section 2.1). `ygrp` gives the first year of each Year Group and, last,
#' the year after the last one, `Inf` for a last group without an end.
#' Its default `c(1993, 1997, 2006, 2016, Inf)` is the three groups of
#' the sources, 1993 to 1996 (Williams et al.; the guide's design
#' variables start in 1994), 1997 to 2005 and 2006 to 2015 (the guide,
#' section 2.1, which places 2013 to 2015 in the third group), and the
#' years from 2016 on as one further group. BJS defines no Year Group
#' after 2015 in the guides held here (the guide to direct variance
#' estimation and the evaluation, both of 2015): the fourth group is this
#' package's reading, that the sample of first-stage units phased in from
#' 2016 is one design, so that its years share their units and are
#' correlated. Give `ygrp` to say otherwise: more boundaries where the
#' survey's documentation of a later year names a new sample, or
#' `c(1993, 1997, 2006, 2016)` to have the pooled years from 2016 on
#' refused. A year in no group is refused with the `ygrp` to give. A
#' single year needs no Year Group.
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
#' the same variance, whatever \eqn{k}: with \eqn{d_h = Z_{h1} -
#' Z_{h2}}{d_h = Z_h1 - Z_h2} and \eqn{\epsilon_{gh} = \pm 1}{e_gh = +/-1}
#' as half-sample \eqn{g} takes the first or the second unit of stratum
#' \eqn{h}, \eqn{\hat\theta_g - \hat\theta = (1 - k) \sum_h \epsilon_{gh}
#' d_h}{theta_g - theta = (1 - k) sum_h e_gh d_h}; the columns of the
#' Hadamard matrix are orthogonal, \eqn{\sum_g \epsilon_{gh}
#' \epsilon_{gh'} = 0}{sum_g e_gh e_gh' = 0} for \eqn{h \ne h'}{h != h'},
#' so \eqn{V_{BRR} = \sum_h d_h^2}{V_BRR = sum_h d_h^2}, and with
#' \eqn{n_h = 2}, \eqn{V_{TSL} = \sum_h 2 \cdot 2 (d_h / 2)^2 = \sum_h
#' d_h^2}{V_TSL = sum_h 2 * 2 (d_h / 2)^2 = sum_h d_h^2} (Wolter 2007,
#' chapter 3).
#'
#' `var = "jkn"` is the stratified delete-one jackknife, for the files
#' whose strata do not all have two first-stage units (from 2017 on some
#' pseudo-strata have three, and balanced half-samples cannot be formed):
#' replicate \eqn{(h, j)} leaves first-stage unit \eqn{j} of stratum
#' \eqn{h} out and multiplies the weights of the other units of the
#' stratum by \eqn{n_h / (n_h - 1)}, the estimate is computed again on
#' each, \eqn{\hat\theta_{(hj)}}{theta_(hj)}, and
#' \deqn{V_{JK} = \sum_h \frac{n_h - 1}{n_h} \sum_{j = 1}^{n_h}
#'   (\hat\theta_{(hj)} - \hat\theta)^2}{V = sum_h (n_h - 1) / n_h sum_j
#'   (theta_(hj) - theta)^2}
#' (Wolter 2007, chapter 4; Rust and Rao 1996), about the estimate of the
#' whole sample. It takes any number of units from two in a stratum, and
#' for a total it is the Taylor variance exactly. For the prevalence the
#' weights are built again in each replicate, as with `"brr"`.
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
#' BJS and Williams et al. use the normal 1.96, which `ci = "bjs"`
#' takes),
#' `ci = "log"` (the default) is the log-transform interval Williams et
#' al. (2015, section 4) recommend for rates and totals,
#' \deqn{\hat\theta \exp(-q\, s / \hat\theta), \qquad \hat\theta \exp(q\, s
#'   / \hat\theta),}{theta exp(-q s / theta), theta exp(q s / theta),}
#' \eqn{s} the standard error: never below 0, and a point at 0 for an
#' estimate of 0. `ci = "wald"` is \eqn{\hat\theta \pm q s}{theta +/- q
#' s}, which for a rare crime or a small domain can go below 0, and
#' `ci = "bjs"` is \eqn{\hat\theta \pm z s}{theta +/- z s} with \eqn{z}
#' the normal quantile (1.96 at the default `level`): the limits BJS
#' prints, for rates, totals and prevalence alike.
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
#' `est = "incident"` counts incidents, criminal acts however many
#' victims they had, rather than victimisations: each victimisation is
#' weighted by its incident weight \eqn{u_l}, the series-adjusted
#' victimisation weight divided by the number of persons victimised in the
#' incident as the respondent reported it; for a property crime, whose
#' victim is the household, the incident weight is the series-adjusted
#' victimisation weight itself (BJS 2017, chapter 5, "Series crimes" and
#' "Multiple victims"; Tapp and Coen 2025, Methodology). The total is
#' \eqn{\hat t = \sum_{l \in C, D} u_l}{t = sum(u)} (BJS 2017, chapter 6,
#' "Total crime estimates"), with the variance of a total above. The
#' incident weight is read from `SERIES_IWEIGHT` of the incident records
#' of the concatenated file, ICPSR 38604 (BJS's series incident weight,
#' kept by [ncvjn()] as `winc`); without that column a property crime
#' takes the series-adjusted victimisation weight and a personal crime is
#' refused. `nvic` still counts the victimisations of the estimate.
#'
#' `est = "prev"` is the prevalence: the percentage of persons (personal
#' crimes) or households (property crimes) victimised at least once in the
#' year, `prev`, and their number, `vict` (with its standard error
#' `sev`). An interview reports the type when a victimisation of the type
#' (a series counting like any other) is attached to it; person or
#' household \eqn{k} of a collection year is a victim, \eqn{V_k = 1}, when
#' one of its interviews of the year (one or two, `IDPER` or `IDHH` with
#' the year of `YEARQ`) reports it, and the indicator is put on every
#' interview of \eqn{k} that year (Berzofsky, Zimmer and Krebs 2024,
#' sections 1.2.1 and 5.1). With \eqn{p_i} the prevalence weight of
#' interview \eqn{i} and \eqn{k(i)} its person or household,
#' \deqn{\hat T_D = \sum_{i \in D} p_i V_{k(i)}, \qquad P_D = 100
#'   \frac{\sum_{i \in D} p_i V_{k(i)}}{\sum_{i \in D} p_i}}{T = sum_D p
#'   V, P = 100 sum_D p V / sum_D p}
#' (the weighted sum and the weighted mean of the victim indicator, the
#' same reference, section 5.1). `prev` chooses the weight, built on all
#' the interviews of positive weight of each collection year (not domain
#' by domain) for the type of crime asked; with \eqn{w_i} the person or
#' household weight (`WGTPERCY` or `WGTHHCY`) and \eqn{v^0_i}{v0_i} the
#' victimisation weight `WGTVICCY` (not series-adjusted) of the
#' victimisations of the type in interview \eqn{i}, 0 for an interview
#' without one:
#'
#' - `"ovam"` (the default), the one-victimization adjustment method that
#'   BJS uses from *Criminal Victimization, 2023* on (Berg and Tapp 2024;
#'   Berzofsky, Zimmer and Krebs 2024, sections 3.1, 4.1.1 and 5.2): an
#'   interview of a non-victim starts at \eqn{p^0_i = w_i}; an interview
#'   with a victimisation at \eqn{p^0_i = v^0_i / 2}{p0_i = v0_i / 2}; the
#'   other interview of a victim interviewed twice and victimised in one
#'   interview only takes \eqn{v^0 / 2}{v0 / 2} of the interview with the
#'   victimisation. Then, \eqn{O}
#'   the victims with exactly one victimisation in the year (series
#'   counts included, Berg and Tapp 2024, "Series adjustment") and \eqn{N}
#'   the non-victims, the victims' weights are multiplied by \eqn{f_1 =
#'   \sum_{i \in O} v^0_i / \sum_{i \in O} p^0_i}{f1 = sum_O v0 / sum_O
#'   p0} over the interviews of \eqn{O} (the victimisation weights of
#'   their victimisations, one per interview, over their initial
#'   weights) and the non-victims' by \eqn{f_2 = (\sum_i w_i - \sum_{i
#'   \notin N} p^1_i) / \sum_{i \in N} p^1_i}{f2 = (sum w - sum_victims
#'   p1) / sum_N p1}, so that the weights still sum to the population.
#' - `"old"`, the method of BJS's reports through *Criminal Victimization,
#'   2022*: \eqn{p_i = w_i} (Berzofsky, Zimmer and Krebs 2024, section
#'   2.2.1; Berg and Tapp 2024).
#' - `"oiam"`, the one-interview adjustment method the same report
#'   evaluated and did not recommend (sections 3.2 and 5.3): with the
#'   halves of the year (quarters 1-2 and 3-4 of `YEARQ`), \eqn{\hat
#'   p_2}{phat_2} the weighted share, among those interviewed in both halves and
#'   not victimised in the first, of those victimised in the second, and
#'   \eqn{\hat p_8}{p_hat_8} the share, among those interviewed in both and not
#'   victimised in the second, of those victimised in the first, the
#'   victims' weights are multiplied by \eqn{(T_1 + \hat p_2 W_2 + \hat
#'   p_8 W_8) / T_1}{(T1 + p2 W2 + p8 W8) / T1}, \eqn{T_1} the weights of
#'   the victims and \eqn{W_2}, \eqn{W_8} those of the non-victims
#'   interviewed in the first or the second half only; the victims'
#'   interviews in time in sample 1 by the bounding factor \eqn{\bar r_{2-7}
#'   / r_1}{mean(r_2..r_7) / r_1}, \eqn{r_t} the prevalence of the
#'   interviews in time in sample \eqn{t} with these weights; and the
#'   non-victims' as in `"ovam"`. It needs `tis`.
#'
#' The documents leave three cases open, read here as follows: the
#' victimisations of one interview carry one `WGTVICCY` (twice the
#' interview's weight times the bounding and time-in-sample factors of
#' the type, section 1.2.2), so the largest is taken where a file gives
#' several, whatever the order of its records; a person
#' or household with more than two interviews in a year of the estimate
#' is refused (the groups of the method are those of one or two), with
#' the number of such persons and never their identifiers; when no victim has
#' exactly one victimisation, \eqn{f_1 = 1}, and the bounding factor is 1
#' without interviews in time in sample 1 or without a victim among them,
#' the mean being over the times 2 to 7 present. The standard errors treat
#' the prevalence weights as fixed: the linearised values of the ratio
#' are \eqn{z_i = p_i (V_{k(i)} - \hat P / 100) / \sum_{i \in D} p_i}{z_i =
#' p_i (V - P / 100) / sum_D p} in the domain, 0 outside it, and of the
#' number \eqn{p_i V_{k(i)}}{p_i V}, with the Taylor variance above (BJS
#' computed its prevalence standard errors by Taylor linearisation, Berg
#' and Tapp 2024, Methodology; Berzofsky, Zimmer and Krebs 2024, table 6).
#' With `var = "brr"` the weights are built again in each half-sample from
#' its person, household and victimisation weights, as BJS builds its
#' replicate prevalence weights (Berg and Tapp 2024, Methodology). The
#' interval of `ci = "log"` is the logit interval of [ncvpc()]; `ci =
#' "wald"` is \eqn{P \pm q s}{P +/- q s} with \eqn{q} from Student's t,
#' and `ci = "bjs"` that of BJS's report (\eqn{P \pm 1.96 s}{P +/- 1.96
#' s}, Berg and Tapp 2024, Methodology); `rse` and the flag are those of
#' [ncvpc()],
#' `nvic` there the victims of the sample.
#'
#' The Taylor standard errors from the public file are the direct method
#' Williams et al. (2015) evaluated and recommend; BJS's bulletins give
#' standard errors from replicate weights or from generalised variance
#' functions ([ncvgvf()]), which differ from these in the second digit.
#' Rates are estimates of a survey of victims' reports, not counts of
#' crime (Lohr 2019).
#'
#' Notation, algorithm and assumptions: interviews \eqn{i} in strata
#' \eqn{h} and first-stage units \eqn{j}, victimisations \eqn{l}, as
#' above. The estimate is one weighted pass; the Taylor variance one pass
#' over the units; BRR and the jackknife recompute the estimate on each
#' replicate (\eqn{G} or \eqn{\sum_h n_h}{sum n_h} of them); nothing is
#' iterated. The variances assume the design as the variables describe
#' it (with-replacement sampling of first-stage units within strata) and
#' the weights as given (the nonresponse and calibration adjustments are
#' taken as fixed); the intervals are asymptotic. The counts assume
#' victims report as the survey records, with series counted by the
#' rule of [ncvjn()].
#'
#' Errors: a table that is not a data frame or lacks a column needed;
#' `type` not one of the names nor codes of one kind; `by` not a column
#' of `pop`; `year` not numbers; `year` and `pool` both given; no
#' interview of positive weight in a year or pool; a pooled year outside
#' the Year Groups of `ygrp`, or `ygrp` not increasing whole numbers;
#' `fay` outside 0 (included) to 1 (excluded); `cvmax` not positive; with
#' `var = "brr"`, a stratum without exactly two first-stage units (the
#' message names `var = "jkn"`); and
#' those of [svymx()] (a stratum with one first-stage unit among them).
#'
#' @param inc The incident file: `IDHH`, `IDPER`, `YEARQ`, `WGTVICCY`,
#'   `V4016` to `V4019`, `V4529` and `V4022`.
#' @param pop The person file (for personal crimes: `IDPER`, `YEARQ`,
#'   `WGTPERCY`, `V2117`, `V2118`) or the household file (for property
#'   crimes: `IDHH`, `YEARQ`, `WGTHHCY`, `V2117`, `V2118`).
#' @param type The type of crime: one of the names above (`"violent"` by
#'   default), or `V4529` codes.
#' @param by `NULL` or the name of a column of `pop` whose values are the
#'   domains (sex, age group, region): a characteristic of the person or
#'   household. A characteristic of the incident (a weapon, the place) is
#'   not a column of `pop`: give `inc` cut to the incidents that have it,
#'   and the rate is that of such victimisations in the whole population.
#' @param year `NULL` (every collection year of `pop`) or the years, each
#'   estimated on its own.
#' @param abroad `TRUE` keeps the victimisations outside the United
#'   States.
#' @param est `"rate"` (the default), `"total"`, the number of
#'   victimisations, `"prev"`, the prevalence, or `"incident"`, the number
#'   of incidents.
#' @param prev For `est = "prev"`, the method: `"ovam"` (the default),
#'   `"old"` or `"oiam"`.
#' @param tis For `prev = "oiam"`, the name of the column of `pop` holding
#'   the time in sample of the interview, 1 to 7 (the documents name no
#'   variable: take it from the codebook of the year's file; the files
#'   from the first quarter of 2015 on call it `TIS`). A column with
#'   another value in an interview of the estimate is refused.
#' @param pool `NULL`, or the years to pool: a vector of years (one
#'   estimate) or a list of them (one estimate each, named by the list's
#'   names or else by their years, `"2009-2011"`).
#' @param var `"tsl"` (Taylor linearisation, the default), `"brr"`
#'   (balanced repeated replication) or `"jkn"` (the stratified
#'   delete-one jackknife).
#' @param fay Fay's coefficient \eqn{k} for `var = "brr"`: from 0
#'   (included, the default) to 1 (excluded).
#' @param cvmax The largest percent relative standard error of an estimate
#'   not flagged: 30 by default.
#' @param ci `"log"` (the default), `"wald"` or `"bjs"` (BJS's printed limits).
#' @param ygrp The first year of each Year Group and the year after the
#'   last: increasing whole numbers, the last `Inf` for a group without
#'   an end. Default `c(1993, 1997, 2006, 2016, Inf)`.
#' @inheritParams ncvjn
#' @inheritParams svymx
#' @return A data frame with a row per year (or pool) and domain: `year`
#'   (or `pool`, the label of the years), `group` (with `by`), `rate` per
#'   1,000 (or `total` or `incident`), `se`, `lo` and `hi`, `cv` (percent),
#'   `nvic` (the victimisations in the estimate, with their series), `n`
#'   (the interviews), `N` (the estimated population of the domain, the
#'   sum of the weights of its interviews: persons aged 12 or older, or
#'   households; for pooled years the sum over the years, to be divided by
#'   their number for an annual average; the \eqn{\hat N}{N} that
#'   [ncvgvf()] takes for a rate), `df` and `flag`; for `est = "prev"`,
#'   `prev` (percent), `se`, `lo`, `hi`, `cv`, `rse`, `vict` and `sev` (the
#'   number of victims and its standard error), `nvic` (the victims of the
#'   sample), `n`, `N` (the sum of the prevalence weights), `df` and
#'   `flag`. Attribute `"unmatched"`, the
#'   victimisations of the type with no interview of positive weight to
#'   carry them (left out); attribute `"note"`, when a year lacks the
#'   design variables, the text of the warning that names it.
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
#'   Rust, K. F. and Rao, J. N. K. (1996). Variance estimation for complex
#'   surveys using replication techniques. *Statistical Methods in Medical
#'   Research*, 5(3), 283-310. \doi{10.1177/096228029600500305}
#'
#'   Berg, E. and Tapp, S. N. (2024). *A New Measure of Prevalence for the
#'   National Crime Victimization Survey*. NCJ 307554. Bureau of Justice
#'   Statistics, Washington, DC.
#'
#'   Berzofsky, M., Zimmer, S. and Krebs, C. (2024). *National Crime
#'   Victimization Survey: Prevalence Estimation Methods*. NCJ 308745. RTI
#'   International, for the Bureau of Justice Statistics, Washington, DC.
#'   \doi{10.21428/cb6ab371.8c56e13f}
#'
#'   Bureau of Justice Statistics (2017). *National Crime Victimization
#'   Survey, 2016: Technical Documentation*. NCJ 251442. Washington, DC.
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' # the percentage of persons victimised, and the method before 2023
#' ncvrt(inc, pop, "violent", est = "prev", year = 2010)
#' ncvrt(inc, pop, "violent", est = "prev", year = 2010, prev = "old")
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
  est = c("rate", "total", "prev", "incident"),
  pool = NULL,
  var = c("tsl", "brr", "jkn"),
  fay = 0,
  cvmax = 30,
  ci = c("log", "wald", "bjs"),
  ygrp = c(1993, 1997, 2006, 2016, Inf),
  prev = c("ovam", "old", "oiam"),
  tis = NULL
) {
  fn <- "ncvrt"
  o <- .ncvopt(fn, level, fay, cvmax, ygrp)
  o$kind <- .ckmarg("est", fn)
  o$var <- .ckmarg("var", fn)
  o$ci <- .ckmarg("ci", fn)
  o$prev <- .ckmarg("prev", fn)
  d <- .ncvdat(inc, pop, type, by, abroad, cap, fn,
               opt = .ncvpo(o$kind, o$prev, tis, fn))
  .ncvrun(d, .ncvset(d, year, pool, fn), o, fn)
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
#' whose `chr` is another code counts in the denominator only. One whose
#' `chr` is missing (no code: `NA`, or text that is not a labelled value)
#' does too with `na = "denominator"`, the default, which gives the
#' percentages of BJS's bulletins (of all victimisations of the type);
#' `na = "drop"` leaves it out of the denominator as well, and of `nvic`,
#' the listwise deletion of the worked examples of the guide's appendix F
#' (a Stata `subpop` on the non-missing values): the two differ in the
#' third digit where few values are missing. A residue code of the file
#' (8 or 9, say) is a code, not a missing value: recode it to `NA` first
#' to leave it out.
#' As for [ncvrt()], the victimisations are summed onto the interview that
#' reported them, \eqn{y_i} those with the characteristic and \eqn{x_i}
#' all of the type, so that the person or household file gives every
#' first-stage unit (the guide's dummy records, its section 2.1); the
#' linearised values of the ratio are \eqn{z_i = (y_i - \hat p x_i) /
#' \sum_D x_i}{z_i = (y_i - p x_i) / sum_D x} in the domain and 0 outside
#' it, and their Taylor variance is that of [ncvrt()] (Williams et al.
#' 2015, section 2.2.2), here by [svymx()]. `var = "brr"`, `var = "jkn"`
#' (a replicate that keeps none of a domain's victimisations gives `NaN`
#' there too), `pool` and the
#' Year Groups `ygrp` are those of [ncvrt()]. With `fay = 0` a
#' half-sample that keeps none of a small domain's victimisations has no
#' percentage, and the standard error is then `NaN`: Fay's coefficient
#' above 0 keeps every unit in every half-sample, the reason BJS uses it
#' for rare outcomes (Tapp and Coen 2025, Methodology). A year whose
#' interviews lack `V2117` or `V2118` (2016, and part of 1993) has its
#' percentage without a standard error, with a warning, as in [ncvrt()].
#'
#' The interval is the logit-transform interval of Williams et al. (2015,
#' section 4.1): with \eqn{s} the standard error of \eqn{\hat p}{phat}, \eqn{z =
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
#' `rse` above `cvmax` or not defined (a percentage of 100, or of a
#' domain without a victimisation), or with 10 or fewer victimisations in
#' the denominator counted with their series (`nvic`): the rule of
#' Williams et al. (2015, section 3.4 and exhibit 5) and the guide
#' (section 4.2) with `cvmax = 30`. A percentage of 0 has no relative
#' standard error and is not flagged for it: `zero` marks it instead, the
#' "rounds to zero" column of the guide's table F-2 (Shook-Sa, Couzens and
#' Berzofsky 2015, appendix F, example 8B), an estimate the guide says
#' should not be displayed (BJS prints a dash, its section 4). Only an
#' estimate of exactly 0 is marked: whether a small one rounds to 0
#' depends on the digits of the table that shows it. `cv` is the
#' plain percent relative standard error of \eqn{P}, which these sources
#' set aside for percentages because it grows without bound near 0. A
#' domain without a victimisation of the type has no percentage: its row
#' holds `NaN` and is flagged.
#'
#' `est = "incident"` gives the percentage of incidents instead, each
#' victimisation weighted by its incident weight (`SERIES_IWEIGHT`, see
#' [ncvrt()]): the percentages of incidents by the characteristics of the
#' offenders, say, of BJS's bulletins (Tapp and Coen 2025, table 11).
#'
#' With `val = NULL` the percentages of a year and domain are those of one
#' distribution: with `na = "drop"` they sum to 100, with `na =
#' "denominator"` to 100 less the share of the victimisations without a
#' code. Each has its own standard error; a code that no victimisation of
#' a domain carries has 0 there.
#'
#' Notation, algorithm and assumptions: those of [ncvrt()], with the
#' ratio \eqn{\hat p}{p} linearised as \eqn{z_i = (y_i - \hat p x_i) /
#' X}{z_i = (y_i - p x_i) / X}, \eqn{x_i} the victimisations of the type
#' of interview \eqn{i} and \eqn{X} their total; a missing code is
#' assumed missing at random within the domain under `na = "drop"`.
#'
#' Errors: those of [ncvrt()]; `chr` not one piece of text or not a column
#' of `inc`; `val` not numbers; with `val = NULL`, no code of `chr` in
#' the victimisations of the type.
#'
#' @param chr The name of the column of `inc` that holds the
#'   characteristic (`"V4399"`, reported to the police, say).
#' @param val The codes of `chr` that have the characteristic: numbers (a
#'   labelled value `"(1) Yes"` is read as its code). `NULL` (or `"all"`,
#'   the form the command line and the other languages take) gives the
#'   whole distribution: the percentage of each code found in the
#'   victimisations of the type, one after the other. 1 by default.
#' @param est `"vic"` (the default), percentages of victimisations, or
#'   `"incident"`, percentages of incidents.
#' @param na `"denominator"` (the default): a victimisation whose `chr`
#'   is missing stays in the denominator; `"drop"`: it is left out.
#' @inheritParams ncvrt
#' @return A data frame with a row per year (or pool) and domain (and,
#'   with `val = NULL`, per code, in the column `val` after the year):
#'   `year` (or `pool`), `group` (with `by`), `pc` (percent), `se`, `lo`,
#'   `hi`,
#'   `cv`, `rse`, `nvic` (the victimisations of the denominator, with
#'   their series), `df`, `flag` and `zero` (a percentage of 0); attribute
#'   `"unmatched"` as for [ncvrt()].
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' # every code of the column in one call
#' ncvpc(inc, pop, "V4399", val = NULL)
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
  var = c("tsl", "brr", "jkn"),
  fay = 0,
  cvmax = 30,
  ygrp = c(1993, 1997, 2006, 2016, Inf),
  est = c("vic", "incident"),
  na = c("denominator", "drop")
) {
  fn <- "ncvpc"
  o <- .ncvopt(fn, level, fay, cvmax, ygrp)
  o$kind <- "pc"
  o$var <- .ckmarg("var", fn)
  est <- .ckmarg("est", fn)
  na <- .ckmarg("na", fn)
  .pnltxt(chr, "chr", fn)
  all <- is.null(val) || identical(val, "all")
  val <- if (!all) .cknum(val, "val", fn, scalar = FALSE)
  d <- .ncvdat(inc, pop, type, by, abroad, cap, fn, chr, val,
               list(ie = est == "incident", na = na))
  us <- .ncvset(d, year, pool, fn)
  if (!all) {
    return(.ncvrun(d, us, o, fn))
  }
  cd <- sort(unique(d[["ic"]][!is.na(d[["ii"]]) & !is.na(d[["ic"]])]))
  if (!length(cd)) {
    .ckstop(fn, "column %s of `inc` holds no code in the victimisations %s",
            chr, "of the type")
  }
  .ncvrun(d, us, o, fn, cd)
}

#' Test of the difference between two NCVS estimates
#'
#' Whether two victimisation rates, totals, prevalences, numbers of
#' incidents or percentages of the National Crime Victimization Survey
#' differ: two
#' years, two poolings of years, or two groups of victims in the same
#' years, with the covariance of the two estimates taken from the design.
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
#' `est = "prev"` compares two prevalences (percent), the domains of one
#' linearisation with the prevalence weights of `prev` built year by year
#' (see [ncvrt()]), as BJS's bulletins test the prevalence of one year
#' against another ("significantly different from", Tapp and Coen 2025,
#' figure 3); `est = "incident"` two numbers of incidents. `est = "pc"`
#' compares two percentages of [ncvpc()] (the victimisations of the type
#' whose `chr` is among `val`, with its `na`): the two ratios are domains
#' of the same linearisation, \eqn{z_i = (y_i - \hat p x_i) / \sum
#' x_i}{z_i = (y_i - p x_i) / sum x} within each, so that the covariance
#' of two years of one Year Group is in the standard error of the
#' difference; a percentage of a domain without a victimisation of the
#' type has no test, a row of `NaN`.
#'
#' The degrees of freedom of the design (first-stage units less strata)
#' are counted on the interviews of the years compared. A program that
#' first deletes the records with a missing value (Stata's listwise
#' deletion, in the guide's appendix F) may count fewer units and so
#' other degrees of freedom; the normal test of this page does not use
#' them.
#'
#' Notation, algorithm and assumptions: the two estimates and their
#' difference are linearised on one file of the interviews of both
#' periods (or groups), so their covariance through shared first-stage
#' units enters \eqn{\mathrm{Var}(\hat\theta_a - \hat\theta_b)}{Var(a - b)};
#' one pass, no iteration; the z test is asymptotic and assumes the
#' design of [ncvrt()].
#'
#' Errors: those of [ncvrt()]; `a` or `b` not whole numbers; `grp` without
#' `by`, or not one or two labels; `a` and `b` sharing a year for the same
#' group (an estimate compared with itself); an estimate without an
#' interview of positive weight; a year whose interviews lack `V2117` or
#' `V2118` (2016, and part of 1993: there is no standard error to test
#' with).
#'
#' @param a,b The years of the two estimates: one year each, or the years
#'   pooled for each.
#' @param grp `NULL`, or with `by` the group compared (one label) or the
#'   groups of `a` and of `b` (two labels).
#' @param est `"rate"` (the default), `"total"`, `"prev"`, `"incident"`
#'   or `"pc"`, the percentage with the characteristic `chr`.
#' @param chr,val,na For `est = "pc"`, the column of `inc`, its codes
#'   and the treatment of missing ones, as in [ncvpc()].
#' @param var `"tsl"` (the default), the Taylor variance of the
#'   difference, or `"jkn"`, the stratified delete-one jackknife of
#'   [ncvrt()]: the difference is computed again in each replicate, so
#'   the covariance of the two estimates is in it.
#' @inheritParams ncvrt
#' @return A data frame with a row per comparison: `a` and `b` (the labels
#'   of the years), `ga` and `gb` (the groups, with `by`), `ea` and `eb`
#'   (the rates per 1,000, totals, prevalences or percentages in percent
#'   or numbers of incidents), `sea` and `seb` (their standard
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' ncvdf(inc, pop, 2004, 2011, est = "prev")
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
  est = c("rate", "total", "prev", "incident", "pc"),
  abroad = FALSE,
  cap = 10,
  ygrp = c(1993, 1997, 2006, 2016, Inf),
  prev = c("ovam", "old", "oiam"),
  tis = NULL,
  var = c("tsl", "jkn"),
  chr = NULL,
  val = 1,
  na = c("denominator", "drop")
) {
  fn <- "ncvdf"
  kind <- .ckmarg("est", fn)
  prev <- .ckmarg("prev", fn)
  o <- list(kind = kind, prev = prev, var = .ckmarg("var", fn),
            na = .ckmarg("na", fn))
  ygrp <- .ncvyg(ygrp, fn)
  a <- sort(unique(.cknum(a, "a", fn, scalar = FALSE, whole = TRUE)))
  b <- sort(unique(.cknum(b, "b", fn, scalar = FALSE, whole = TRUE)))
  .ncvdfg(grp, by, fn)
  d <- .ncvdfd(inc, pop, type, by, abroad, cap, o, tis, chr, val, fn)
  ys <- sort(union(a, b))
  s <- d$yr %in% ys
  .ncvtwo(sum(s), .ncvlab(ys), fn)
  .ncvnds(d, s, fn)
  st <- .ncvst(d, s, ys, ygrp, fn)
  prs <- .ncvprs(d$g[s], grp, by)
  same <- vapply(prs, function(p) identical(p[[1L]], p[[2L]]), NA)
  if (length(intersect(a, b)) && any(same)) {
    .ckstop(fn, "`a` and `b` share years of the same group")
  }
  w <- d[["w"]][s]
  if (kind == "prev") {
    .ncvpck(d, which(s), fn)
    w <- .ncvpwf(d, which(s), prev, fn)
  }
  y <- switch(kind, prev = as.numeric(d[["pv"]][s]), pc = d[["va"]][s] / w,
              d[["vw"]][s] / w)
  r <- lapply(prs, function(p) {
    .ncvdf1(d, s, st, a, b, p, o, y, w, fn)
  })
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
#' \eqn{V} is negative, as a negative \eqn{a} makes it for a very large
#' total.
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
#' `level = 0.95`), `ci = "wald"` is \eqn{\hat\theta \pm q \sqrt{V}}{theta +/- q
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
#' The parameters and the correlations are published by year, and those
#' of 1993 to 2014 are bundled: with `year` (and `set`), `a`, `b` and `c`
#' not given are those of the year and parameter set, and with `crime`,
#' `rhoy` and `rho` not given are the 2-year correlations of the type of
#' crime: for a pooled estimate that of its two most recent years; for
#' the test of two single years, that of the two years, 0 for one year
#' (two domains) and for years three or more apart, and for two years two
#' apart 0 unless the table has the pair (the guide sets it to 0, the
#' 2016 documentation prints those of 2012-2014 and 2013-2015); for two
#' pooled estimates 0 (the guide's example 4). A correlation that is
#' needed and not bundled is refused, as is a year without bundled
#' parameters: those of the years from 2015 on are printed in the
#' codebook of each year's file (ICPSR, National Archive of Criminal
#' Justice Data) and must be given. Given values always win.
#'
#' `table = TRUE` returns the bundled tables: `par`, a row per year and
#' set, `year`, `set` (`"person"`, `"pdom"`, `"property"` and `"propdom"`,
#' the overall and domain parameters of personal and of property crimes,
#' sets 1 to 4 of the sources), `a`, `b` and `c`; and `rho`, a row per type
#' of crime (`crime`) and a column per pair of years (`"2011-2012"`). The
#' parameters 1993-2014 are those of appendix B of Couzens et al.
#' (identical, for 1993 to 2012, to appendix B.4 of Shook-Sa, Couzens and
#' Berzofsky 2015); the correlations of consecutive years 1993-2014 those
#' of its appendix C, tables C-1 to C-4; those of 2014-2015, 2012-2014 and
#' 2013-2015 those of appendix G of the 2016 technical documentation (BJS
#' 2017, NCJ 251442, whose 2013-2014 column matches table C-2 and C-4).
#' The rows of `rho`, in the order of the tables: `personal`, `violent`,
#' `vcomp` and `vatt` (completed and attempted violence), `rsa`, `rape`,
#' `rapec`, `rapea`, `sexasl`, `robbery`, `robc`, `robci`, `robcn`,
#' `roba`, `robai`, `roban` (completed or attempted, with or without
#' injury), `assault`, `aggasl`, `aggci`, `agga`, `smpasl`, `smpci`,
#' `smpa`, `ptheft` (purse snatching or pocket picking), `ptc`, `pta`;
#' `property`, `burglary`, `burc`, `burf`, `buru`, `bura` (completed,
#' forcible entry, unlawful entry, attempted), `mvt`, `mvtc`, `mvta`,
#' `theft`, `thc`, `th50`, `th249`, `th250`, `thna` (completed thefts by
#' value), `tha`. They are works of the United States government,
#' transcribed by the script `dev/ncvgvf.R` of the source repository and
#' stored in the package's `presets` folder (`gvf.tsv`, `gvfrho.tsv`).
#'
#' Notation, algorithm and assumptions: \eqn{x} the estimate, \eqn{a,
#' b, c} the parameters, closed forms (the interval and test as above).
#' A generalised variance function assumes the estimate's relative
#' variance follows the fitted curve of the year's estimates; it is a
#' smoothed approximation, not the design variance of this estimate.
#'
#' Errors: `b` or `c` not given without `year`; `x` not numbers of 0 or
#' more, a
#' percentage above 100 or a rate above `np`; `n` missing for a
#' percentage or a rate, or not positive; `a`, `b` or `c` not one value
#' (or one vector of years) per estimate, or the vectors of an estimate
#' of different lengths; `rhoy` or `rho` outside -1 to 1; `level` not
#' strictly between 0 and 1; `test = TRUE` without exactly two
#' estimates; `year` not whole numbers (or a list of them) one per
#' estimate, `set` missing or not one of its four names, `crime` not a
#' row of the table, a year or a correlation not bundled.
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
#' @param level The confidence level of the interval. Default 0.95.
#' @param ci `"log"` (the default) or `"wald"`.
#' @param year `NULL`, or the collection year of each estimate (one for
#'   all), a list of the years of each pooled estimate: the year of the
#'   bundled parameters and correlations.
#' @param set With `year`, the parameter set of each estimate (or one for
#'   all): `"person"`, `"pdom"`, `"property"` or `"propdom"`.
#' @param crime With `year`, the type of crime of the correlations: a row
#'   of the `rho` table (`"violent"`, `"burglary"`).
#' @param table `TRUE` to return the bundled tables.
#' @return With `table = TRUE`, a list of two data frames, `par` and `rho`.
#'   With `test = FALSE`, a data frame with a row per estimate:
#'   `est`, `a`, `b` and `c` (the parameters used, pooled for a pooled
#'   estimate), `se`, `lo`, `hi` and `cv`. With `test = TRUE`, one row:
#'   `ea`, `sea`, `eb`, `seb`, `diff` (the first less the second), `se`
#'   (its standard error), `z` and `p`.
#' @references
#'   Couzens, G. L., Shook-Sa, B., Lee, P. and Berzofsky, M. (2015).
#'   *Users' Guide to the National Crime Victimization Survey (NCVS)
#'   Generalized Variance Functions*. NCJ 249479. RTI International, for
#'   the Bureau of Justice Statistics, Washington, DC. Appendices B (GVF
#'   parameters, 1993-2014) and C (2-year correlations, 1993-2014, tables
#'   C-1 to C-4).
#'
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC. Appendix B.4.
#'
#'   Bureau of Justice Statistics (2017). *National Crime Victimization
#'   Survey, 2016: Technical Documentation*. NCJ 251442. Washington, DC.
#'   Appendices F and G.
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
#' # the same from the bundled tables
#' ncvgvf(6842593, year = 2012, set = "person")
#' ncvgvf(c(5812523, 6842593), year = 2011:2012, set = "person",
#'        crime = "violent", test = TRUE)
#' ncvgvf(10554559, year = list(2010:2012), set = "property",
#'        crime = "burglary")
#' head(ncvgvf(table = TRUE)$par)
#' @export
ncvgvf <- function(
  x,
  n = NULL,
  a = NULL,
  b = NULL,
  c = NULL,
  est = c("total", "pc", "rate"),
  np = 1000,
  rhoy = NULL,
  test = FALSE,
  rho = NULL,
  level = 0.95,
  ci = c("log", "wald"),
  year = NULL,
  set = NULL,
  crime = NULL,
  table = FALSE
) {
  fn <- "ncvgvf"
  if (.ckflag(table, "table", fn)) {
    return(.ncvgtab())
  }
  .ncvgbc(year, b, c, fn)
  kind <- .ckmarg("est", fn)
  ci <- .ckmarg("ci", fn)
  test <- .ckflag(test, "test", fn)
  x <- .cknum(x, "x", fn, scalar = FALSE, min = 0)
  k <- length(x)
  np <- .cknum(np, "np", fn, positive = TRUE)
  if (kind != "total") n <- .ncvgn(x, n, kind, np, fn)
  g <- .ncvgabc(year, set, crime, k, test, list(a = a, b = b, c = c), rhoy,
                rho, fn)
  r <- .ncvgck(g$rhoy, g$rho, level, test, k, fn)
  rhoy <- r$rhoy
  rho <- r$rho
  level <- r$level
  p <- .ncvgpar(g$abc, k, rhoy, fn)
  v <- .ncvgv(kind, x, n, p, np)
  se <- rep(NaN, k)
  se[v >= 0] <- sqrt(v[v >= 0])
  if (test) return(.ncvgt(x, v, se, rho))
  q <- stats::qnorm(0.5 + level / 2)
  iv <- .ncvgiv(x, se, q, ci, kind)
  cv <- rep(NA_real_, k)
  cv[x != 0] <- 100 * se[x != 0] / x[x != 0]
  data.frame(est = x, a = p$a, b = p$b, c = p$c, se = se, lo = iv$lo,
             hi = iv$hi, cv = cv)
}

#' NCVS estimates for states and other areas, with BJS's evaluation criteria
#'
#' Victimisation rates, totals or percentages of the National Crime
#' Victimization Survey (NCVS) for each area of a column of the caller's
#' file (a state, or any other area), pooled over years, with Taylor
#' standard errors, the evaluation criteria of the Bureau of Justice
#' Statistics (BJS) for state-level estimates, a verdict per area, the
#' mitigation the guide recommends, and the tests of differences between
#' areas and over time: the method of the guide of Moore and Berzofsky
#' (2023), which accompanies *Criminal Victimization in the 22 Largest
#' States, 2017-2019* (Kena and Morgan 2023).
#'
#' State identifiers are not on the NCVS public-use files: the guide's
#' analyses run on the restricted-use files, at the Census Bureau or in a
#' Census Research Data Center, under its disclosure review (Moore and
#' Berzofsky 2023, section 1, p. 4 and table 1). `ncvst()` works on any
#' area column `by` of `pop`: the state of a restricted-use file, or an
#' area the user's own file carries. The guide's rules for states are: the
#' 22 states of the sample boost only (direct estimates for other states,
#' and for areas within states, are not recommended), years from 2017 on
#' (2016 not used), and at least 3 years pooled (introduction, pp. 1-2;
#' section 1, pp. 3-4; table 1). `ncvst()` does not refuse other areas or
#' years; `ny` gives the years of each estimate. The column names are those
#' of the public files as [ncvrt()] reads them; table D.1 to D.3 of the
#' guide (appendix D, pp. 42-45) gives the restricted-use names:
#' `UCF_PSEUDOSTR` and `UCF_HALFSAMPCD` are `V2117` and `V2118`, and
#' `HHWEIGHT` and `PERSONWEIGHT` divided by 2 are `WGTHHCY` and `WGTPERCY`
#' (section 4.1, pp. 12-13): give the halved weights.
#'
#' **Estimates** (section 4). With \eqn{w_i} the collection-year weight of
#' person or household interview \eqn{i} (`WGTPERCY` or `WGTHHCY`),
#' \eqn{v_l} the series-adjusted victimisation weight of victimisation
#' \eqn{l} (`WGTVICCY` times its series count, see [ncvjn()]), \eqn{A} the
#' interviews of area \eqn{a} in the years pooled, \eqn{n_Y} the number of
#' years pooled, \eqn{L_A} the victimisations of the type (in the United
#' States, unless `abroad`) reported in them and \eqn{K_A} those of them
#' with the characteristic `chr`, the rate per 1,000 (section 4.3, steps 1
#' to 5, pp. 14-17), the annual average number of victimisations (section
#' 4.4, p. 17) and the percentage (section 4.5, pp. 19-21) are
#' \deqn{R_a = 1000 \frac{\sum_{l \in L_A} v_l}{\sum_{i \in A} w_i},
#'   \qquad T_a = \frac{1}{n_Y} \sum_{l \in L_A} v_l, \qquad P_a = 100
#'   \frac{\sum_{l \in K_A} v_l}{\sum_{l \in L_A} v_l}.}{R_a = 1000 sum_L v
#'   / sum_A w, T_a = sum_L v / n_Y, P_a = 100 sum_K v / sum_L v.}
#' The rate is the guide's mean of the analysis variable \eqn{1000 y_i /
#' w_i}{1000 y_i / w_i} with weight \eqn{w_i}, \eqn{y_i} the victimisations
#' of interview \eqn{i} times their victimisation weight (the victimisation
#' adjustment factor of step 4; the guide carries one victimisation weight
#' per interview, as the files do). The variance is the Taylor
#' linearisation the guide uses (section 4.2, p. 14): with \eqn{z_i} the
#' linearised values of the estimate (0 outside the area), \eqn{Z_{hj}}{Z_hj}
#' their sum in first-stage unit \eqn{j} of stratum \eqn{h} and \eqn{\bar
#' Z_h}{Zbar_h} their mean over its \eqn{n_h} units,
#' \deqn{\widehat V = \sum_h \frac{n_h}{n_h - 1} \sum_{j = 1}^{n_h} (Z_{hj}
#'   - \bar Z_h)^2,}{V = sum_h n_h / (n_h - 1) sum_j (Z_hj - Zbar_h)^2,}
#' the area a domain of the whole sample of the years (the guide's `domain`
#' statement), [svymx()] computing it as for [ncvrt()]. The strata are
#' `V2117` and the first-stage units `V2118` as they are in the years
#' pooled (the guide's `strata PSEUDOSTRATA; cluster HALFSAMPLE;`, section
#' 4.3.1, step 5, p. 16); with `ygrp` they are the Year Groups' strata of
#' [ncvrt()] instead. The guide adds a dummy record of positive weight for
#' each first-stage unit to the incident file for totals and percentages
#' (sections 4.4 and 4.5, steps 2 and 3) so that a unit without a
#' victimisation of the type stays in the variance; here the person or
#' household file supplies every unit, as in [ncvrt()], and the result is
#' the same.
#'
#' How this differs from [ncvrt()] with `by`, which gives the same rates
#' and percentages and the same standard errors where the rules coincide
#' (one year, or years of one Year Group): the guide's strata are the
#' pseudo-strata of the years pooled with no Year Group (section 4.3.1),
#' where [ncvrt()] takes the years from 2016 on as one Year Group; a total is
#' the annual average, the series-adjusted weight divided by the number of
#' years (section 4.4, p. 17), where [ncvrt()] gives the total over the
#' years; the relative standard error is \eqn{100 s / \hat\theta}{100 s /
#' theta} for every kind of estimate (section 2.5), where [ncvpc()] flags a
#' percentage by that of its log; the flags are those of section 2 below,
#' not the bound of 30 of the direct-variance guide; and the tests use
#' Student's t on the design's degrees of freedom, as the guide's
#' `diffmeans` does, where [ncvdf()] uses the normal.
#'
#' **Evaluation criteria** (section 2, pp. 5-9, summarised in its table 2),
#' each reported per area, `NA` when what it needs is not given (then the
#' criterion is not assessed, never guessed):
#'
#' - 2.1 coverage (pp. 5-6): from `cov`, a row per area and critical
#'   subdomain with \eqn{W}, the sum of the NCVS weights of the subdomain
#'   in the area and years (`wt`), and \eqn{N}, the population control of a
#'   gold-standard source such as the American Community Survey (`ctl`),
#'   the coverage ratio is \eqn{c = W / N}. The guide summarises it on the
#'   scale of its tables A.1 and A.2 (p. 30): -3 below 0.5, -2 from 0.5 to
#'   below 0.75, -1 from 0.75 to below 0.90, 0 from 0.90 to 1.1, 1 above 1.1
#'   to 1.25, 2 above 1.25 to 1.5, 3 above 1.5. A subdomain is flagged when
#'   its code is not 0, a ratio outside 0.90 to 1.1 (the guide's "coverage
#'   ratios are near 1", and "undercoverage by more than 10%", p. 6).
#' - 2.2 response rates (pp. 6-7): from `rsp`, a row per area, characteristic
#'   `var` and level `lvl` with the eligible sample \eqn{e} (`elig`) and the
#'   respondents \eqn{r} (`resp`), the response rate is \eqn{100 r / e},
#'   on the scale of tables A.3 and A.4 (p. 32): 1 below 50%, 2 from 50 to
#'   below 60, 3 from 60 to below 70, 4 from 70 to below 80, 5 from 80. It
#'   is flagged below `rrmin`, 70 by default: the guide finds rates "70% or
#'   higher for most states and subdomains" and asks for caution with low
#'   ones, without a bound of its own. Person-level rates within responding
#'   households understate the overall rate, the product of the household
#'   and person rates (p. 6): give the counts that fit the analysis.
#' - 2.3 relative bias (p. 7): within area and `var`, with \eqn{p_r = 100
#'   r_k / \sum_k r_k}{p_r = 100 r_k / sum r} the percentage of the
#'   respondents and \eqn{p_s = 100 e_k / \sum_k e_k}{p_s = 100 e_k / sum e}
#'   that of the sample at level \eqn{k},
#'   \deqn{\mathrm{RB} = 100 \frac{p_r - p_s}{p_s},}{RB = 100 (p_r - p_s) /
#'   p_s,}
#'   the guide's comparison of the respondents with the overall sample (its
#'   example: 48% of respondents and 50% of the sample male give -4%); the
#'   levels of a `var` must partition the sample. The guide gives no bound:
#'   it is flagged at \eqn{|\mathrm{RB}| >}{|RB| >} `rbmax` only when
#'   `rbmax` is given, and is otherwise not assessed (its values are still
#'   reported).
#' - 2.4 unweighted sample size (p. 7): `small` when the estimate rests on
#'   `nmin` or fewer sample cases, 10 by default (BJS's convention), 15
#'   within a Census Research Data Center because of its rounding rules.
#'   The sample cases are the victimisations of the estimate (of the
#'   denominator for a percentage) with their series counts, as the
#'   direct-variance guide counts them (Shook-Sa, Couzens and Berzofsky
#'   2015, section 4; the state guide does not define them).
#' - 2.5 standard error and relative standard error (pp. 7-8): `cv`, \eqn{100
#'   s / \hat\theta}{100 s / theta}, and `hirse` when it is `cvmax` or more,
#'   50 by default ("an RSE of 50% or greater", p. 8; the Census Bureau
#'   flags 30% or more, and 10 or 30 may be used), or not defined (an
#'   estimate of 0).
#' - 2.6 outliers (pp. 8-9): with \eqn{y_i} the series-adjusted victimisation
#'   weights of interview \eqn{i} (one respondent in one reporting period)
#'   in the area, `top` is the largest share of one respondent,
#'   \deqn{\mathrm{top} = 100 \frac{\max_{i \in A} y_i}{\sum_{i \in A} y_i}}{top
#'   = 100 max y / sum y}
#'   (of the victimisations of the type, also for a percentage); `outl` when
#'   it is 20 or more ("flag estimates where one respondent within a
#'   reporting period contributes 20% or more"), and the verdict `"pause"`
#'   at 50 or more ("give pause to presenting an estimate"). The guide's
#'   example, 12 victimisations of weight 1,500 among 60,000, is 30%.
#'
#' **Verdict** (sections 2.7 and 3.1, pp. 9-10). The guide gives no decision
#' table: it asks for "a holistic view". `vrd` takes its words: `"pause"`
#' for an outlier of 50% or more; else `"flag"` (`flag` true) for a small
#' sample, a high RSE or an outlier of 20% or more, the estimates the guide
#' says to flag; else `"caution"` for poor coverage, low response rates or
#' a large relative bias, the cases where it asks the analyst to "exercise
#' caution"; else `"none"`. `asd` lists the criteria assessed, by section.
#' `mit` gives the mitigation strategies of section 3.2 (p. 10) in the order
#' of its table 3 (p. 11): for coverage, response rates and relative bias,
#' collapse subdomains (1) then exclude the state, crime type or subdomain
#' (2), including more years being "unlikely to be effective"; for a small
#' sample, a high RSE and outliers, more years (1), collapse (2), exclude
#' (3). For several issues each strategy takes its best rank among them
#' (ties in the table's order), a reading of the table, which the guide
#' says may change with the goals of the analysis. After a strategy the
#' criteria are evaluated again (p. 10). `ncvst()` applies none of them;
#' the model-based estimates of appendix C (p. 41; Fay 2021) are another
#' method, not applied here.
#'
#' **Tests** (section 5, pp. 22-26), with `test = TRUE`: every pair of areas
#' in each period (section 5.2) and, with several periods, every pair of
#' periods within each area (section 5.3). The difference \eqn{\hat\theta_a
#' - \hat\theta_b}{theta_a - theta_b} has the variance of the linearised
#' values of \eqn{a} less those of \eqn{b},
#' \deqn{\widehat V(\hat\theta_a - \hat\theta_b) = \widehat V(\hat\theta_a)
#'   + \widehat V(\hat\theta_b) - 2 \widehat C(\hat\theta_a,
#'   \hat\theta_b),}{V(a - b) = V(a) + V(b) - 2 C(a, b),}
#' the covariance from the first-stage units the two share (the guide's
#' `diffmeans`). Two areas are two domains of one sample; two periods are
#' compared on the guide's stacked file (section 5.3, step 5): the
#' interviews of each period, those of the years both share included twice,
#' each copy in its period, so that overlapping periods and the panel's
#' repeated interviews give their covariance through the shared units.
#' \eqn{t = (\hat\theta_a - \hat\theta_b) / \sqrt{\widehat V}}{t = (theta_a
#' - theta_b) / sqrt(V)} and \eqn{p = 2 P(T_{d} > |t|)}{p = 2 P(T_d >
#' |t|)} on the design's degrees of freedom \eqn{d} (first-stage units less
#' strata). The guide prescribes no adjustment for multiple comparisons
#' and none is made. A percentage of an area without a victimisation of
#' the type has no test: its row holds `NaN`.
#'
#' The coverage and response tables apply to every period; give one call
#' per period when they differ. Interviews whose area is missing stay in
#' the design and have no row.
#'
#' Notation, algorithm and assumptions: areas \eqn{g} of `by` as domains
#' of [ncvrt()] and [ncvpc()], the criteria computed from their estimates
#' in one pass; the evaluation assumes the national design yields valid
#' area variances (enough first-stage units in the area), which is what
#' the coverage criteria check.
#'
#' Errors: those of [ncvrt()] and [ncvpc()]; a year whose interviews lack
#' `V2117` or `V2118`; `by` missing or no area code;
#' `chr` missing for `est = "pc"`; `cov` or `rsp` not a data frame with
#' their columns, a weight or count not a number, a control or eligible
#' count not positive, more respondents than eligible; `cvmax` not
#' positive, `nmin` or `rbmax` below 0, `rrmin` outside 0 to 100.
#'
#' @param by The name of the column of `pop` holding the area of each
#'   interview (the state on a restricted-use file).
#' @param est `"rate"` (the default), the rate per 1,000; `"total"`, the
#'   annual average number of victimisations; or `"pc"`, the percentage with
#'   the characteristic `chr`.
#' @param chr,val For `est = "pc"`, the column of `inc` and its codes, as in
#'   [ncvpc()].
#' @param pool `NULL` (every year of `pop`, pooled) or the years pooled for
#'   one estimate per area, or a list of them (one period each, named by
#'   the list's names or by their years).
#' @param cvmax The relative standard error (percent) from which an
#'   estimate is flagged: 50 by default.
#' @param nmin An estimate on `nmin` or fewer sample cases is flagged: 10 by
#'   default (15 in a Census Research Data Center).
#' @param ci `"log"` (the default) or `"wald"`, the interval of a rate or
#'   total as in [ncvrt()]; a percentage has the logit interval of
#'   [ncvpc()].
#' @param ygrp `NULL` (the guide's strata, `V2117` as it is) or the Year
#'   Groups of [ncvrt()].
#' @param cov `NULL` or a data frame of the coverage of critical subdomains:
#'   `area`, `sub` (the subdomain), `wt` (the sum of the NCVS weights) and
#'   `ctl` (the population control).
#' @param rsp `NULL` or a data frame of the response of critical subdomains:
#'   `area`, `var` (the characteristic), `lvl` (its level), `elig` (the
#'   eligible sample) and `resp` (the respondents).
#' @param rrmin The response rate (percent) below which a subdomain is
#'   flagged: 70 by default.
#' @param rbmax `NULL` (relative bias not assessed) or the largest absolute
#'   percent relative bias not flagged.
#' @param test `TRUE` to test the differences between areas and periods.
#' @param var `"tsl"` (the default, the guide's linearisation) or
#'   `"jkn"`, the stratified delete-one jackknife of [ncvrt()], for the
#'   standard errors and the tests (the difference again in each replicate
#'   of the stacked file; \eqn{t} and \eqn{p} on the same degrees of
#'   freedom).
#' @inheritParams ncvrt
#' @return A list. `est`, a data frame with a row per period and area:
#'   `pool` (the label of the years), `group` (the area), `rate`, `total`
#'   or `pc`, `se`, `lo`, `hi`, `cv` (the percent RSE), `rse` (for `pc`,
#'   that of [ncvpc()]), `nvic` (the sample cases), `n` (the interviews,
#'   not for `pc`), `df`, `flag` (flagged by 2.4, 2.5 or 2.6), `ny` (the
#'   years pooled), `top` (percent), `cov`, `rr` and `rb` (a flagged
#'   subdomain, `NA` not assessed), `small`, `hirse` and `outl` (the flags
#'   of 2.4 to 2.6), `vrd`, `mit` and `asd`. `cov`, `NULL` or a row per row
#'   of the argument: `area`, `sub`, `wt`, `ctl`, `ratio`, `code` and
#'   `flag`. `rsp`, `NULL` or a row per row of the argument: `area`, `var`,
#'   `lvl`, `elig`, `resp`, `rr` (percent), `code`, `rrf` (flagged), `pr`,
#'   `ps`, `rb` (percent) and `rbf` (flagged, `NA` without `rbmax`). `cmp`,
#'   `NULL` or a row per test: `a` and `b` (the periods), `ga` and `gb`
#'   (the areas), `ea`, `sea`, `eb`, `seb`, `diff`, `se`, `t`, `df` and
#'   `p`. Attribute `"unmatched"` as for [ncvrt()].
#' @references
#'   Moore, A. and Berzofsky, M. (2023). *National Crime Victimization
#'   Survey: State-Level Analysis User's Guide*. NCJ 306142. RTI
#'   International, for the Bureau of Justice Statistics, Washington, DC.
#'   March 2023.
#'
#'   Kena, G. and Morgan, R. E. (2023). *Criminal Victimization in the 22
#'   Largest U.S. States, 2017-2019*. NCJ 305402. Bureau of Justice
#'   Statistics, Washington, DC.
#'
#'   Shook-Sa, B., Couzens, G. L. and Berzofsky, M. (2015). *User's Guide
#'   to National Crime Victimization Survey (NCVS) Direct Variance
#'   Estimation*. NCJ 249474. Bureau of Justice Statistics, Washington,
#'   DC.
#'
#'   Moore, A., Zimmer, S., Berzofsky, M., Trotta, M. and Krebs, C. (2023).
#'   *National Crime Victimization Survey: Validation of State-Level
#'   Estimates*. NCJ 305403. RTI International.
#'
#'   Fay, R. E. (2021). *Constructing and Disseminating Small Area
#'   Estimates from the National Crime Victimization Survey, 2007-2018*.
#'   NCJ 300603. Westat, Rockville, MD, for the Bureau of Justice
#'   Statistics, Washington, DC.
#' @seealso [ncvrt()], [ncvpc()] and [ncvdf()] for national estimates and
#'   tests; [ncvplt()] draws `est` over the periods, the flagged ones
#'   marked.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(4)
#' np <- 720
#' pop <- data.frame(
#'   IDPER = sprintf("p%03d", seq_len(np)), IDHH = sprintf("h%03d",
#'   seq_len(np)), YEARQ = rep(2017:2019 + 0.1, each = np / 3),
#'   WGTPERCY = runif(np, 800, 1600), V2117 = rep(1:6, length.out = np),
#'   V2118 = rep(1:2, each = 6, length.out = np),
#'   AREA = rep(c("A", "B", "C"), each = 12, length.out = np)
#' )
#' v <- sample(np, 90)
#' inc <- data.frame(
#'   IDPER = pop$IDPER[v], IDHH = pop$IDHH[v], YEARQ = pop$YEARQ[v],
#'   WGTVICCY = 2 * pop$WGTPERCY[v], V4016 = 1, V4017 = 1, V4018 = NA,
#'   V4019 = NA, V4529 = sample(1:20, 90, TRUE), V4022 = 3
#' )
#' # the three years pooled, one rate per area, with the criteria
#' r <- ncvst(inc, pop, "AREA")
#' r$est[, c("group", "rate", "se", "cv", "nvic", "top", "vrd", "mit")]
#' # with the coverage and response of two subdomains, and the tests
#' cov <- data.frame(area = c("A", "A", "B"), sub = c("male", "female",
#'                   "male"), wt = c(95, 120, 99), ctl = 100)
#' rsp <- data.frame(area = "A", var = "sex", lvl = c("male", "female"),
#'                   elig = c(50, 50), resp = c(30, 40))
#' r <- ncvst(inc, pop, "AREA", cov = cov, rsp = rsp, rbmax = 10,
#'            test = TRUE)
#' r$est[, c("group", "cov", "rr", "rb", "vrd", "mit", "asd")]
#' r$rsp
#' r$cmp
#' # 2017-2018 against 2018-2019 within each area, on the stacked file
#' ncvst(inc, pop, "AREA", pool = list(2017:2018, 2018:2019),
#'       test = TRUE)$cmp
#' @export
ncvst <- function(
  inc,
  pop,
  by = NULL,
  type = "violent",
  est = c("rate", "total", "pc"),
  chr = NULL,
  val = 1,
  pool = NULL,
  abroad = FALSE,
  cap = 10,
  level = 0.95,
  cvmax = 50,
  nmin = 10,
  ci = c("log", "wald"),
  ygrp = NULL,
  cov = NULL,
  rsp = NULL,
  rrmin = 70,
  rbmax = NULL,
  test = FALSE,
  var = c("tsl", "jkn")
) {
  fn <- "ncvst"
  if (is.null(by)) {
    .ckstop(fn, "`by` must name the area column of `pop`")
  }
  .pnltxt(by, "by", fn)
  kind <- .ckmarg("est", fn)
  ci <- .ckmarg("ci", fn)
  o <- .ncvsop(fn, kind, ci, level, cvmax, nmin, rrmin, rbmax, ygrp)
  o[["var"]] <- .ckmarg("var", fn)
  test <- .ckflag(test, "test", fn)
  if (o[["kind"]] == "pc") {
    if (is.null(chr)) .ckstop(fn, "`chr` is needed for est = \"pc\"")
    .pnltxt(chr, "chr", fn)
    val <- .cknum(val, "val", fn, scalar = FALSE)
  } else {
    chr <- NULL
  }
  cv <- .ncvcov(cov, fn)
  rs <- .ncvrsp(rsp, o, fn)
  d <- .ncvdat(inc, pop, type, by, abroad, cap, fn, chr, val)
  if (all(d[["g"]] == "(missing)")) {
    .ckstop(fn, "`by` holds no area code in the interviews of `pop`")
  }
  if (is.null(pool)) pool <- sort(unique(d[["yr"]]))
  us <- .ncvset(d, NULL, pool, fn)
  e <- do.call(rbind, lapply(us, function(u) .ncvsa(d, u, o, fn)))
  row.names(e) <- NULL
  tt <- if (test) .ncvstt(d, us, o, fn)
  structure(list(est = .ncvjdg(e, cv, rs, o), cov = cv, rsp = rs, cmp = tt),
            unmatched = d[["out"]])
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
#' in the key. A result of [ncvst()] draws its `est`: each area over the
#' periods, flagged by the criteria of the state-level guide.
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
#' Outside R (the command line, Python, Go, Rust, Java, JavaScript)
#' `ncvplt()` returns the rows drawn, and `plotsvg("ncvplt", args)` draws
#' them as an SVG document with the package's style, the intervals as
#' bands.
#'
#' What is drawn. `"trend"`: horizontal axis the year (or the pool of
#' years, labelled "Years"); vertical axis the estimate in the unit of the
#' first of the columns `rate` (per 1,000), `total` (victimizations), `pc`
#' (percent of victimizations), `prev` (percent victimized) or `incident`
#' (incidents) that `x` has; one line with points per group (`series`),
#' the groups offset sideways by 0.06 of a year so their intervals do not
#' overlap; each interval a vertical segment from `lo` to `hi`, drawn only
#' where both are finite; the key at the top right when there are groups
#' or flags. `"cmp"`: one point per row, `x`'s value horizontally and
#' `y`'s vertically, both percent relative standard errors (from 0 to the
#' largest) or both p-values (from 0 to 1), with the dashed line
#' \eqn{y = x}{y = x}; no key.
#'
#' The plot draws with the package's style ([plotopt()], [blpal()]):
#' groups differ in colour, line type and point shape; the graphics
#' parameters are restored on exit.
#'
#' Errors: `x` (or `y`) not a result of these functions with the columns
#' the plot needs; `y` missing for `type = "cmp"`, or with other rows than
#' `x`; those of the style options.
#'
#' @param x A result of [ncvrt()], [ncvpc()] or [ncvst()] (`"trend"`), or
#'   of [ncvrt()], [ncvpc()], [ncvgvf()] or [ncvdf()] (`"cmp"`, on the
#'   horizontal axis).
#' @param y For `type = "cmp"`, the result on the vertical axis.
#' @param type `"trend"` (the default) or `"cmp"`.
#' @inheritParams itsreg
#' @param main `NULL` (a title from the data) or the title.
#' @param col `NULL` or colours, which override the palette.
#' @param pal `NULL` (the session palette) or a palette of [blpal()].
#' @return Invisibly, a data frame of the data drawn: for `"trend"`, `x`
#'   (the year or pool), `series` (the group), `y` (the estimate, in the
#'   unit above), `lo`, `hi` and `flag` (logical); for `"cmp"`, `x` and `y`
#'   (numeric, the two methods' values row by row).
#' @references
#'   Williams, R., Heller, D., Couzens, G. L., Shook-Sa, B., Berzofsky,
#'   M., Smiley-McDonald, H. and Krebs, C. (2015). *Evaluation of Direct
#'   Variance Estimation, Estimate Reliability, and Confidence Intervals
#'   for the National Crime Victimization Survey*. NCJ 249242. Bureau of
#'   Justice Statistics, Washington, DC.
#'
#'   Tapp, S. N. and Coen, E. J. (2025). *Criminal Victimization, 2024*.
#'   NCJ 310547. Bureau of Justice Statistics, Washington, DC.
#' @seealso [ncvrt()], [ncvpc()], [ncvgvf()], [ncvdf()], [ncvst()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
    if (is.list(x) && !is.data.frame(x) && is.data.frame(x[["est"]])) {
      x <- x[["est"]]
    }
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

# Per record of tab (keys ks, as text kt): the series counts n and
# series-adjusted weights w of its incidents, summed in the incidents'
# order; and out, the incidents of no record.
.ncvsum <- function(inc, tab, ks, kt = .ncvkey(tab, ks)) {
  i <- match(.ncvkey(inc, ks), kt)
  ok <- !is.na(i)
  n <- numeric(nrow(tab))
  w <- numeric(nrow(tab))
  for (j in which(ok)) {
    n[[i[[j]]]] <- n[[i[[j]]]] + inc[["nser"]][[j]]
    w[[i[[j]]]] <- w[[i[[j]]]] + inc[["wser"]][[j]]
  }
  list(n = n, w = w, out = sum(!ok), i = i)
}

# Per interview of d, the weights of its victimisations whose code of
# chr is among v, summed in the incidents' order.
.ncvva <- function(d, v) {
  i <- d[["ii"]]
  w <- numeric(length(d[["w"]]))
  for (j in which(!is.na(i) & d[["ic"]] %in% v)) {
    w[[i[[j]]]] <- w[[i[[j]]]] + d[["iw"]][[j]]
  }
  w
}

# The checks shared by ncvrt() and ncvpc(): level (svymx() checks it),
# Fay's coefficient, the flag's bound and the Year Groups.
.ncvopt <- function(fn, level, fay, cvmax, ygrp) {
  fay <- .cknum(fay, "fay", fn, min = 0, max = 1)
  if (fay >= 1) .ckstop(fn, "`fay` must be below 1")
  cvmax <- .cknum(cvmax, "cvmax", fn, positive = TRUE)
  list(level = level, fay = fay, cvmax = cvmax, ygrp = .ncvyg(ygrp, fn))
}

# The Year Groups: the first year of each and the year after the last,
# Inf for a last group without an end.
.ncvyg <- function(ygrp, fn) {
  open <- is.numeric(ygrp) && length(ygrp) > 1L &&
    .naeq(ygrp[[length(ygrp)]], Inf)
  y <- .cknum(if (open) ygrp[-length(ygrp)] else ygrp, "ygrp", fn,
              scalar = FALSE, whole = TRUE)
  if (open) y <- c(y, Inf)
  if (length(y) < 2L || any(diff(y) <= 0)) {
    .ckstop(fn, "`ygrp` must be two or more increasing years")
  }
  y
}

# The interviews of positive weight of pop with what the estimates need:
# weight w, collection year yr, pseudo-stratum st and half-sample ps as
# text, group g (NULL without by), the series-adjusted weights vw (the
# incident weights with opt$ie) and counts nv of their victimisations of
# the type and, with chr, the weights va of those with the characteristic
# (and per victimisation of the type its interview ii, weight iw and code
# ic, for .ncvva());
# out, the victimisations of the type with no interview to carry them.
# With opt$pv, what the prevalence weights need (.ncvpvd()).
.ncvdat <- function(inc, pop, type, by, abroad, cap, fn, chr = NULL,
                    val = NULL, opt = list()) {
  cap <- .cknum(cap, "cap", fn, min = 6, whole = TRUE)
  abroad <- .ckflag(abroad, "abroad", fn)
  tc <- .ncvtype(type, fn)
  if (!is.null(by)) .pnltxt(by, "by", fn)
  inc <- .ncvinc(inc, cap, fn, c("V4529", if (!abroad) "V4022", chr))
  pers <- tc[["personal"]]
  ks <- if (pers) c("IDPER", "YEARQ") else c("IDHH", "YEARQ")
  wn <- if (pers) "WGTPERCY" else "WGTHHCY"
  pop <- .ncvtab(pop, "pop", c(ks, wn, "V2117", "V2118", by, opt$tis), fn)
  if (isTRUE(opt$ie)) inc[["wser"]] <- .ncviw(inc, pers, fn)
  keep <- .pnlcod(inc[["V4529"]]) %in% tc[["codes"]]
  if (!abroad) {
    cod <- .pnlcod(inc[["V4022"]])
    keep <- keep & (is.na(cod) | cod != 1)
  }
  # na = "drop": the victimisations without a code of chr are not counted
  if (identical(opt$na, "drop")) keep <- keep & !is.na(.pnlcod(inc[[chr]]))
  q <- .ncvpos(pop, wn, ks, fn)
  w <- q$w
  pos <- q$pos
  pp <- q$pp
  s <- .ncvsum(inc[keep, , drop = FALSE], pp, ks, q$kp)
  if (!all(is.finite(s[["w"]]))) {
    .ckstop(fn, "`inc$%s` has missing values in victimisations of the type",
            if (isTRUE(opt$ie) && !is.null(inc[["winc"]])) {
              "SERIES_IWEIGHT"
            } else {
              "WGTVICCY"
            })
  }
  d <- list(w = w[pos], yr = floor(.pnlcod(pp[["YEARQ"]])),
            st = as.character(.pnlv(pp[["V2117"]])),
            ps = as.character(.pnlv(pp[["V2118"]])), vw = s[["w"]],
            nv = s[["n"]], out = s[["out"]])
  d <- .ncvdx(d, pp, by, chr, val, inc, keep, s)
  if (isTRUE(opt$pv)) {
    d <- .ncvpvd(d, inc[keep, , drop = FALSE], pp, ks, opt$tis, pers)
  }
  d
}

# The options of .ncvdat() for an estimate of kind est: the incident
# weights, or the prevalence (method prev, time in sample tis).
.ncvpo <- function(est, prev, tis, fn) {
  if (est != "prev") {
    return(list(ie = est == "incident"))
  }
  if (prev == "oiam") {
    if (is.null(tis)) {
      .ckstop(fn, "`tis` must name the time-in-sample column of `pop` %s",
              "for prev = \"oiam\"")
    }
    .pnltxt(tis, "tis", fn)
  }
  list(pv = TRUE, tis = if (prev == "oiam") tis)
}

# The incident weights of inc: SERIES_IWEIGHT (winc), or for a property
# crime the series-adjusted victimisation weight (BJS 2017, chapter 5).
.ncviw <- function(inc, pers, fn) {
  if (!is.null(inc[["winc"]])) {
    return(inc[["winc"]])
  }
  if (pers) {
    .ckstop(fn, "`inc` has no column SERIES_IWEIGHT, the incident weight %s",
            "of a personal crime (ICPSR 38604)")
  }
  inc[["wser"]]
}

# What the prevalence weights need, added to d: per interview the largest
# WGTVICCY wv of its victimisations of the type (0 without), the key
# pk of its person (or household) and year, h2 its being in quarter 3 or
# 4, tis its time in sample, pv the person's being a victim in the year,
# and m3 the person's having more than two interviews in the year, which
# .ncvpck() refuses for the years of an estimate.
.ncvpvd <- function(d, ik, pp, ks, tis, pers) {
  pk <- .ncvkey(pp, ks)
  o <- order(ik[["wvic"]], decreasing = TRUE)
  wv <- ik[["wvic"]][o][match(pk, .ncvkey(ik, ks)[o])]
  d[["wv"]] <- ifelse(is.na(wv), 0, wv)
  yq <- .pnlcod(pp[["YEARQ"]])
  d[["h2"]] <- round(10 * (yq - floor(yq))) >= 3
  d[["pk"]] <- .clkey(as.character(.pnlv(pp[[ks[[1L]]]])), d[["yr"]])
  d[["tis"]] <- if (!is.null(tis)) .pnlcod(pp[[tis]])
  d[["tisn"]] <- tis
  u <- match(d[["pk"]], unique(d[["pk"]]))
  d[["m3"]] <- tabulate(u)[u] > 2L
  d[["unit"]] <- if (pers) "person" else "household"
  d[["pv"]] <- .ncvper(d[["nv"]] > 0, u) > 0
  d
}

# The refusal of a prevalence over the interviews s when persons (or
# households) have more than two of them in a year: how many in the first
# such year, never who they are; and, with the OIAM, when the column of
# `tis` is not the time in sample, whole numbers 1 to 7.
.ncvpck <- function(d, s, fn) {
  b <- s[d[["m3"]][s]]
  if (length(b)) {
    t <- d[["yr"]][[b[[1L]]]]
    k <- length(unique(d[["pk"]][b[d[["yr"]][b] == t]]))
    .ckstop(fn, "%d %s%s more than two interviews in %s: prevalence %s", k,
            d[["unit"]], if (k == 1L) " has" else "s have", format(t),
            "counts one or two")
  }
  t <- d[["tis"]][s]
  if (!is.null(t) && (anyNA(t) || any(t != round(t) | t < 1 | t > 7))) {
    .ckstop(fn, "column %s of `pop` (`tis`) must hold the time in sample %s",
            d[["tisn"]], "of each interview, a whole number 1 to 7")
  }
  invisible()
}

# The sums of x over the persons u of the interviews, per interview.
.ncvper <- function(x, u) {
  as.vector(rowsum(as.numeric(x), u, reorder = TRUE))[u]
}

# a / b, or z when b is not positive.
.ncvrat <- function(a, b, z) {
  if (b > 0) a / b else z
}

# The prevalence weights of the interviews s (Berzofsky, Zimmer and Krebs
# 2024, sections 3.1, 3.2, 5.2 and 5.3) by method m, each collection year
# on its own, the person and victimisation weights times f (the factors
# of a half-sample, or 1).
.ncvpwy <- function(d, s, m, f) {
  out <- numeric(length(s))
  f <- rep_len(f, length(s))
  for (t in unique(d[["yr"]][s])) {
    j <- which(d[["yr"]][s] == t)
    q <- s[j]
    out[j] <- .ncvpw1(d[["w"]][q] * f[j], d[["wv"]][q] * f[j], d[["nv"]][q],
                      d[["pk"]][q], d[["h2"]][q], d[["tis"]][q], m)
  }
  out
}

# The prevalence weights of the whole sample of the interviews s, or the
# refusal of a file whose victims' weights leave nothing for the
# non-victims (the factor f2 of .ncvpw1() not positive).
.ncvpwf <- function(d, s, m, fn) {
  pw <- .ncvpwy(d, s, m, 1)
  if (any(pw[!d[["pv"]][s]] <= 0)) {
    .ckstop(fn, "the victims' prevalence weights exceed the weights of %s",
            sprintf("the year: the file is too small for prev = \"%s\"", m))
  }
  pw
}

# The prevalence weights of the interviews of one year: weights w,
# victimisation weights wv, victimisations nv, persons pk, second half
# h2, time in sample tis.
.ncvpw1 <- function(w, wv, nv, pk, h2, tis, m) {
  if (m == "old") {
    return(w)
  }
  u <- match(pk, unique(pk))
  iv <- nv > 0
  vic <- .ncvper(iv, u) > 0
  if (m == "ovam") {
    p0 <- ifelse(vic, ifelse(iv, wv, .ncvper(wv * iv, u)) / 2, w)
    one <- vic & .ncvper(nv, u) == 1
    p1 <- p0 * ifelse(vic, .ncvrat(sum(wv[one & iv]), sum(p0[one]), 1), 1)
  } else {
    p1 <- .ncvoia(w, iv, vic, u, h2, tis)
  }
  ifelse(vic, p1, p1 * .ncvrat(sum(w) - sum(p1[vic]), sum(p1[!vic]), 1))
}

# The one-interview adjustment and the bounding factor of the OIAM
# (Berzofsky, Zimmer and Krebs 2024, sections 3.2.1, 3.2.2 and 5.3).
.ncvoia <- function(w, iv, vic, u, h2, tis) {
  a1 <- .ncvper(!h2, u) > 0
  a2 <- .ncvper(h2, u) > 0
  v1 <- .ncvper(iv & !h2, u) > 0
  v2 <- .ncvper(iv & h2, u) > 0
  b2 <- a1 & a2
  p2 <- .ncvrat(sum(w[b2 & !v1 & v2]), sum(w[b2 & !v1]), 0)
  p8 <- .ncvrat(sum(w[b2 & v1 & !v2]), sum(w[b2 & !v2]), 0)
  t1 <- sum(w[vic])
  tu <- t1 + p2 * sum(w[a1 & !a2 & !vic]) + p8 * sum(w[a2 & !a1 & !vic])
  p0 <- w * ifelse(vic, .ncvrat(tu, t1, 1), 1)
  r <- vapply(1:7, function(t) {
    k <- tis %in% t
    .ncvrat(sum(p0[k & vic]), sum(p0[k]), NA_real_)
  }, 0)
  r2 <- r[-1L][!is.na(r[-1L])]
  bf <- if (length(r2) && !is.na(r[[1L]]) && r[[1L]] > 0) {
    sum(r2) / length(r2) / r[[1L]]
  } else {
    1
  }
  p0 * ifelse(vic & .naeq(tis, 1), bf, 1)
}

# A prevalence of the interviews s (est = "prev" of ncvrt()): the
# weighted mean and total of the victim indicator with the prevalence
# weights, by svymx() or with the weights built again in each half-sample.
.ncvpv1 <- function(d, s, st, u, o, fn) {
  s <- which(s)
  .ncvpck(d, s, fn)
  pw <- .ncvpwf(d, s, o[["prev"]], fn)
  y <- as.numeric(d[["pv"]][s])
  g <- if (!is.null(d[["g"]])) d[["g"]][s]
  ps <- d[["ps"]][s]
  e <- .clas(fn, svymx(y, pw, st, ps, stat = "mean", by = g,
                       level = o[["level"]]))[["est"]]
  tt <- .clas(fn, svymx(y, pw, st, ps, stat = "total", by = g,
                        level = o[["level"]]))[["est"]]
  dom <- e[["dom"]]
  se <- e[["se"]]
  sv <- tt[["se"]]
  if (o[["var"]] != "tsl") {
    b <- .ncvpvb(d, s, st, ps, o, y, g, dom, e[["est"]], tt[["est"]], fn)
    se <- b[[1L]]
    sv <- b[[2L]]
  }
  out <- .ncvhd(u, dom, !is.null(g))
  out[["prev"]] <- 100 * e[["est"]]
  out[["se"]] <- 100 * se
  q <- .ncvq(o, e[["df"]])
  iv <- if (o[["ci"]] != "log") {
    .ncvci(out[["prev"]], out[["se"]], q, "wald")
  } else {
    .ncvlgt(out[["prev"]], out[["se"]], q)
  }
  out[["lo"]] <- iv[["lo"]]
  out[["hi"]] <- iv[["hi"]]
  out[["cv"]] <- .ncvcv(out[["prev"]], out[["se"]])
  out[["rse"]] <- .ncvrse(out[["prev"]], out[["se"]])
  out[["vict"]] <- tt[["est"]]
  out[["sev"]] <- sv
  pk <- d[["pk"]][s]
  out[["nvic"]] <- unname(vapply(dom, function(k) {
    i <- y > 0 & (if (is.null(g)) TRUE else g == k)
    as.numeric(length(unique(pk[i])))
  }, 0))
  out[["n"]] <- e[["n"]]
  out[["N"]] <- unname(vapply(dom, function(k) {
    sum(pw[if (is.null(g)) TRUE else g == k])
  }, 0))
  out[["df"]] <- e[["df"]]
  out[["flag"]] <- is.na(out[["rse"]]) | out[["rse"]] > o[["cvmax"]] |
    out[["nvic"]] <= 10
  out
}

# The replication standard errors of the prevalences th and numbers of
# victims tv of the domains dom: the prevalence weights built again from
# the weights of each half-sample or jackknife replicate.
.ncvpvb <- function(d, s, st, ps, o, y, g, dom, th, tv, fn) {
  h <- .ncvhs(st, ps, o[["fay"]], fn, o[["var"]])
  ng <- nrow(h[["fr"]])
  e <- vapply(seq_len(ng), function(r) {
    pw <- .ncvpwy(d, s, o[["prev"]], h[["fr"]][r, h[["pi"]]])
    unlist(lapply(dom, function(k) {
      i <- if (is.null(g)) rep(TRUE, length(y)) else g == k
      c(sum(pw[i] * y[i]) / sum(pw[i]), sum(pw[i] * y[i]))
    }))
  }, numeric(2L * length(dom)))
  e <- matrix(e, ncol = ng)
  odd <- seq(1L, nrow(e), 2L)
  rv <- function(m, t) {
    vapply(seq_along(t), function(i) {
      sqrt(.ncvrv(m[i, ], t[[i]], h, o[["fay"]]))
    }, 0)
  }
  list(rv(e[odd, , drop = FALSE], th), rv(e[odd + 1L, , drop = FALSE], tv))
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
    top <- ygrp[[length(ygrp)]]
    .ckstop(fn, "year %s is in no Year Group of `ygrp` (%s): give `ygrp` %s",
            format(yrs[[out[[1L]]]]),
            if (is.finite(top)) {
              sprintf("%s to %s", format(ygrp[[1L]]), format(top - 1))
            } else {
              sprintf("%s on", format(ygrp[[1L]]))
            },
            paste("with a group that holds it, c(1993, 1997, 2006, 2016,",
                  "Inf) for the years from 2016 on as one group"))
  }
  k <- k[match(d[["yr"]][s], yrs)]
  ifelse(is.na(st), NA_character_, paste(k, st, sep = ":"))
}

# An estimate needs two interviews: the refusal of n below two in the
# years labelled lab.
.ncvtwo <- function(n, lab, fn) {
  if (n == 0L) .ckstop(fn, "no interview of positive weight in %s", lab)
  if (n == 1L) {
    .ckstop(fn, "one interview of positive weight in %s: an estimate %s",
            lab, "needs two at least")
  }
}

# The years of the interviews s in which V2117 or V2118 is missing.
.ncvnod <- function(d, s) {
  sort(unique(d[["yr"]][s & (is.na(d[["st"]]) | is.na(d[["ps"]]))]))
}

# The refusal of a test or a criterion over such years.
.ncvnds <- function(d, s, fn) {
  nd <- .ncvnod(d, s)
  if (length(nd)) {
    .ckstop(fn, "V2117 or V2118 is missing in interviews of %s: %s",
            .ncvlab(nd), "no standard error can be computed for them")
  }
}

# The estimates us of ncvrt() or ncvpc(), by .ncvone(), with the
# victimisations left out; those of years without design variables are
# named in a warning and in the attribute "note". With the codes cd, each
# estimate once per code, the code in the column val.
.ncvrun <- function(d, us, o, fn, cd = NULL) {
  rs <- list()
  nd <- NULL
  for (u in us) {
    for (v in if (is.null(cd)) list(NULL) else as.list(cd)) {
      if (!is.null(v)) d[["va"]] <- .ncvva(d, v)
      r <- .ncvone(d, u, o, fn)
      nd <- c(nd, attr(r, "nod"))
      if (!is.null(v)) r <- cbind(r[1L], val = v, r[-1L])
      rs[[length(rs) + 1L]] <- r
    }
  }
  nd <- sort(unique(nd))
  r <- do.call(rbind, rs)
  row.names(r) <- NULL
  attr(r, "nod") <- NULL
  attr(r, "unmatched") <- d[["out"]]
  if (length(nd)) {
    m <- sprintf("V2117 or V2118 is missing in interviews of %s: the %s",
                 .ncvlab(nd), "estimates with them have no standard error")
    attr(r, "note") <- m
    warning(fn, ": ", m, call. = FALSE)
  }
  r
}

# The rows of an estimate (the interviews s, the years of u) whose design
# variables are missing: the estimates of each domain, the sums of
# .ncvrt1(), .ncvpc1() and .ncvpv1() without svymx(); no standard error,
# interval or degrees of freedom, and a flag by the count only.
.ncvpt <- function(d, s, u, o, fn) {
  s <- which(s)
  k <- o[["kind"]]
  g <- if (is.null(d[["g"]])) rep("all", length(s)) else d[["g"]][s]
  lev <- sort(unique(g), method = "radix")
  sm <- function(x) {
    vapply(lev, function(l) sum(x[g == l]), 0, USE.NAMES = FALSE)
  }
  w <- d[["w"]][s]
  num <- if (k == "pc") d[["va"]][s] else d[["vw"]][s]
  if (k == "prev") {
    .ncvpck(d, s, fn)
    w <- .ncvpwf(d, s, o[["prev"]], fn)
    num <- w * d[["pv"]][s]
  }
  den <- if (k == "pc") d[["vw"]][s] else w
  out <- .ncvhd(u, lev, !is.null(d[["g"]]))
  out[[k]] <- switch(k, rate = 1000 * (sm(num) / sm(den)),
                     pc = , prev = 100 * (sm(num) / sm(den)), sm(num))
  out[c("se", "lo", "hi", "cv")] <- NA_real_
  if (k %in% c("pc", "prev")) out[["rse"]] <- NA_real_
  nv <- sm(d[["nv"]][s])
  if (k == "prev") {
    out[["vict"]] <- sm(num)
    out[["sev"]] <- NA_real_
    nv <- vapply(lev, function(l) {
      as.numeric(length(unique(d[["pk"]][s][g == l & d[["pv"]][s]])))
    }, 0, USE.NAMES = FALSE)
  }
  out[["nvic"]] <- nv
  if (k != "pc") {
    out[["n"]] <- sm(rep(1, length(s)))
    out[["N"]] <- sm(w)
  }
  out[["df"]] <- NA_real_
  out[["flag"]] <- ifelse(nv <= 10, TRUE, NA)
  if (k == "pc") out[["zero"]] <- .naeq(out[["pc"]], 0)
  out
}

# The rows of one estimate (the years of u) of ncvrt() or ncvpc().
.ncvone <- function(d, u, o, fn) {
  s <- d[["yr"]] %in% u[["yrs"]]
  .ncvtwo(sum(s), format(u[["lab"]]), fn)
  nd <- .ncvnod(d, s)
  if (length(nd)) {
    return(structure(.ncvpt(d, s, u, o, fn), nod = nd))
  }
  st <- .ncvst(d, s, u[["yrs"]], o[["ygrp"]], fn)
  if (o[["kind"]] == "pc") {
    return(.ncvpc1(d, s, st, u, o, fn))
  }
  if (o[["kind"]] == "prev") {
    return(.ncvpv1(d, s, st, u, o, fn))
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
  if (o[["var"]] != "tsl") {
    se <- .ncvbrr(d[["vw"]][s], if (rt) w, g, e[["dom"]], e[["est"]], st,
                  d[["ps"]][s], o[["fay"]], fn, o[["var"]])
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
  q <- .ncvq(o, e[["df"]])
  iv <- .ncvci(out[[o[["kind"]]]], out[["se"]], q,
               if (o[["ci"]] == "log") "log" else "wald")
  out[["lo"]] <- iv[["lo"]]
  out[["hi"]] <- iv[["hi"]]
  out[["cv"]] <- cv
  out[["nvic"]] <- unname(nv)
  out[["n"]] <- e[["n"]]
  out[["N"]] <- unname(vapply(e[["dom"]], function(k) {
    sum(w[if (is.null(g)) TRUE else g == k])
  }, 0))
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
    if (o[["var"]] != "tsl") {
      se[ok] <- .ncvbrr(va, vw, g, lev[ok], th[ok], st, d[["ps"]][s],
                        o[["fay"]], fn, o[["var"]])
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
  .ncvzfl(out, o[["cvmax"]])
}

# The percent relative standard error, NA for an estimate of 0.
.ncvcv <- function(e, se) {
  cv <- 100 * se / abs(e)
  cv[which(e == 0)] <- NA_real_
  cv
}

# The quantile of the interval: the normal's for ci = "bjs" (BJS's printed
# limits, P +/- 1.96 se), else Student's t on the design's df.
.ncvq <- function(o, df) {
  if (identical(o[["ci"]], "bjs")) {
    return(stats::qnorm(0.5 + o[["level"]] / 2))
  }
  stats::qt(0.5 + o[["level"]] / 2, df)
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

# The standard errors by replication of the totals of num (den NULL) or
# the ratios of num to den in the domains lev of g (NULL: one domain),
# whose estimates are th: balanced repeated replication (Williams et al.
# 2015, section 2.2.3; Fay's coefficient fay) or the stratified
# delete-one jackknife (Wolter 2007, chapter 4), by the replicates of
# .ncvhs() on the strata st and first-stage units ps.
.ncvbrr <- function(num, den, g, lev, th, st, ps, fay, fn, var = "brr") {
  hs <- .ncvhs(st, ps, fay, fn, var)
  vapply(seq_along(lev), function(k) {
    s <- if (is.null(g)) TRUE else g == lev[[k]]
    sqrt(.ncvrv(.ncvrg(num, den, s, hs), th[[k]], hs, fay))
  }, 0)
}

# The estimate of the domain s in each replicate of hs: the total of num,
# or its ratio to the total of den.
.ncvrg <- function(num, den, s, hs) {
  fr <- hs[["fr"]]
  tn <- as.vector(rowsum(num * s, hs[["pi"]]))
  td <- if (!is.null(den)) as.vector(rowsum(den * s, hs[["pi"]]))
  vapply(seq_len(nrow(fr)), function(r) {
    x <- sum(fr[r, ] * tn)
    if (is.null(den)) x else x / sum(fr[r, ] * td)
  }, 0)
}

# The variance of the estimate th from its replicates tg: that of the G
# half-samples with Fay's coefficient, or the jackknife's, each
# replicate with the weight sc of its stratum, both about th.
.ncvrv <- function(tg, th, hs, fay) {
  if (is.null(hs[["sc"]])) {
    return(sum((tg - th)^2) / (nrow(hs[["fr"]]) * (1 - fay)^2))
  }
  sum(hs[["sc"]] * (tg - th)^2)
}

# The replicates of the strata st and first-stage units ps: fr, the
# factors of the units (columns) in each replicate (rows), and pi, the
# unit of each interview. var "brr": the half-samples of .ncvfr(). var
# "jkn": replicate r leaves out unit r and gives the other units of its
# stratum, of n_h units, the factor n_h / (n_h - 1); sc is its weight in
# the variance, (n_h - 1) / n_h (svymx() has refused a stratum of one
# unit before this is reached).
.ncvhs <- function(st, ps, fay, fn, var = "brr") {
  pk <- .clkey(st, ps)
  up <- unique(pk)
  pi <- match(pk, up)
  hs <- st[match(up, pk)]
  sk <- unique(hs)
  h <- match(hs, sk)
  m <- tabulate(h, length(sk))
  if (var == "jkn") {
    np <- length(h)
    fr <- ifelse(outer(h, h, "=="), matrix((m / (m - 1))[h], np, np), 1)
    diag(fr) <- 0
    return(list(fr = fr, pi = pi, sc = ((m - 1) / m)[h]))
  }
  b <- which(m != 2L)
  if (length(b)) {
    .ckstop(fn, "`var = \"brr\"` needs two first-stage units in every %s%s",
            sprintf("stratum: stratum %s has %d", sk[[b[[1L]]]], m[[b[[1L]]]]),
            "; `var = \"jkn\"` takes any number from two")
  }
  list(fr = .ncvfr(h, length(sk), fay), pi = pi)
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

# The check of `grp` of ncvdf(): with `by`, one or two labels.
.ncvdfg <- function(grp, by, fn) {
  if (is.null(grp)) {
    return(invisible())
  }
  if (is.null(by)) .ckstop(fn, "`grp` needs `by`")
  if (!is.atomic(grp) || !length(grp) || length(grp) > 2L || anyNA(grp)) {
    .ckstop(fn, "`grp` must be one or two groups")
  }
}

# The data of ncvdf(): those of ncvrt() for the kind of estimate, or for
# est = "pc" those of ncvpc() with the column chr and its codes val.
.ncvdfd <- function(inc, pop, type, by, abroad, cap, o, tis, chr, val, fn) {
  if (o[["kind"]] != "pc") {
    return(.ncvdat(inc, pop, type, by, abroad, cap, fn,
                   opt = .ncvpo(o[["kind"]], o[["prev"]], tis, fn)))
  }
  if (is.null(chr)) .ckstop(fn, "`chr` is needed for est = \"pc\"")
  .pnltxt(chr, "chr", fn)
  val <- .cknum(val, "val", fn, scalar = FALSE)
  .ncvdat(inc, pop, type, by, abroad, cap, fn, chr, val,
          list(na = o[["na"]]))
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
# interviews s, the values y with the weights w; with o$var "jkn" the
# standard errors are those of the jackknife (.ncvdfj()).
.ncvdf1 <- function(d, s, st, a, b, p, o, y, w, fn) {
  kind <- o[["kind"]]
  yr <- d[["yr"]][s]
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
  lab <- ifelse(inb, "b", "-")
  lab <- ifelse(ina, "a", lab)
  out <- .ncvdhd(a, b, g, p)
  den <- NULL
  if (kind == "pc") {
    # two percentages: the ratios of two domains of one linearisation; a
    # domain without a victimisation of the type has none (a row of NaN),
    # and the other interviews, when they have none either, are counted
    # with b, to which they add 0 (svymx() refuses a ratio of 0 over 0)
    den <- d[["vw"]][s] / w
    sd <- vapply(c("a", "b", "-"), function(x) sum(den[lab == x]), 0)
    if (sd[[1L]] == 0 || sd[[2L]] == 0) {
      out[c("ea", "sea", "eb", "seb", "diff", "se", "z", "p")] <- NaN
      return(out)
    }
    if (sd[[3L]] == 0) lab[lab == "-"] <- "b"
  }
  stat <- switch(kind, rate = , prev = "mean", pc = "ratio", "total")
  r <- .clas(fn, svymx(y, w, st, d[["ps"]][s], stat = stat, den = den,
                       by = lab, ref = "b"))
  e <- r[["est"]]
  k <- r[["cmp"]]
  m <- switch(kind, rate = 1000, prev = , pc = 100, 1)
  ia <- match("a", e[["dom"]])
  ib <- match("b", e[["dom"]])
  kc <- match("a", k[["dom"]])
  se <- c(e[["se"]][[ia]], e[["se"]][[ib]], k[["se"]][[kc]])
  if (o[["var"]] == "jkn") {
    se <- .ncvdfj(d, s, st, lab == "a", lab == "b", o, y, w,
                  c(e[["est"]][[ia]], e[["est"]][[ib]]), fn)
  }
  .ncvdfo(out, m, e[["est"]][[ia]], e[["est"]][[ib]], k[["diff"]][[kc]], se)
}

# The jackknife standard errors of the estimates th of the domains ina
# and inb of ncvdf() and of their difference: each replicate's estimates
# from its totals, or for the prevalence from the weights built again.
.ncvdfj <- function(d, s, st, ina, inb, o, y, w, th, fn) {
  hs <- .ncvhs(st, d[["ps"]][s], 0, fn, "jkn")
  if (o[["kind"]] == "prev") {
    q <- which(s)
    r <- vapply(seq_len(nrow(hs[["fr"]])), function(i) {
      pw <- .ncvpwy(d, q, o[["prev"]], hs[["fr"]][i, hs[["pi"]]])
      c(sum(pw[ina] * y[ina]) / sum(pw[ina]),
        sum(pw[inb] * y[inb]) / sum(pw[inb]))
    }, numeric(2L))
    ta <- r[1L, ]
    tb <- r[2L, ]
  } else {
    pc <- o[["kind"]] == "pc"
    num <- if (pc) d[["va"]][s] else d[["vw"]][s]
    den <- switch(o[["kind"]], rate = w, pc = d[["vw"]][s], NULL)
    ta <- .ncvrg(num, den, ina, hs)
    tb <- .ncvrg(num, den, inb, hs)
  }
  sqrt(c(.ncvrv(ta, th[[1L]], hs, 0), .ncvrv(tb, th[[2L]], hs, 0),
         .ncvrv(ta - tb, th[[1L]] - th[[2L]], hs, 0)))
}

# The bundled GVF tables (dev/ncvgvf.R): par, the parameters by year and
# set, and rho, the 2-year correlations by type of crime and pair of years.
.ncvgtab <- function() {
  p <- .presets("gvf.tsv")
  for (k in c("year", "a", "b", "c")) p[[k]] <- as.numeric(p[[k]])
  r <- .presets("gvfrho.tsv")
  r[-1L] <- lapply(r[-1L], as.numeric)
  list(par = p, rho = r)
}

# The parameters (those not given) and correlations (rhoy and rho when
# NULL) of the estimates of the years `year` from the bundled tables.
.ncvglk <- function(year, set, crime, k, test, p, rhoy, rho, fn) {
  yl <- if (is.list(year)) year else as.list(year)
  yl <- lapply(yl, function(y) {
    sort(unique(.cknum(y, "year", fn, scalar = FALSE, whole = TRUE)))
  })
  if (!length(yl) || (length(yl) != 1L && length(yl) != k)) {
    .ckstop(fn, "`year` must have one year (or vector of years) %s",
            "per estimate, or one")
  }
  yl <- rep_len(yl, k)
  tb <- .ncvgtab()
  if (any(vapply(p, is.null, NA))) {
    sn <- c("person", "pdom", "property", "propdom")
    if (is.null(set) || !is.character(set) || !all(set %in% sn)) {
      .ckstop(fn, "`set` must be one of %s", toString(dQuote(sn, FALSE)))
    }
    st <- .ncvrep(set, k, "set", fn)
    pk <- paste(tb$par$year, tb$par$set)
    for (nm in names(p)[vapply(p, is.null, NA)]) {
      p[[nm]] <- lapply(seq_len(k), function(j) {
        i <- match(paste(yl[[j]], st[[j]]), pk)
        if (anyNA(i)) .ncvgno(yl[[j]][is.na(i)][[1L]], fn)
        tb$par[[nm]][i]
      })
    }
  }
  if (!is.null(crime) && !(is.character(crime) && length(crime) == 1L &&
                             crime %in% tb$rho$crime)) {
    .ckstop(fn, "`crime` must be a row of ncvgvf(table = TRUE)$rho %s",
            "(\"violent\", \"burglary\")")
  }
  if (is.null(rhoy)) {
    rhoy <- vapply(yl, function(y) {
      if (length(y) < 2L) 0 else .ncvgrh(tb, crime, rev(y)[2:1], fn)
    }, 0)
  }
  if (is.null(rho) && test) {
    rho <- if (all(lengths(yl) == 1L)) {
      .ncvgrh(tb, crime, sort(unlist(yl)), fn)
    } else {
      0
    }
  }
  c(p, list(rhoy = rhoy, rho = rho))
}

# The refusal of a year without bundled parameters.
.ncvgno <- function(y, fn) {
  .ckstop(fn, "no GVF parameters are bundled for %s (1993 to 2014 are): %s",
          format(y), paste("they are in that year's NCVS codebook (ICPSR,",
                           "National Archive of Criminal Justice Data) and",
                           "must be given as `a`, `b` and `c`"))
}

# The 2-year correlation of the type crime between the years y[1] <= y[2]:
# 0 for one year and for years three or more apart, the table's value,
# else 0 for years two apart (Couzens et al., section 3.1.1).
.ncvgrh <- function(tb, crime, y, fn) {
  if (y[[1L]] == y[[2L]] || y[[2L]] - y[[1L]] >= 3) {
    return(0)
  }
  pr <- paste(format(y[[1L]]), format(y[[2L]]), sep = "-")
  if (!(pr %in% names(tb$rho))) {
    if (y[[2L]] - y[[1L]] == 2) {
      return(0)
    }
    .ckstop(fn, "no 2-year correlation is bundled for %s: %s", pr,
            "it is in the year's NCVS codebook and must be given")
  }
  if (is.null(crime)) {
    .ckstop(fn, "`crime` is needed for the correlation of %s, or give it",
            pr)
  }
  tb$rho[[pr]][[match(crime, tb$rho$crime)]]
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
  vn <- intersect(c("rate", "total", "pc", "prev", "incident"), names(x))
  if (!is.data.frame(x) || !length(tn) || !length(vn) ||
        !all(c("lo", "hi") %in% names(x))) {
    .ckstop(fn, "`x` must be a result of ncvrt(), ncvpc() or ncvst() %s",
            "for type = \"trend\"")
  }
  n <- nrow(x)
  v <- as.numeric(x[[vn[[1L]]]])
  lo <- as.numeric(x[["lo"]])
  hi <- as.numeric(x[["hi"]])
  g <- if (is.null(x[["group"]])) rep("", n) else as.character(x[["group"]])
  fl <- if (is.null(x[["flag"]])) logical(n) else .igyes(x[["flag"]])
  gf <- factor(g, levels = unique(g))
  k <- nlevels(gf)
  cl <- .pcols(k, col, pal, fn)
  ttl <- c(rate = "Victimization rate", total = "Number of victimizations",
           pc = "Percent of victimizations", prev = "Prevalence",
           incident = "Number of incidents")[[vn[[1L]]]]
  yl <- c(rate = "Rate per 1,000", total = "Victimizations",
          pc = "Percent", prev = "Percent victimized",
          incident = "Incidents")[[vn[[1L]]]]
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

# ncvst(): the estimates of each area and period by the state-level guide
# (Moore and Berzofsky 2023), its evaluation criteria (section 2), verdict
# and mitigation (section 3) and tests (section 5).

# The options of ncvst(): the estimate kind and interval ci, and the
# bounds of the criteria (cvmax, section 2.5; nmin, 2.4; rrmin, 2.2;
# rbmax, 2.3) and the Year Groups (NULL: the guide's strata).
.ncvsop <- function(fn, kind, ci, level, cvmax, nmin, rrmin, rbmax, ygrp) {
  list(kind = kind, ci = ci, level = level, var = "tsl", fay = 0,
       cvmax = .cknum(cvmax, "cvmax", fn, positive = TRUE),
       nmin = .cknum(nmin, "nmin", fn, min = 0),
       rrmin = .cknum(rrmin, "rrmin", fn, min = 0, max = 100),
       rbmax = if (!is.null(rbmax)) .cknum(rbmax, "rbmax", fn, min = 0),
       ygrp = if (!is.null(ygrp)) .ncvyg(ygrp, fn))
}

# The strata of the interviews s: V2117 as it is (the guide's "strata
# PSEUDOSTRATA", section 4.3.1, step 5, p. 16), or those of the Year
# Groups ygrp (.ncvst()).
.ncvsts <- function(d, s, yrs, ygrp, fn) {
  if (is.null(ygrp)) d[["st"]][s] else .ncvst(d, s, yrs, ygrp, fn)
}

# The rows of one period u, one per area: the rate or percentage of
# .ncvrt1() or .ncvpc1(), a total divided by the years pooled (section
# 4.4, p. 17: "the series-adjusted victimization weight would be divided
# by 3"), ny, and top, the largest share of one interview in the
# victimisations of the area (section 2.6, p. 8). The interviews without
# an area stay in the design and have no row.
.ncvsa <- function(d, u, o, fn) {
  s <- d[["yr"]] %in% u[["yrs"]]
  .ncvtwo(sum(s), format(u[["lab"]]), fn)
  .ncvnds(d, s, fn)
  st <- .ncvsts(d, s, u[["yrs"]], o[["ygrp"]], fn)
  r <- if (o[["kind"]] == "pc") {
    .ncvpc1(d, s, st, u, o, fn)
  } else {
    .ncvrt1(d, s, st, u, o, fn)
  }
  r[["N"]] <- NULL
  r[["zero"]] <- NULL
  ny <- length(u[["yrs"]])
  if (o[["kind"]] == "total") {
    for (k in c("total", "se", "lo", "hi")) r[[k]] <- r[[k]] / ny
  }
  g <- d[["g"]][s]
  vw <- d[["vw"]][s]
  r[["ny"]] <- ny
  r[["top"]] <- unname(vapply(r[["group"]], function(k) {
    v <- vw[g == k]
    100 * max(v) / sum(v)
  }, 0))
  r[r[["group"]] != "(missing)", , drop = FALSE]
}

# The coverage of section 2.1 (pp. 5-6): the ratio of the NCVS weights to
# the population control, coded on the scale of tables A.1 and A.2 (p.
# 30): -3 below 0.5, -2 to 0.75, -1 to 0.90, 0 from 0.90 to 1.1, 1 above
# 1.1 to 1.25, 2 to 1.5, 3 above 1.5; flagged off 0.
.ncvcov <- function(cov, fn) {
  if (is.null(cov)) {
    return(NULL)
  }
  cov <- .ncvtab(cov, "cov", c("area", "sub", "wt", "ctl"), fn)
  wt <- .cknum(cov[["wt"]], "cov$wt", fn, scalar = FALSE, min = 0)
  ctl <- .cknum(cov[["ctl"]], "cov$ctl", fn, scalar = FALSE, positive = TRUE)
  r <- wt / ctl
  k <- ifelse(r < 0.9, findInterval(r, c(0.5, 0.75, 0.9)) - 3,
              findInterval(r, c(1.1, 1.25, 1.5), left.open = TRUE))
  data.frame(area = as.character(.pnlv(cov[["area"]])),
             sub = as.character(.pnlv(cov[["sub"]])), wt = wt, ctl = ctl,
             ratio = r, code = k, flag = k != 0)
}

# The response rates of section 2.2 (pp. 6-7), coded on the scale of
# tables A.3 and A.4 (p. 32): 1 below 50%, 2 to 60, 3 to 70, 4 to 80, 5
# from 80; flagged below rrmin. The relative bias of section 2.3 (p. 7):
# "(48%-50%)/50%*100 = -4%", the percentages of respondents and of the
# sample within area and var; flagged above rbmax when it is given.
.ncvrsp <- function(rsp, o, fn) {
  if (is.null(rsp)) {
    return(NULL)
  }
  rsp <- .ncvtab(rsp, "rsp", c("area", "var", "lvl", "elig", "resp"), fn)
  el <- .cknum(rsp[["elig"]], "rsp$elig", fn, scalar = FALSE,
               positive = TRUE)
  re <- .cknum(rsp[["resp"]], "rsp$resp", fn, scalar = FALSE, min = 0)
  if (any(re > el)) .ckstop(fn, "`rsp$resp` must not exceed `rsp$elig`")
  a <- as.character(.pnlv(rsp[["area"]]))
  v <- as.character(.pnlv(rsp[["var"]]))
  u <- match(.clkey(a, v), unique(.clkey(a, v)))
  rr <- 100 * re / el
  pr <- 100 * re / .ncvper(re, u)
  ps <- 100 * el / .ncvper(el, u)
  rb <- 100 * (pr - ps) / ps
  data.frame(area = a, var = v, lvl = as.character(.pnlv(rsp[["lvl"]])),
             elig = el, resp = re, rr = rr,
             code = 1 + findInterval(rr, c(50, 60, 70, 80)),
             rrf = rr < o[["rrmin"]], pr = pr, ps = ps, rb = rb,
             rbf = if (is.null(o[["rbmax"]])) NA else abs(rb) > o[["rbmax"]])
}

# Per area a: whether a row of tab for it is flagged in column col, NA
# when tab has no row for it (not assessed).
.ncvany <- function(a, tab, col) {
  if (is.null(tab)) {
    return(rep(NA, length(a)))
  }
  vapply(a, function(k) {
    i <- tab[["area"]] %in% k
    if (any(i)) any(.igyes(tab[[col]][i])) else NA
  }, NA, USE.NAMES = FALSE)
}

# Table 3 (p. 11): the order of each mitigation strategy (more years,
# collapse, exclude) for each issue (coverage, response rates, relative
# bias, small sample, high RSE, outliers); NA where the guide marks it
# unlikely to be effective.
.ncvt3 <- rbind(c(NA, 1, 2), c(NA, 1, 2), c(NA, 1, 2), 1:3, 1:3, 1:3)

# The strategies for the issues x (logical, in the rows of .ncvt3): each
# at its best order among them, ties in the table's order.
.ncvmit <- function(x) {
  b <- vapply(1:3, function(j) {
    v <- .ncvt3[x, j]
    v <- v[!is.na(v)]
    if (length(v)) min(v) else Inf
  }, 0)
  o <- order(b)
  paste(c("more years", "collapse", "exclude")[o][is.finite(b[o])],
        collapse = " > ")
}

# The criteria of each row of e (sections 2.1 to 2.6), the verdict in the
# guide's words (sections 2.4 to 2.6 and 3.1), the mitigation (table 3)
# and the sections assessed.
.ncvjdg <- function(e, cv, rs, o) {
  a <- e[["group"]]
  e[["cov"]] <- .ncvany(a, cv, "flag")
  e[["rr"]] <- .ncvany(a, rs, "rrf")
  e[["rb"]] <- if (is.null(o[["rbmax"]])) NA else .ncvany(a, rs, "rbf")
  # section 2.4, p. 7: "10 or fewer sample cases" (15 in an RDC)
  e[["small"]] <- e[["nvic"]] <= o[["nmin"]]
  # section 2.5, p. 8: "an RSE of 50% or greater"
  e[["hirse"]] <- is.na(e[["cv"]]) | e[["cv"]] >= o[["cvmax"]]
  # section 2.6, pp. 8-9: "20% or more", "50% or more"
  top <- e[["top"]]
  e[["outl"]] <- ifelse(is.na(top), NA, top >= 20)
  e[["flag"]] <- e[["small"]] | e[["hirse"]] | .igyes(e[["outl"]])
  cau <- .igyes(e[["cov"]]) | .igyes(e[["rr"]]) | .igyes(e[["rb"]])
  pause <- !is.na(top) & top >= 50
  vrd <- ifelse(cau, "caution", "none")
  vrd <- ifelse(e[["flag"]], "flag", vrd)
  e[["vrd"]] <- ifelse(pause, "pause", vrd)
  x <- cbind(.igyes(e[["cov"]]), .igyes(e[["rr"]]), .igyes(e[["rb"]]),
             e[["small"]], e[["hirse"]], .igyes(e[["outl"]]))
  e[["mit"]] <- vapply(seq_len(nrow(e)), function(i) .ncvmit(x[i, ]), "")
  e[["asd"]] <- vapply(seq_len(nrow(e)), function(i) {
    paste(c("2.1"[!is.na(e[["cov"]][[i]])], "2.2"[!is.na(e[["rr"]][[i]])],
            "2.3"[!is.na(e[["rb"]][[i]])], "2.4", "2.5",
            "2.6"[!is.na(e[["outl"]][[i]])]), collapse = " ")
  }, "")
  e
}

# The pairs i < j of 1..n, in order.
.ncvpr <- function(n) {
  if (n < 2L) list() else utils::combn(n, 2L, simplify = FALSE)
}

# The tests of section 5: every pair of areas in each period (5.2), then
# every pair of periods within each area found in both (5.3); NULL when
# there is nothing to compare.
.ncvstt <- function(d, us, o, fn) {
  ar <- function(u) {
    g <- d[["g"]][d[["yr"]] %in% u[["yrs"]]]
    sort(setdiff(g, "(missing)"), method = "radix")
  }
  al <- lapply(us, ar)
  r <- list()
  for (q in seq_along(us)) {
    a <- al[[q]]
    for (p in .ncvpr(length(a))) {
      r[[length(r) + 1L]] <- .ncvst2(d, us[[q]], us[[q]], a[[p[[1L]]]],
                                     a[[p[[2L]]]], o, fn)
    }
  }
  for (k in sort(unique(unlist(al)), method = "radix")) {
    for (p in .ncvpr(length(us))) {
      if (!(k %in% al[[p[[1L]]]] && k %in% al[[p[[2L]]]])) next
      r[[length(r) + 1L]] <- .ncvst2(d, us[[p[[1L]]]], us[[p[[2L]]]], k, k,
                                     o, fn)
    }
  }
  if (!length(r)) {
    return(NULL)
  }
  r <- do.call(rbind, r)
  row.names(r) <- NULL
  r
}

# One test: area ka in period ua against area kb in period ub, on the
# guide's stacked file (section 5.3, step 5, p. 26): the interviews of ua
# then those of ub, each copy in its period; the "diffmeans" of the two
# domains a and b by svymx(), Student's t on the design's degrees of
# freedom. A percentage of a domain without a victimisation of the type
# has no test (a row of NaN).
.ncvst2 <- function(d, ua, ub, ka, kb, o, fn) {
  ia <- which(d[["yr"]] %in% ua[["yrs"]])
  ib <- which(d[["yr"]] %in% ub[["yrs"]])
  ys <- sort(union(ua[["yrs"]], ub[["yrs"]]))
  s <- d[["yr"]] %in% ys
  j <- c(ia, ib)
  st <- .ncvsts(d, s, ys, o[["ygrp"]], fn)[match(j, which(s))]
  lab <- c(ifelse(d[["g"]][ia] == ka, "a", "-"),
           ifelse(d[["g"]][ib] == kb, "b", "-"))
  w <- d[["w"]][j]
  k <- o[["kind"]]
  ny <- rep(c(length(ua[["yrs"]]), length(ub[["yrs"]])),
            c(length(ia), length(ib)))
  y <- switch(k, rate = d[["vw"]][j] / w, total = d[["vw"]][j] / w / ny,
              pc = d[["va"]][j] / w)
  den <- if (k == "pc") d[["vw"]][j] / w
  out <- data.frame(a = ua[["lab"]], b = ub[["lab"]], ga = ka, gb = kb)
  nm <- c("ea", "sea", "eb", "seb", "diff", "se", "t", "df", "p")
  if (k == "pc") {
    sd <- vapply(c("a", "b", "-"), function(x) sum(den[lab == x]), 0)
    if (sd[[1L]] == 0 || sd[[2L]] == 0) {
      out[nm] <- NaN
      return(out)
    }
    if (sd[[3L]] == 0) lab[lab == "-"] <- "b"
  }
  r <- .clas(fn, svymx(y, w, st, d[["ps"]][j],
                       stat = switch(k, rate = "mean", total = "total",
                                     pc = "ratio"),
                       den = den, by = lab, ref = "b"))
  e <- r[["est"]]
  c2 <- r[["cmp"]]
  m <- switch(k, rate = 1000, total = 1, pc = 100)
  i1 <- match("a", e[["dom"]])
  i2 <- match("b", e[["dom"]])
  kc <- match("a", c2[["dom"]])
  jk <- list(se = c(e[["se"]][[i1]], e[["se"]][[i2]], c2[["se"]][[kc]]),
             tt = c2[["stat"]][[kc]], pv = c2[["p"]][[kc]])
  if (o[["var"]] == "jkn") {
    jk <- .ncvstj(d, j, st, k, w, ny, lab,
                  c(e[["est"]][[i1]], e[["est"]][[i2]]), c2[["diff"]][[kc]],
                  e[["df"]][[1L]], fn)
  }
  v <- c(m * e[["est"]][[i1]], m * jk$se[[1L]], m * e[["est"]][[i2]],
         m * jk$se[[2L]], m * c2[["diff"]][[kc]], m * jk$se[[3L]], jk$tt,
         e[["df"]][[1L]], jk$pv)
  out[nm] <- as.list(v)
  out
}

#' The refusal of ncvgvf() without `year` and without both `b` and `c`.
#' @keywords internal
#' @noRd
.ncvgbc <- function(year, b, c, fn) {
  if (is.null(year) && (is.null(b) || is.null(c))) {
    .ckstop(fn, "`b` and `c` must be given")
  }
  invisible(NULL)
}

#' The GVF parameters `abc` (a, b, c) and correlations of ncvgvf(): those
#' of the year looked up when `year` is given, `a` 0 when missing.
#' @keywords internal
#' @noRd
.ncvgabc <- function(year, set, crime, k, test, abc, rhoy, rho, fn) {
  if (!is.null(year)) {
    p <- .ncvglk(year, set, crime, k, test && k == 2L, abc, rhoy, rho, fn)
    abc <- list(a = p[["a"]], b = p[["b"]], c = p[["c"]])
    rhoy <- p[["rhoy"]]
    rho <- p[["rho"]]
  }
  if (is.null(abc$a)) abc$a <- 0
  list(abc = abc, rhoy = rhoy, rho = rho)
}

#' The checked `rhoy`, `rho` and `level` of ncvgvf() (a missing `rhoy` or
#' `rho` is 0), and the refusal of `test` for other than two estimates.
#' @keywords internal
#' @noRd
.ncvgck <- function(rhoy, rho, level, test, k, fn) {
  if (is.null(rhoy)) rhoy <- 0
  if (is.null(rho)) rho <- 0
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
  list(rhoy = rhoy, rho = rho, level = level)
}

#' The interval of ncvgvf() at the normal quantile `q`: Wald, logit for a
#' percentage, else on the log scale.
#' @keywords internal
#' @noRd
.ncvgiv <- function(x, se, q, ci, kind) {
  if (ci == "wald") {
    list(lo = x - q * se, hi = x + q * se)
  } else if (kind == "pc") {
    .ncvlgt(x, se, q)
  } else {
    .ncvci(x, se, q, "log")
  }
}

#' The interviews of positive weight of the person or household file
#' `pop` (weight column `wn`), their keys `ks`; an interview twice is
#' refused.
#' @keywords internal
#' @noRd
.ncvpos <- function(pop, wn, ks, fn) {
  w <- .pnlcod(pop[[wn]])
  pos <- !is.na(w) & w > 0
  if (!any(pos)) .ckstop(fn, "`pop` has no interview of positive weight")
  pp <- pop[pos, , drop = FALSE]
  kp <- .ncvkey(pp, ks)
  if (anyDuplicated(kp)) {
    .ckstop(fn, "`pop` holds an interview twice (one %s and YEARQ)",
            ks[[1L]])
  }
  list(w = w, pos = pos, pp = pp, kp = kp)
}

#' The groups `by` and the victimisations of characteristic `chr` (and the
#' values `val` counted) added to the data `d` of .ncvdat().
#' @keywords internal
#' @noRd
.ncvdx <- function(d, pp, by, chr, val, inc, keep, s) {
  if (!is.null(by)) {
    g <- as.character(.pnlv(pp[[by]]))
    g[is.na(g)] <- "(missing)"
    d[["g"]] <- g
  }
  if (!is.null(chr)) {
    d[["ii"]] <- s[["i"]]
    d[["iw"]] <- inc[["wser"]][keep]
    d[["ic"]] <- .pnlcod(inc[[chr]])[keep]
    if (!is.null(val)) d[["va"]] <- .ncvva(d, val)
  }
  d
}

#' The flags of the percentages of .ncvpc1(): a relative standard error
#' over `cvmax` or missing, or 10 victimisations or fewer.
#' @keywords internal
#' @noRd
.ncvzfl <- function(out, cvmax) {
  # a percentage of 0 is not flagged by its relative standard error, which
  # it does not have: it is marked as rounding to zero (the guide's
  # appendix F, table F-2)
  zero <- .naeq(out[["pc"]], 0)
  out[["flag"]] <- (!zero & (is.na(out[["rse"]]) |
                               out[["rse"]] > cvmax)) |
    out[["nvic"]] <= 10
  out[["zero"]] <- zero
  out
}

#' The labels of the two periods `a` and `b` of .ncvdf1(), and of the two
#' groups `p` when there are groups `g`.
#' @keywords internal
#' @noRd
.ncvdhd <- function(a, b, g, p) {
  out <- data.frame(a = .ncvlab(a), b = .ncvlab(b))
  if (!is.null(g)) {
    out[["ga"]] <- p[[1L]]
    out[["gb"]] <- p[[2L]]
  }
  out
}

#' The estimates `ea`, `eb`, their difference `dd` and the standard errors
#' `se` of .ncvdf1() on the scale `m`, with the z test.
#' @keywords internal
#' @noRd
.ncvdfo <- function(out, m, ea, eb, dd, se) {
  out[["ea"]] <- m * ea
  out[["sea"]] <- m * se[[1L]]
  out[["eb"]] <- m * eb
  out[["seb"]] <- m * se[[2L]]
  out[["diff"]] <- m * dd
  out[["se"]] <- m * se[[3L]]
  out[["z"]] <- abs(out[["diff"]]) / out[["se"]]
  out[["p"]] <- 2 * stats::pnorm(-out[["z"]])
  out
}

#' The jackknife standard errors of .ncvst2(): the replicates of the
#' stacked file leave out a unit in both periods; `th` the two estimates,
#' `dd` their difference, `df` the degrees of freedom of the t test.
#' @keywords internal
#' @noRd
.ncvstj <- function(d, j, st, k, w, ny, lab, th, dd, df, fn) {
  hs <- .ncvhs(st, d[["ps"]][j], 0, fn, "jkn")
  num <- switch(k, rate = d[["vw"]][j], total = d[["vw"]][j] / ny,
                pc = d[["va"]][j])
  dn <- switch(k, rate = w, total = NULL, pc = d[["vw"]][j])
  ta <- .ncvrg(num, dn, lab == "a", hs)
  tb <- .ncvrg(num, dn, lab == "b", hs)
  se <- sqrt(c(.ncvrv(ta, th[[1L]], hs, 0), .ncvrv(tb, th[[2L]], hs, 0),
               .ncvrv(ta - tb, th[[1L]] - th[[2L]], hs, 0)))
  tt <- dd / se[[3L]]
  list(se = se, tt = tt, pv = 2 * stats::pt(-abs(tt), df))
}

# x == v and TRUE, with FALSE where x is NA (x %in% v for one v); .igyes()
# in igh.R is the same for a logical x
.naeq <- function(x, v) !is.na(x) & x == v
