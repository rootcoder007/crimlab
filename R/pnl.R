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
#' @param sep The text between the item and the prefix of the period
#'   (default `"_"`).
#' @param prefix The text before the period's digits (default `"CY"`;
#'   `""` for none).
#' @param pos `"end"` (the period at the end of the name, the default) or
#'   `"start"`.
#' @param long `TRUE` (the default) for wide to long, `FALSE` for long to wide.
#' @param time The name of the period column: made in the long result,
#'   read when `long = FALSE` (default `"time"`).
#' @param keep `NULL` or the names of columns measured once per person,
#'   repeated on each of the person's rows.
#' @param codes `TRUE` (the default) turns labelled codes such as
#'   `"(0) No"` into their numbers, in the item columns and the `keep`
#'   columns alike; `FALSE` keeps the text everywhere.
#' @return With `long = TRUE`, a data frame of one row per person and
#'   period, in the order of the persons and then of the periods: `id`,
#'   `time`, the `keep` columns, then one column per item in the order of
#'   their first column; attribute `"unparsed"` (character, the names left
#'   out; empty when none). `time` is numeric; a code column is numeric, any
#'   other item column keeps its type. Persons are in their order in `d`. With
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
      col[(seq_len(n) - 1L) * k + at[[s]]] <- .pnlcodes(d[[src[[s]]]], codes)
    }
    r[[v]] <- col
  }
  structure(r, unparsed = nm[!ok])
}

#' Criminal careers from a person-period table
#'
#' The criminal career paradigm splits the volume of crime into who takes
#' part (participation), how often those who take part offend
#' (frequency), when they start (onset), how long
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
#' period with an offence; `gap`, the longest time between two successive
#' periods with offences; `chronic`, `total` at least `chr` (5 by
#' default: the "chronic" offenders of Wolfgang, Figlio and Sellin 1972
#' had five or more police contacts). `status` follows a stated rule: `"never"`
#' without an offence; `"desisted"` when the last `k` periods observed
#' (3 by default) hold no offence; `"active"` otherwise. In symbols, with
#' \eqn{y_{it}}{y_it} the offences of person \eqn{i} in observed period
#' \eqn{t} and \eqn{a_i}{a_i} the number of observed periods with
#' \eqn{y_{it} > 0}{y_it > 0}:
#' \deqn{\mathrm{total}_i = \sum_t y_{it}, \quad \mathrm{lambda}_i =
#'   \frac{\mathrm{total}_i}{a_i}, \quad \mathrm{career}_i =
#'   \mathrm{lastoff}_i - \mathrm{onset}_i.}{total = sum_t y_it, lambda =
#'   total / a, career = lastoff - onset.}
#' `lambda` is thus offences per period with an offence, not per period
#' of the career: it leaves out the periods between onset and the last
#' offence that hold none. The individual frequency of Blumstein et al.
#' (1986) is a rate per unit of time active in the career, which counts
#' those periods too; compare the two only with that difference in mind.
#'
#' \strong{Setting and notation.} Persons \eqn{i}, observed periods
#' \eqn{t \in T_i}{t in T_i} (rows with `y` present), \eqn{y_{it} \ge
#' 0}{y_it >= 0}, \eqn{O_i = \{t \in T_i : y_{it} > 0\}}{O_i = {t in T_i
#' : y_it > 0}} with \eqn{a_i = |O_i|}{a_i = |O_i|}; `first`, `last` the
#' least and greatest \eqn{t \in T_i}{t in T_i}, `onset` \eqn{= \min
#' O_i}{= min O_i}, `lastoff` \eqn{= \max O_i}{= max O_i}, `gap` the largest
#' difference \eqn{t_{(m+1)} - t_{(m)}}{t_(m+1) - t_(m)} of successive
#' elements of \eqn{O_i} (`NA` with fewer than two), and `status`
#' `"desisted"` when at least \eqn{k} periods of \eqn{T_i} come after
#' `lastoff`, `"active"` otherwise. `cum` at \eqn{t}: the share of
#' the \eqn{n_t} persons observed at \eqn{t} with \eqn{\min O_i \le
#' t}{min O_i <= t}. Nothing is estimated: no variance or interval.
#'
#' \strong{Algorithm.} One sort of the rows by person and period, one
#' pass per person and one per period: \eqn{O(n \log n)}{O(n log n)}.
#'
#' \strong{Assumptions.} The periods are on one scale (years or ages)
#' and a period without a row or with `y` missing is unobserved, not
#' offence-free; offences are as recorded (arrests or convictions, not
#' all offending).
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
#' earlier observed period; its denominator is those observed in the
#' period, so with persons who enter or leave observation at different
#' periods it can fall from one period to the next), `lambda`, offences
#' per offender in the
#' period, and `rate = prev * lambda`, offences per person, which by age
#' is the aggregate age-crime curve (Farrington 1986). With \eqn{n_t}
#' persons observed in period \eqn{t} and \eqn{o_t} of them offending,
#' \deqn{\mathrm{prev}_t = \frac{o_t}{n_t}, \quad \mathrm{lambda}_t =
#'   \frac{\sum_i y_{it}}{o_t}, \quad \mathrm{rate}_t = \mathrm{prev}_t\,
#'   \mathrm{lambda}_t = \frac{\sum_i y_{it}}{n_t},}{prev = o / n, lambda =
#'   sum y / o, rate = prev lambda = sum y / n,}
#' the split of the aggregate rate into participation and frequency of
#' Blumstein et al. (1986). `top` is the share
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
#'   numbers. Default `"time"`.
#' @param k The clean periods at the end of observation that make a
#'   person a desister: a whole number from 1, 3 by default.
#' @param chr The offences that make a person chronic: a number from 1, 5
#'   by default.
#' @param top The fractions of people, from the most active, whose share
#'   of the offences is reported: numbers above 0, at most 1. Default
#'   `c(0.05, 0.1, 0.2)`.
#' @return An object of class `crcar`, a list: `per`, one row per person
#'   in the order of their first row (`id`, `nobs`, `first`, `last`,
#'   `ever`, `onset`, `lastoff`, `career`, `active`, `total`, `lambda`,
#'   `gap`, `chronic`, `status`; `NA` where not defined, and all but
#'   `nobs`, 0, `NA` for a person with no period observed); `pop`, one row
#'   per period (`time`, `n`, `off`, `prev`, `cum`, `lambda`, `rate`);
#'   `top` (`frac`, `units`, `share`, as [cconc()] gives it; `NULL`
#'   without offences); `stat`, a named vector: `persons` (with a period
#'   observed), `offenders`, `prev`, `lambda` (offences per period with
#'   an offence, all people), `mean` (offences per offender), `chronic`
#'   (persons), `chrshare` (their share of the offences) and `gini`; and
#'   `k`.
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
#' @examplesIf isTRUE(getOption("crimlab.examples"))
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
  if (any(a[["y"]] != floor(a[["y"]]), na.rm = TRUE)) {
    .ckstop(fn, "`y` must name a column of counts from 0, or NA")
  }
  k <- .cknum(k, "k", fn, min = 1, whole = TRUE)
  chr <- .cknum(chr, "chr", fn, min = 1)
  top <- .cknum(top, "top", fn, scalar = FALSE)
  if (any(top <= 0 | top > 1)) {
    .ckstop(fn, "`top` must be fractions above 0 and at most 1")
  }
  per <- .crcper(a, k, chr)
  tot <- per[["total"]][per[["nobs"]] > 0]
  off <- sum(per[["ever"]], na.rm = TRUE)
  cc <- if (sum(tot) > 0) {
    .clas(fn, cconc(tot, fracs = top, nsim = 0))
  }
  chs <- !is.na(per[["chronic"]]) & per[["chronic"]]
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

#' Group-based trajectory model
#'
#' Finds a few groups of people who follow a similar course over age or
#' time, and the polynomial course of each: the group-based trajectory
#' model (Nagin and Land 1993; Nagin 1999, 2005), a finite mixture in
#' which person \eqn{i} belongs to group \eqn{j} with probability
#' \eqn{\pi_j}{pi_j} and, within the group, the outcomes at the periods
#' \eqn{t} are independent with a mean that is a polynomial of degree
#' `deg` in time,
#' \deqn{\eta_{jt} = \beta_{j0} + \beta_{j1} x_t + \dots +
#'   \beta_{j,deg} x_t^{deg},}{eta_jt = b_j0 + b_j1 x_t + ... ,}
#' with \eqn{x_t = (t - c) / s} the period centred on the middle of the
#' range of times and scaled by half its width (so \eqn{x} runs from -1
#' to 1; `center` and `scale` are returned). The person's likelihood is
#' \eqn{\sum_j \pi_j \prod_t f(y_{it} | \eta_{jt})}{sum_j pi_j prod_t f(y_it |
#' eta_jt)}, with \eqn{f}:
#' `"poisson"`, counts with mean \eqn{e^{\eta}}{e^eta}; `"zip"`, the same with
#' a share \eqn{\omega_j}{omega_j} of structural zeros in each group,
#' \eqn{\omega_j = 1 / (1 + e^{-\gamma_j})}{omega_j = 1 / (1 + e^(-gamma_j))}
#' (Jones, Nagin and Roeder 2001
#' give one zero-inflation parameter per group); `"logit"`, 0 and 1 with
#' probability \eqn{1 / (1 + e^{-\eta})}{1 / (1 + e^(-eta))}; `"cnorm"`, a
#' normal with mean
#' \eqn{\eta}{eta} and one standard deviation \eqn{\sigma}{sigma} for all
#' groups,
#' censored below `lo` and above `hi`. Periods with `y` missing are left
#' out of the person's product, so people may be seen in different periods.
#'
#' The fit is the EM algorithm, made deterministic. Start: people are
#' ranked by their mean outcome and cut into `k` groups at the fractions
#' \eqn{(j / k)^a} of the ranking, \eqn{a} = 1 for the first start and
#' 2/3, 3/2, 1/2 and 2 for the further ones (`starts`, at most 5); each
#' group's intercept starts at the link of its mean, the other
#' coefficients at 0, \eqn{\gamma_j}{gamma_j} at -2 and \eqn{\log \sigma}{log
#' sigma} at the
#' log of the standard deviation of `y`. Each iteration sets
#' \eqn{\pi_j}{pi_j} to the mean posterior probability of the group, takes one
#' Newton step on each group's weighted log-likelihood (halved until it
#' does not fall), then for `"cnorm"` one on \eqn{\log \sigma}{log sigma}, and
#' computes the posterior probabilities (E-step). For `"zip"`, whose
#' log-likelihood is not concave in \eqn{\beta_j}{beta_j} and
#' \eqn{\gamma_j}{gamma_j}
#' together, a Hessian \eqn{H} that is not negative definite is shifted
#' to \eqn{H - cI}, with \eqn{c} the first of \eqn{10^{-4}},
#' \eqn{10^{-3}}, ... times its largest absolute diagonal element (at
#' least 1) that makes it so, and the step goes uphill. It stops when the
#' log-likelihood changes by at most `tol` times its size (`conv` 1), or
#' after `maxit` iterations (`conv` 0, with a warning: the result is then
#' the last iterate, not a maximum, to be fitted again with a larger
#' `maxit` or other `starts`); `conv` is also 0, with a warning,
#' when it stops because no step was taken although one promised a gain
#' above `tol`. A parameter whose variance from the information matrix is
#' not positive, as happens away from a maximum, has `NA` for its
#' standard error, `z` and `p`, never 0. The start with the largest
#' log-likelihood is kept. Standard errors are from the observed
#' information, the Hessian of the log-likelihood by central differences
#' of its gradient (the gradient by the identity of Louis 1982, the
#' posterior mean of the complete-data score); the shares' by the delta
#' method from the multinomial logits.
#'
#' To choose `k`, compare `bic` (\eqn{-2 \log L + p \log N}{-2 log L + p log N},
#' \eqn{N}
#' persons, smaller is better; Nagin 2005 writes it as
#' \eqn{\log L - p \log(N) / 2}{log L - p log(N) / 2}, larger is better: the
#' same order) and
#' `aic` across fits. For each group `avepp` is the average posterior
#' probability of those assigned to it and `occ` the odds of correct
#' classification, \eqn{(avepp / (1 - avepp)) / (\pi / (1 - \pi))}{(avepp / (1 -
#' avepp)) / (pi / (1 - pi))};
#' Nagin (2005, chapter 5) asks for an average posterior probability of
#' at least 0.7 and odds of at least 5 (as do Nagin and Odgers 2010).
#' `entropy` is the relative entropy
#' \eqn{1 - \sum_i \sum_j -\tau_{ij} \log \tau_{ij} / (N \log k)}{1 - sum_i
#' sum_j -tau_ij log tau_ij / (N log k)}, 1 for a
#' clean separation (Ramaswamy, DeSarbo, Reibstein and Robinson 1993).
#'
#' \strong{Notation.} Persons \eqn{i = 1, \dots, N}{i = 1, ..., N} with
#' observed periods \eqn{t}, outcomes \eqn{y_{it}}{y_it}, groups \eqn{j =
#' 1, \dots, k}{j = 1, ..., k} with shares \eqn{\pi_j}{pi_j} (multinomial
#' logits against group 1), coefficients \eqn{\beta_j}{beta_j},
#' \eqn{\gamma_j}{gamma_j} (`"zip"`) and \eqn{\log\sigma}{log sigma}
#' (`"cnorm"`); the posterior \deqn{\tau_{ij} = \frac{\pi_j \prod_t
#' f(y_{it} \mid \eta_{jt})}{\sum_l \pi_l \prod_t f(y_{it} \mid
#' \eta_{lt})},}{tau_ij = pi_j prod_t f(y_it | eta_jt) / sum_l pi_l prod_t
#' f(y_it | eta_lt),} a person's `group` the \eqn{j} of largest
#' \eqn{\tau_{ij}}{tau_ij}, `avepp` the mean of \eqn{\tau_{ij}}{tau_ij}
#' over those assigned to \eqn{j}, and \eqn{p} (`npar`) the number of free
#' parameters.
#'
#' \strong{Assumptions.} Within a group the outcomes of a person are
#' independent given time (no serial dependence), the polynomial is the
#' true course, missing periods are missing at random, and the number of
#' groups is fixed in advance; the standard errors are conditional on
#' \eqn{k} and on the maximum found (the likelihood of a mixture has
#' several local maxima, so `starts` matters).
#'
#' The groups are a summary of a continuous spread of courses, not types
#' of people that exist: a model with more groups usually fits better,
#' and groups appear even in data drawn from one continuous distribution
#' (Nagin and Tremblay 2005; Skardhamar 2010). A person's group is an
#' estimate, and the posterior probabilities say how sure it is. Unlike
#' [agemix()], which takes given curves and shares of types and asks
#' what their mixture implies for the aggregate age-crime curve and the
#' covariance between ages, `gbtrj()` estimates the curves and shares
#' from individual data.
#'
#' Errors: those of [crcar()] for `d`, `id`, `y` and `time`; `k` not a
#' whole number from 1 to 10, or above the number of persons; `deg` not a
#' whole number from 0 to 5, or
#' not below the number of distinct times; `starts` not from 1 to 5;
#' `maxit` not a whole number from 1; `tol` not positive; `y` not whole
#' numbers for `"poisson"` and `"zip"`, not 0 or 1 for `"logit"`, or
#' outside `lo` to `hi` for `"cnorm"`; `lo` not below `hi`.
#'
#' @inheritParams crcar
#' @param k The number of groups: a whole number from 1 to 10, 2 by default.
#' @param deg The degree of the polynomials: a whole number from 0 to 5,
#'   2 by default.
#' @param model `"poisson"` (the default), `"zip"`, `"logit"` or
#'   `"cnorm"`.
#' @param lo,hi For `"cnorm"`, the censoring points: `NULL` for the
#'   smallest and the largest `y`.
#' @param starts The number of starts: a whole number from 1 to 5, 1 by default.
#' @param maxit The most iterations of each start: 500 by default.
#' @param tol The relative change of the log-likelihood that ends the
#'   iterations: `1e-10` by default.
#' @return An object of class `gbtrj`, a list: `groups` (`group`,
#'   `share`, `se`, `n` assigned, `avepp`, `occ`); `coef` (`group`,
#'   `term`: `b0` to `b<deg>`, `gamma` for `"zip"`, `logsigma` for
#'   `"cnorm"`; `est`, `se`, `z`, `p`); `post`, one row per person with an
#'   observed period (`id`, `p1` to `p<k>`, `group`); `fit`, one row per
#'   period and group (`time`, `group`, `fit` the expected outcome:
#'   \eqn{e^\eta}{e^eta}, \eqn{(1 - \omega) e^\eta}{(1 - omega) e^eta}, the
#'   probability, or
#'   \eqn{\eta}{eta} for `"cnorm"`; `obs`, the mean outcome of those assigned
#'   to the group, `NA` where none is observed); `stat`, a named vector
#'   (`loglik`, `npar`, `n` persons, `nobs` periods observed, `bic`,
#'   `aic`, `entropy`, `iter`, `conv` 1 when converged, `start`); `model`,
#'   `center` and `scale`.
#' @references
#'   Nagin, D. S. and Land, K. C. (1993). Age, criminal careers, and
#'   population heterogeneity: specification and estimation of a
#'   nonparametric, mixed Poisson model. *Criminology*, 31(3), 327-362.
#'   \doi{10.1111/j.1745-9125.1993.tb01133.x}
#'
#'   Nagin, D. S. (1999). Analyzing developmental trajectories: a
#'   semiparametric, group-based approach. *Psychological Methods*, 4(2),
#'   139-157. \doi{10.1037/1082-989X.4.2.139}
#'
#'   Nagin, D. S. (2005). *Group-Based Modeling of Development*. Harvard
#'   University Press, Cambridge, MA. \doi{10.4159/9780674041318}
#'
#'   Jones, B. L., Nagin, D. S. and Roeder, K. (2001). A SAS procedure
#'   based on mixture models for estimating developmental trajectories.
#'   *Sociological Methods & Research*, 29(3), 374-393.
#'   \doi{10.1177/0049124101029003005}
#'
#'   Nagin, D. S. and Odgers, C. L. (2010). Group-based trajectory
#'   modeling in clinical research. *Annual Review of Clinical
#'   Psychology*, 6(1), 109-138.
#'   \doi{10.1146/annurev.clinpsy.121208.131413}
#'
#'   Nagin, D. S. and Tremblay, R. E. (2005). Developmental trajectory
#'   groups: fact or a useful statistical fiction? *Criminology*, 43(4),
#'   873-904. \doi{10.1111/j.1745-9125.2005.00026.x}
#'
#'   Skardhamar, T. (2010). Distinguishing facts and artifacts in
#'   group-based modeling. *Criminology*, 48(1), 295-320.
#'   \doi{10.1111/j.1745-9125.2010.00185.x}
#'
#'   Ramaswamy, V., DeSarbo, W. S., Reibstein, D. J. and Robinson, W. T.
#'   (1993). An empirical pooling approach for estimating marketing mix
#'   elasticities with PIMS data. *Marketing Science*, 12(1), 103-124.
#'   \doi{10.1287/mksc.12.1.103}
#'
#'   Louis, T. A. (1982). Finding the observed information matrix when
#'   using the EM algorithm. *Journal of the Royal Statistical Society,
#'   Series B*, 44(2), 226-233. \doi{10.1111/j.2517-6161.1982.tb01203.x}
#' @seealso [wdlng()] for the long form; [crcar()] for careers;
#'   [agemix()] for the aggregate curve of a mixture of types.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(7)
#' age <- 12:24
#' lam <- list(low = exp(-2 + 0 * age), peak = exp(1 - 0.08 * (age - 17)^2))
#' d <- do.call(rbind, lapply(1:60, function(i) {
#'   g <- if (i <= 40) "low" else "peak"
#'   data.frame(id = i, age = age, n = rpois(length(age), lam[[g]]))
#' }))
#' r <- gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 2)
#' r$groups
#' r$stat[c("loglik", "bic", "entropy")]
#' head(r$post)
#' try(gbtrj(d, id = "id", y = "n", time = "age", k = 2, deg = 9))
#' @export
gbtrj <- function(
  d,
  id,
  y,
  time = "time",
  k = 2,
  deg = 2,
  model = c("poisson", "zip", "logit", "cnorm"),
  lo = NULL,
  hi = NULL,
  starts = 1,
  maxit = 500,
  tol = 1e-10
) {
  fn <- "gbtrj"
  model <- .ckmarg("model", fn)
  a <- .crcin(d, id, y, time, fn)
  k <- .cknum(k, "k", fn, min = 1, max = 10, whole = TRUE)
  deg <- .cknum(deg, "deg", fn, min = 0, max = 5, whole = TRUE)
  starts <- .cknum(starts, "starts", fn, min = 1, max = 5, whole = TRUE)
  maxit <- .cknum(maxit, "maxit", fn, min = 1, whole = TRUE)
  tol <- .cknum(tol, "tol", fn, positive = TRUE)
  m <- .gbdat(a, model, deg, lo, hi, fn)
  if (k > m[["n"]]) {
    .ckstop(fn, "`k` must be at most the number of persons (%d)", m[["n"]])
  }
  best <- NULL
  for (s in seq_len(starts)) {
    f <- .gbem(m, k, .gbstart(m, k, s), maxit, tol)
    f[["start"]] <- s
    if (is.null(best) || f[["ll"]] > best[["ll"]]) best <- f
  }
  if (best[["stall"]] && best[["conv"]] == 0) {
    warning(fn, ": no step raised the log-likelihood although its gradient ",
            "is not zero; the fit is not a maximum (`conv` is 0).",
            call. = FALSE)
  } else if (best[["conv"]] == 0) {
    warning(fn, ": the fit did not converge in ", format(maxit),
            " iterations (`maxit`); it is not a maximum (`conv` is 0) and ",
            "its standard errors are not those of one.", call. = FALSE)
  }
  .gbout(m, best, a)
}

#' @export
print.gbtrj <- function(x, ...) {
  s <- x[["stat"]]
  cat("gbtrj: ", x[["model"]], ", ", nrow(x[["groups"]]), " groups, ",
      s[["n"]], " persons; log-likelihood ", format(s[["loglik"]]),
      ", BIC ", format(s[["bic"]]), "\n", sep = "")
  print(x[["groups"]], row.names = FALSE)
  print(x[["coef"]], row.names = FALSE)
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

# The data of gbtrj(): the observed periods, the design in x = (t - c) / s,
# the person of each period, and the constant of the likelihood.
.gbdat <- function(a, model, deg, lo, hi, fn) {
  ob <- !is.na(a[["y"]])
  y <- a[["y"]][ob]
  t <- a[["t"]][ob]
  if (!length(y)) .ckstop(fn, "`y` has no observed value")
  if (model %in% c("poisson", "zip") && any(y != floor(y))) {
    .ckstop(fn, "`y` must be whole numbers for model \"%s\"", model)
  }
  if (model == "logit" && !all(y %in% c(0, 1))) {
    .ckstop(fn, "`y` must be 0 or 1 for model \"logit\"")
  }
  lo <- if (is.null(lo)) min(y) else .cknum(lo, "lo", fn)
  hi <- if (is.null(hi)) max(y) else .cknum(hi, "hi", fn)
  if (model == "cnorm" && (lo >= hi || any(y < lo | y > hi))) {
    .ckstop(fn, "`lo` must be below `hi`, with every `y` between them")
  }
  tm <- sort(unique(t))
  if (deg >= length(tm)) {
    .ckstop(fn, "`deg` must be below the number of distinct times, %d",
            length(tm))
  }
  ce <- (tm[[1L]] + tm[[length(tm)]]) / 2
  sc <- if (length(tm) > 1L) (tm[[length(tm)]] - tm[[1L]]) / 2 else 1
  who <- unique(a[["p"]][ob])
  list(model = model, y = y, t = t, X = .gbx((t - ce) / sc, deg),
       pi = match(a[["p"]][ob], who), n = length(who), who = who,
       q = deg + 1L, lo = lo, hi = hi, center = ce, scale = sc, tm = tm,
       cst = if (model %in% c("poisson", "zip")) -sum(lgamma(y + 1)) else 0)
}

# The powers 0 to deg of x, each the one before times x.
.gbx <- function(x, deg) {
  X <- matrix(1, length(x), deg + 1L)
  for (p in seq_len(deg)) X[, p + 1L] <- X[, p] * x
  X
}

# The linear predictor X b, column by column.
.gbeta <- function(X, b) {
  e <- X[, 1L] * b[[1L]]
  for (p in seq_len(ncol(X) - 1L)) e <- e + X[, p + 1L] * b[[p + 1L]]
  e
}

# log(1 + exp(x)) without overflow.
.gbl1p <- function(x) {
  ifelse(x > 0, x + log1p(exp(-x)), log1p(exp(x)))
}

# Each period's log-density l and its derivatives in eta (g1, h11) and,
# for "zip" and "cnorm", in the second parameter z (gamma of the group,
# or log sigma): g2, h22, h12.
.gbobs <- function(m, eta, z = 0) {
  y <- m[["y"]]
  switch(
    m[["model"]],
    poisson = {
      la <- exp(eta)
      list(l = y * eta - la, g1 = y - la, h11 = -la)
    },
    logit = {
      p <- 1 / (1 + exp(-eta))
      list(l = y * eta - .gbl1p(eta), g1 = y - p, h11 = -p * (1 - p))
    },
    zip = .gbzip(y, eta, z),
    .gbcn(m, y, eta, z)
  )
}

# The zero-inflated Poisson of .gbobs(); z = gamma, omega = plogis(z).
.gbzip <- function(y, eta, z) {
  la <- exp(eta)
  om <- 1 / (1 + exp(-z))
  s <- z + la
  a <- 1 / (1 + exp(-s))
  b <- 1 / (1 + exp(s))
  y0 <- y == 0
  l0 <- pmax(z, -la) + log1p(exp(-abs(s))) - .gbl1p(z)
  list(
    l = ifelse(y0, l0, y * eta - la - .gbl1p(z)),
    g1 = ifelse(y0, -la * b, y - la),
    h11 = ifelse(y0, -la * b + la * la * a * b, -la),
    g2 = ifelse(y0, a - om, -om),
    h22 = ifelse(y0, a * b - om * (1 - om), -om * (1 - om)),
    h12 = ifelse(y0, la * a * b, 0)
  )
}

# The censored normal of .gbobs(); z = log sigma.
.gbcn <- function(m, y, eta, z) {
  sg <- exp(z)
  w <- (y - eta) / sg
  lt <- y <= m[["lo"]]
  rt <- y >= m[["hi"]]
  u <- ifelse(lt, (m[["lo"]] - eta) / sg, (eta - m[["hi"]]) / sg)
  lp <- stats::pnorm(u, log.p = TRUE)
  r <- exp(-0.5 * u * u - 0.918938533204672742 - lp)
  ce <- lt | rt
  sgn <- ifelse(lt, -1, 1)
  list(
    l = ifelse(ce, lp, -z - 0.5 * w * w - 0.918938533204672742),
    g1 = ifelse(ce, sgn * r / sg, w / sg),
    h11 = ifelse(ce, -r * (u + r) / (sg * sg), -1 / (sg * sg)),
    g2 = ifelse(ce, -u * r, w * w - 1),
    h22 = ifelse(ce, u * r - u * u * r * (u + r), -2 * w * w),
    h12 = ifelse(ce, sgn * (u * r * (u + r) / sg - r / sg), -2 * w / sg)
  )
}

# The E-step: each person's log-likelihood in each group, the posterior
# probabilities tau and the log-likelihood (without its constant).
.gbe <- function(m, par) {
  k <- length(par[["pi"]])
  a <- matrix(0, m[["n"]], k)
  for (j in seq_len(k)) {
    o <- .gbobs(m, .gbeta(m[["X"]], par[["b"]][, j]), .gbz(par, j))
    a[, j] <- log(par[["pi"]][[j]]) +
      as.numeric(rowsum(o[["l"]], m[["pi"]], reorder = TRUE))
  }
  mx <- a[, 1L]
  for (j in seq_len(k - 1L)) mx <- pmax(mx, a[, j + 1L])
  e <- exp(a - mx)
  s <- rowSums(e)
  list(tau = e / s, ll = sum(mx + log(s)))
}

# The second parameter of group j: gamma, log sigma, or none.
.gbz <- function(par, j) {
  switch(par[["kind"]], zip = par[["g"]][[j]], cnorm = par[["phi"]], 0)
}

# The weighted log-likelihood of group j with coefficients th (b, then
# gamma for "zip"), its gradient and Hessian.
.gbq <- function(m, par, j, th, w, deriv = TRUE) {
  q <- m[["q"]]
  z <- if (par[["kind"]] == "zip") th[[q + 1L]] else .gbz(par, j)
  o <- .gbobs(m, .gbeta(m[["X"]], th[seq_len(q)]), z)
  r <- list(q = sum(w * o[["l"]]), o = o)
  if (!deriv) {
    return(r)
  }
  X <- m[["X"]]
  zp <- par[["kind"]] == "zip"
  np <- q + zp
  g <- numeric(np)
  h <- matrix(0, np, np)
  for (p in seq_len(q)) {
    g[[p]] <- sum(w * o[["g1"]] * X[, p])
    for (s in seq_len(q)) h[p, s] <- sum(w * o[["h11"]] * X[, p] * X[, s])
    if (zp) {
      h[p, np] <- sum(w * o[["h12"]] * X[, p])
      h[np, p] <- h[p, np]
    }
  }
  if (zp) {
    g[[np]] <- sum(w * o[["g2"]])
    h[np, np] <- sum(w * o[["h22"]])
  }
  r[["g"]] <- g
  r[["h"]] <- h
  r
}

# The M-step: the shares, one Newton step for each group (halved until the
# weighted log-likelihood does not fall), and one for log sigma. stall:
# a group took no step although the step promised more than tol.
.gbm <- function(m, par, tau, tol) {
  k <- ncol(tau)
  par[["pi"]] <- colSums(tau) / m[["n"]]
  q <- m[["q"]]
  zp <- par[["kind"]] == "zip"
  par[["stall"]] <- FALSE
  for (j in seq_len(k)) {
    w <- tau[m[["pi"]], j]
    th <- c(par[["b"]][, j], if (zp) par[["g"]][[j]])
    r <- .gbq(m, par, j, th, w)
    st <- .gbstep(r[["h"]], r[["g"]], zp)
    v <- .gbhalf(function(v) .gbq(m, par, j, v, w, FALSE)[["q"]], th, st,
                 r[["q"]])
    if (!is.null(st) && identical(v, th) &&
          -sum(r[["g"]] * st) > tol * (abs(r[["q"]]) + tol)) {
      par[["stall"]] <- TRUE
    }
    par[["b"]][, j] <- v[seq_len(q)]
    if (zp) par[["g"]][[j]] <- v[[q + 1L]]
  }
  if (par[["kind"]] == "cnorm") par <- .gbsig(m, par, tau)
  par
}

# st with h st = g, th - st the Newton step. The zero-inflated
# log-likelihood is not concave in b and gamma together: where -h is not
# positive definite, h - c I in its place, c from 1e-4 times the largest
# |h_ii| (at least 1e-4) up by tens until it is, so th - st goes uphill.
.gbstep <- function(h, g, zip) {
  if (zip && all(is.finite(h))) {
    n <- length(g)
    c <- 0
    for (i in 0:60) {
      if (.gbnd(h - c * diag(n))) {
        break
      }
      c <- if (i == 0L) 1e-4 * max(abs(diag(h)), 1) else 10 * c
    }
    h <- h - c * diag(n)
  }
  .gbsolve(h, g)
}

# TRUE when -h is positive definite: its Cholesky factor has positive
# pivots.
.gbnd <- function(h) {
  n <- nrow(h)
  L <- matrix(0, n, n)
  for (j in seq_len(n)) {
    for (i in j:n) {
      s <- -h[i, j]
      for (p in seq_len(j - 1L)) s <- s - L[i, p] * L[j, p]
      if (i == j) {
        if (s <= 0) {
          return(FALSE)
        }
        L[j, j] <- sqrt(s)
      } else {
        L[i, j] <- s / L[j, j]
      }
    }
  }
  TRUE
}

# One Newton step on log sigma, all groups together.
.gbsig <- function(m, par, tau) {
  qf <- function(phi) {
    p2 <- par
    p2[["phi"]] <- phi
    s <- c(0, 0, 0)
    for (j in seq_len(ncol(tau))) {
      w <- tau[m[["pi"]], j]
      o <- .gbobs(m, .gbeta(m[["X"]], par[["b"]][, j]), phi)
      s <- s + c(sum(w * o[["l"]]), sum(w * o[["g2"]]), sum(w * o[["h22"]]))
    }
    s
  }
  s <- qf(par[["phi"]])
  st <- if (s[[3L]] < 0) s[[2L]] / s[[3L]]
  par[["phi"]] <- .gbhalf(function(v) qf(v)[[1L]], par[["phi"]], st,
                          s[[1L]])
  par
}

# th - t * st for the largest t in 1, 1/2, ..., 2^-30 whose value f is not
# below q0; th itself when none is (or there is no step).
.gbhalf <- function(f, th, st, q0) {
  if (is.null(st)) {
    return(th)
  }
  t <- 1
  for (i in 0:30) {
    v <- th - t * st
    fv <- f(v)
    if (!is.na(fv) && fv >= q0) {
      return(v)
    }
    t <- t / 2
  }
  th
}

# The solution of A x = b by Gaussian elimination with partial pivoting
# (the first largest pivot); NULL when A is singular.
.gbsolve <- function(A, b) {
  n <- length(b)
  for (c in seq_len(n)) {
    cl <- abs(A[c:n, c])
    if (!all(is.finite(cl))) {
      return(NULL)
    }
    p <- c - 1L + which.max(cl)
    if (cl[[p - c + 1L]] < 1e-300) {
      return(NULL)
    }
    if (p != c) {
      A[c(c, p), ] <- A[c(p, c), ]
      b[c(c, p)] <- b[c(p, c)]
    }
    for (r in seq_len(n - c) + c) {
      f <- A[r, c] / A[c, c]
      for (s in c:n) A[r, s] <- A[r, s] - f * A[c, s]
      b[[r]] <- b[[r]] - f * b[[c]]
    }
  }
  x <- numeric(n)
  for (r in rev(seq_len(n))) {
    v <- b[[r]]
    for (s in seq_len(n - r) + r) v <- v - A[r, s] * x[[s]]
    x[[r]] <- v / A[r, r]
  }
  if (all(is.finite(x))) x
}

# Start s: people ranked by their mean outcome (ties in their order), cut
# into k groups at the fractions (j / k)^a; the groups' starting values.
.gbstart <- function(m, k, s) {
  n <- m[["n"]]
  y <- m[["y"]]
  mu <- as.numeric(rowsum(y, m[["pi"]], reorder = TRUE)) /
    tabulate(m[["pi"]], n)
  r <- integer(n)
  r[order(mu, seq_len(n))] <- seq_len(n)
  e <- c(1, 2 / 3, 3 / 2, 1 / 2, 2)[[s]]
  g <- rep(1L, n)
  for (j in seq_len(k - 1L)) {
    g <- g + ((r - 0.5) / n >= (j / k)^e)
  }
  tau <- matrix(0, n, k)
  tau[cbind(seq_len(n), g)] <- 1
  gm <- g[m[["pi"]]]
  b <- matrix(0, m[["q"]], k)
  for (j in seq_len(k)) {
    v <- if (any(gm == j)) sum(y[gm == j]) / sum(gm == j) else
      sum(y) / length(y)
    b[1L, j] <- switch(
      m[["model"]],
      cnorm = v,
      logit = log(min(max(v, 0.05), 0.95) / (1 - min(max(v, 0.05), 0.95))),
      log(max(v, 0.05))
    )
  }
  ny <- length(y)
  sd <- if (ny > 1L) sqrt(sum((y - sum(y) / ny)^2) / (ny - 1)) else 0
  par <- list(kind = m[["model"]], b = b, g = rep(-2, k),
              phi = if (sd > 0) log(sd) else 0, pi = rep(1 / k, k))
  list(par = par, tau = tau)
}

# The EM iterations from a start.
.gbem <- function(m, k, st, maxit, tol) {
  par <- st[["par"]]
  tau <- st[["tau"]]
  llo <- -Inf
  conv <- 0
  for (it in seq_len(maxit)) {
    par <- .gbm(m, par, tau, tol)
    e <- .gbe(m, par)
    tau <- e[["tau"]]
    if (it > 1L && abs(e[["ll"]] - llo) <= tol * (abs(llo) + tol)) {
      conv <- if (par[["stall"]]) 0 else 1
      break
    }
    llo <- e[["ll"]]
  }
  list(par = par, tau = tau, ll = e[["ll"]], iter = it, conv = conv,
       stall = par[["stall"]])
}

# The parameters as one vector: each group's b (and gamma), log sigma,
# then the logits of the shares against the first group.
.gbvec <- function(par) {
  k <- length(par[["pi"]])
  v <- NULL
  for (j in seq_len(k)) {
    v <- c(v, par[["b"]][, j], if (par[["kind"]] == "zip") par[["g"]][[j]])
  }
  if (par[["kind"]] == "cnorm") v <- c(v, par[["phi"]])
  c(v, log(par[["pi"]][-1L] / par[["pi"]][[1L]]))
}

# .gbvec() undone.
.gbunvec <- function(v, par, q) {
  k <- length(par[["pi"]])
  zp <- par[["kind"]] == "zip"
  at <- 0L
  for (j in seq_len(k)) {
    par[["b"]][, j] <- v[at + seq_len(q)]
    at <- at + q
    if (zp) {
      par[["g"]][[j]] <- v[[at + 1L]]
      at <- at + 1L
    }
  }
  if (par[["kind"]] == "cnorm") {
    par[["phi"]] <- v[[at + 1L]]
    at <- at + 1L
  }
  ea <- exp(c(0, v[at + seq_len(k - 1L)]))
  par[["pi"]] <- ea / sum(ea)
  par
}

# The gradient of the log-likelihood at v (Louis: the posterior mean of
# the complete-data score).
.gbgrad <- function(m, par, v) {
  par <- .gbunvec(v, par, m[["q"]])
  tau <- .gbe(m, par)[["tau"]]
  k <- ncol(tau)
  g <- NULL
  gp <- 0
  for (j in seq_len(k)) {
    w <- tau[m[["pi"]], j]
    th <- c(par[["b"]][, j], if (par[["kind"]] == "zip") par[["g"]][[j]])
    o <- .gbq(m, par, j, th, w, FALSE)[["o"]]
    for (p in seq_len(m[["q"]])) g <- c(g, sum(w * o[["g1"]] * m[["X"]][, p]))
    if (par[["kind"]] == "zip") g <- c(g, sum(w * o[["g2"]]))
    if (par[["kind"]] == "cnorm") gp <- gp + sum(w * o[["g2"]])
  }
  if (par[["kind"]] == "cnorm") g <- c(g, gp)
  c(g, colSums(tau)[-1L] - m[["n"]] * par[["pi"]][-1L])
}

# The covariance of the parameters: minus the inverse of the Hessian by
# central differences of the gradient (NULL when it cannot be inverted).
.gbvcov <- function(m, par) {
  v <- .gbvec(par)
  np <- length(v)
  h <- matrix(0, np, np)
  for (i in seq_len(np)) {
    d <- 1e-4 * max(1, abs(v[[i]]))
    e <- numeric(np)
    e[[i]] <- d
    h[, i] <- (.gbgrad(m, par, v + e) - .gbgrad(m, par, v - e)) / (2 * d)
  }
  h <- (h + t(h)) / 2
  out <- matrix(NA_real_, np, np)
  for (i in seq_len(np)) {
    e <- numeric(np)
    e[[i]] <- 1
    x <- .gbsolve(-h, e)
    if (is.null(x)) {
      return(NULL)
    }
    out[, i] <- x
  }
  out
}

# The result of gbtrj() from the best start.
.gbout <- function(m, f, a) {
  par <- f[["par"]]
  tau <- f[["tau"]]
  k <- ncol(tau)
  n <- m[["n"]]
  ll <- f[["ll"]] + m[["cst"]]
  vc <- .gbvcov(m, par)
  v <- .gbvec(par)
  np <- length(v)
  # a variance that is not positive (an information matrix that is
  # singular or indefinite, as away from a maximum) gives no standard error
  dv <- if (is.null(vc)) rep(NA_real_, np) else diag(vc)
  se <- rep(NA_real_, np)
  ok <- is.finite(dv) & dv > 0
  se[ok] <- sqrt(dv[ok])
  g <- max.col(tau, ties.method = "first")
  cnt <- tabulate(g, k)
  pp <- vapply(seq_len(k), function(j) {
    if (cnt[[j]] > 0L) sum(tau[g == j, j]) / cnt[[j]] else NA_real_
  }, 0)
  # 1 - avepp as the mean posterior of the other groups: near avepp = 1,
  # 1 - pp kept only the last digits of pp, and the odds of correct
  # classification differed with them by 1e-9 between C libraries
  qq <- vapply(seq_len(k), function(j) {
    if (cnt[[j]] > 0L) sum(tau[g == j, -j]) / cnt[[j]] else NA_real_
  }, 0)
  sh <- par[["pi"]]
  occ <- if (k > 1L) (pp / qq) / (sh / (1 - sh)) else NA_real_
  tl <- tau[tau > 0]
  ent <- if (k > 1L) 1 - sum(-tl * log(tl)) / (n * log(k)) else NA_real_
  post <- data.frame(id = a[["id"]][m[["who"]]])
  for (j in seq_len(k)) post[[paste0("p", j)]] <- tau[, j]
  post[["group"]] <- g
  groups <- data.frame(group = seq_len(k), share = sh,
                       se = .gbsese(sh, vc, np, k), n = cnt, avepp = pp,
                       occ = occ)
  stat <- c(loglik = ll, npar = np, n = n, nobs = length(m[["y"]]),
            bic = -2 * ll + np * log(n), aic = -2 * ll + 2 * np,
            entropy = ent, iter = f[["iter"]], conv = f[["conv"]],
            start = f[["start"]])
  structure(
    list(groups = groups, coef = .gbcoef(m, par, v, se), post = post,
         fit = .gbfit(m, par, g), stat = stat, model = m[["model"]],
         center = m[["center"]], scale = m[["scale"]]),
    class = "gbtrj"
  )
}

# The standard errors of the shares by the delta method.
.gbsese <- function(sh, vc, np, k) {
  if (k == 1L) {
    return(0)
  }
  if (is.null(vc)) {
    return(rep(NA_real_, k))
  }
  ia <- np - k + 1L + seq_len(k - 1L)
  va <- vc[ia, ia, drop = FALSE]
  vapply(seq_len(k), function(j) {
    jv <- sh[[j]] * ((j == seq_len(k - 1L) + 1L) - sh[-1L])
    s <- 0
    for (l in seq_len(k - 1L)) {
      for (r in seq_len(k - 1L)) s <- s + jv[[l]] * va[l, r] * jv[[r]]
    }
    if (is.finite(s) && s > 0) sqrt(s) else NA_real_
  }, 0)
}

# The table of coefficients.
.gbcoef <- function(m, par, v, se) {
  k <- length(par[["pi"]])
  q <- m[["q"]]
  zp <- par[["kind"]] == "zip"
  tm <- c(paste0("b", seq_len(q) - 1L), if (zp) "gamma")
  grp <- rep(seq_len(k), each = length(tm))
  term <- rep(tm, k)
  if (par[["kind"]] == "cnorm") {
    grp <- c(grp, NA_integer_)
    term <- c(term, "logsigma")
  }
  i <- seq_along(term)
  z <- v[i] / se[i]
  data.frame(group = grp, term = term, est = v[i], se = se[i], z = z,
             p = 2 * stats::pnorm(-abs(z)))
}

# The fitted curve of each group at each period, and the mean outcome of
# those assigned to the group.
.gbfit <- function(m, par, g) {
  tm <- m[["tm"]]
  X <- .gbx((tm - m[["center"]]) / m[["scale"]], m[["q"]] - 1L)
  gm <- g[m[["pi"]]]
  out <- lapply(seq_along(par[["pi"]]), function(j) {
    e <- .gbeta(X, par[["b"]][, j])
    f <- switch(
      par[["kind"]],
      poisson = exp(e),
      zip = (1 - 1 / (1 + exp(-par[["g"]][[j]]))) * exp(e),
      logit = 1 / (1 + exp(-e)),
      e
    )
    ob <- vapply(tm, function(s) {
      u <- gm == j & m[["t"]] == s
      if (any(u)) sum(m[["y"]][u]) / sum(u) else NA_real_
    }, 0)
    data.frame(time = tm, group = j, fit = f, obs = ob)
  })
  do.call(rbind, out)
}
