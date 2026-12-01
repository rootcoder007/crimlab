#' Was the review held, and in time?
#'
#' A stay in a restrictive unit is to be reviewed by a set day. `rvwtim()`
#' takes the length of each stay and the day of its first review, and gives
#' how many stays of each length were never reviewed, how many of those past
#' the day a review was due had none, and how long the reviews that were
#' held took. Sprott, Doob and Iftene (2021, Tables 2 and 15) asked this of
#' the reviews by Independent External Decision Makers of stays in Canada's
#' Structured Intervention Units; the question is the same for any review a
#' rule sets a day for (a bail review, a segregation review, a hearing).
#'
#' A stay still open is entered with its length to the day the data end.
#' The shares carry exact (Clopper-Pearson) intervals.
#'
#' @details
#' With stay lengths \eqn{L_i}, first reviews \eqn{F_i} (`NA`: never),
#' due day \eqn{\delta}{due} and cuts \eqn{c_1 < \dots < c_q}{c_1 < ... <
#' c_q}, stay \eqn{i} is in band \eqn{1 + \#\{l : L_i > c_l\}}{1 + #{l :
#' L_i > c_l}} ("up to \eqn{c_1}", "over \eqn{c_l} to \eqn{c_{l+1}}{c_(l+1)}",
#' "over \eqn{c_q}"). In each band and group, `share` is \eqn{k/n} with
#' \eqn{k} the stays never reviewed; in `sum`, `past` counts \eqn{L_i >
#' \delta}{L_i > due}, `share` is the share of those never reviewed,
#' `late` counts \eqn{F_i > \delta}{F_i > due} and `med` is the median of
#' the \eqn{F_i} observed. Each share of \eqn{k} of \eqn{n} has the
#' Clopper-Pearson interval
#' \deqn{\Big[B^{-1}\big(\tfrac{\alpha}{2}; k, n - k + 1\big),\
#' B^{-1}\big(1 - \tfrac{\alpha}{2}; k + 1, n - k\big)\Big],}{[qbeta(a / 2,
#' k, n - k + 1), qbeta(1 - a / 2, k + 1, n - k)],}
#' \eqn{B^{-1}(\cdot; a, b)}{qbeta(., a, b)} the beta quantile, \eqn{\alpha =
#' 1 -}{alpha = 1 -} `level`, the lower limit 0 when \eqn{k = 0} and the upper 1
#' when
#' \eqn{k = n} (`NA` for \eqn{n = 0}); exact in coverage at least
#' `level`, and conservative.
#' The median of the review day is over the stays reviewed only: stays
#' still open and not yet reviewed are censored, and that median is not a
#' Kaplan-Meier estimate of the time to review.
#'
#' Notation as above, stays \eqn{i} in groups \eqn{g} (`by`).
#' Algorithm: one pass per band and group, beta quantiles for the
#' limits; nothing is iterated. Assumptions: the stays are independent
#' trials for the intervals (repeated stays of one person are not), the
#' recorded review day is the day it was held, and an open stay's length
#' runs to the end of the data.
#'
#' @param first The day of the stay on which it was first reviewed, `NA` for
#'   a stay never reviewed: numbers from 0.
#' @param due The day by which a review is due: one number above 0.
#' @inheritParams mndla
#' @param by `NULL` (the default) for all stays as one group, or the group
#'   of each stay: labels.
#' @param level The level of the exact intervals: one number between 0 and
#'   1 (default 0.95).
#' @param cuts `NULL` (two bands of length, up to `due` and over it) or the
#'   lengths that part the bands: increasing numbers above 0.
#' @return A list: `cov`, a data frame with one row per group (then
#'   `"all"`) and band of length (`group`, `band`, `n`, `rev` the stays
#'   reviewed, `never`, `share` the share never reviewed, `lo`, `hi`);
#'   `sum`, one row per group (`group`, `n`, `rev`, `past` the stays longer
#'   than `due`, `pastnever` those of them never reviewed, `share`, `lo`,
#'   `hi`, `late` the stays first reviewed after `due`, `med` the median
#'   day of the first review); `due`; and `level`.
#' @references
#'   Sprott, J. B., Doob, A. N. and Iftene, A. (2021). *Do Independent
#'   External Decision Makers Ensure that "An Inmate's Confinement in a
#'   Structured Intervention Unit Is to End as Soon as Possible"?
#'   \[Corrections and Conditional Release Act, Section 33\]*. Reports and
#'   Public Policy Documents 51, Schulich School of Law, Dalhousie
#'   University, 10 May 2021.
#'   <https://digitalcommons.schulichlaw.dal.ca/reports/51/>
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' days <- c(12, 40, 75, 90, 130, 150, 64, 20)
#' first <- c(NA, 31, 48, NA, 61, NA, 33, NA)
#' rvwtim(days, first, due = 60, cuts = c(60, 120))
#' @export
rvwtim <- function(days, first, due, by = NULL, cuts = NULL, level = 0.95) {
  fn <- "rvwtim"
  n <- .sdnum(days, "days", fn)
  if (length(first) != n || !(is.numeric(first) || all(is.na(first))) ||
        any(first < 0, na.rm = TRUE)) {
    stop("rvwtim: `first` must be numbers from 0 (NA: never reviewed), ",
         "one per stay.", call. = FALSE)
  }
  if (!.pnum1(due, .Machine$double.xmin)) {
    stop("rvwtim: `due` must be one number above 0.", call. = FALSE)
  }
  if (is.null(cuts)) cuts <- due
  .sdcuts(cuts, fn, Inf)
  g <- .sdgrp(by, n, fn)
  a <- 1 - .sdlev(level, fn)
  first <- as.numeric(first)
  rev <- !is.na(first)
  lab <- .sdband(cuts)
  bnd <- 1L + rowSums(outer(days, cuts, ">"))
  cov <- do.call(rbind, lapply(g$lev, function(k) {
    s <- g$all(k)
    nn <- tabulate(bnd[s], length(lab))
    rv <- tabulate(bnd[s & rev], length(lab))
    ci <- .sdcp(nn - rv, nn, a)
    data.frame(group = k, band = lab, n = nn, rev = rv, never = nn - rv,
               share = ci$share, lo = ci$lo, hi = ci$hi,
               stringsAsFactors = FALSE)
  }))
  sm <- do.call(rbind, lapply(g$lev, function(k) {
    s <- g$all(k)
    past <- s & days > due
    ci <- .sdcp(sum(past & !rev), sum(past), a)
    data.frame(group = k, n = sum(s), rev = sum(s & rev), past = sum(past),
               pastnever = sum(past & !rev), share = ci$share, lo = ci$lo,
               hi = ci$hi, late = sum(s & rev & first > due, na.rm = TRUE),
               med = if (any(s & rev)) stats::median(first[s & rev]) else
                 NA_real_, stringsAsFactors = FALSE)
  }))
  list(cov = cov, sum = sm, due = due, level = level)
}

#' Days on which an entitlement was missed
#'
#' The law may give a person held in a restrictive unit something every
#' day: hours out of the cell, time with other people. `entcmp()` takes,
#' for each stay, the percentage of its days on which that was missed, and
#' gives the stays by how often it was missed, the share that missed it
#' every day, and the share of all days missed. With the hours received on
#' the days it was missed, it shows how far short those days fell; with the
#' percentage of days the person refused, how many stays missed more days
#' than refusal accounts for. These are the tables of Sprott and Doob
#' (2021, Tables 6, 7, 14, 17 and 21) on the four hours out of cell and the
#' two hours of human contact in Canada's Structured Intervention Units.
#'
#' @details
#' With \eqn{m_i} = `miss` and cuts \eqn{c_1 < \dots < c_q}{c_1 < ... <
#' c_q}, stay \eqn{i} is in band "0" when \eqn{m_i = 0}, "100" when
#' \eqn{m_i = 100}, and otherwise in band \eqn{1 + \#\{l : m_i > c_l\}}{1
#' + #{l : m_i > c_l}} of "over 0 to \eqn{c_1}", ..., "over \eqn{c_q} to
#' under 100". In `sum`, `share` is the share \eqn{k/n} of stays with
#' \eqn{m_i = 100}, with the Clopper-Pearson interval `lo`, `hi`,
#' \deqn{\Big[B^{-1}\big(\tfrac{\alpha}{2}; k, n - k + 1\big),\
#' B^{-1}\big(1 - \tfrac{\alpha}{2}; k + 1, n - k\big)\Big],}{[qbeta(a / 2,
#' k, n - k + 1), qbeta(1 - a / 2, k + 1, n - k)],}
#' \eqn{B^{-1}(\cdot; a, b)}{qbeta(., a, b)} the beta quantile, \eqn{\alpha =
#' 1 -}{alpha = 1 -} `level`, the lower limit 0 when \eqn{k = 0} and the upper 1
#' when
#' \eqn{k = n} (`NA` for \eqn{n = 0}); exact in coverage at least
#' `level`, and conservative.
#' `half` counts \eqn{m_i \ge 50}{m_i >= 50}, and, with stay lengths
#' \eqn{d_i},
#' \deqn{\mathrm{dayshr} = \frac{\sum_i m_i d_i}{100 \sum_i d_i},}{dayshr =
#' sum m_i d_i / (100 sum d_i),}
#' the share of all days of the group's stays on which the entitlement
#' was missed (each stay weighted by its length). Stays are taken as
#' independent for the intervals (the assumption of the exact interval);
#' repeated stays of one person are not. Notation: stays \eqn{i} with
#' \eqn{m_i}, \eqn{d_i}, groups \eqn{g}; `net` counts \eqn{m_i >
#' r_i}{m_i > r_i}, \eqn{r_i} = `ref`, and `most` \eqn{r_i > 50}{r_i > 50}.
#' Algorithm: one pass per group; closed forms and beta quantiles.
#'
#' @param miss The percentage of the days of each stay on which the
#'   entitlement was missed: numbers from 0 to 100.
#' @param days `NULL` (the default; `dayshr` is then `NA`), or the length
#'   of each stay in days (numbers from 0),
#'   for the share of all days missed.
#' @param hours `NULL` (the default; no `hrs`), or the hours received on
#'   average on the days the
#'   entitlement was missed (numbers from 0; `NA` where none was missed).
#' @param ref `NULL` (the default; no `ref` table), or the percentage of
#'   the days of each stay on which
#'   the person refused: numbers from 0 to 100.
#' @param cuts The percentages that part the bands between never and
#'   always: increasing numbers above 0 and below 100 (default `c(20, 50)`).
#' @inheritParams rvwtim
#' @return A list: `tab`, a data frame with one row per group (then
#'   `"all"`) and band (`group`, `band`, `n`, `share`); `sum`, one row per
#'   group (`group`, `n`, `none` the stays that never missed, `all` those
#'   that missed every day, `share` their share, `lo`, `hi`, `half` the
#'   stays that missed on half their days or more, `dayshr` the share of
#'   all days missed, `NA` without `days`); `hrs` (with `hours`), the stays
#'   that missed some day, in bands of the hours they received cut at 0.5,
#'   1, 2 and 3 (`band`, `n`, `share`); `ref`
#'   (with `ref`), one row per group (`group`, `n`, `most` the stays that
#'   refused on more than half their days, `net` those that missed on more
#'   days than they refused); and `level`.
#' @references
#'   Sprott, J. B. and Doob, A. N. (2021). *Solitary Confinement, Torture,
#'   and Canada's Structured Intervention Units*. University of Toronto,
#'   Centre for Criminology and Sociolegal Studies, 23 February 2021.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' miss <- c(100, 100, 80, 45, 10, 0, 100, 60)
#' entcmp(miss, days = c(20, 35, 16, 40, 18, 5, 62, 30),
#'        hours = c(0.4, 1.5, 2.2, 3, 3.5, NA, 0.8, 1),
#'        ref = c(10, 100, 5, 0, 0, 0, 30, 60))
#' @export
entcmp <- function(miss, days = NULL, by = NULL, hours = NULL, ref = NULL,
                   cuts = c(20, 50), level = 0.95) {
  fn <- "entcmp"
  n <- .sdpct(miss, "miss", fn)
  if (!is.null(days) && .sdnum(days, "days", fn) != n) .sdlen("days", fn)
  .sdcuts(cuts, fn, 100)
  g <- .sdgrp(by, n, fn)
  a <- 1 - .sdlev(level, fn)
  lab <- c("0", .sdband(cuts, 100), "100")
  bnd <- 2L + rowSums(outer(miss, cuts, ">"))
  bnd[miss == 0] <- 1L
  bnd[miss == 100] <- length(lab)
  tab <- do.call(rbind, lapply(g$lev, function(k) {
    s <- g$all(k)
    nn <- tabulate(bnd[s], length(lab))
    data.frame(group = k, band = lab, n = nn, share = nn / sum(s),
               stringsAsFactors = FALSE)
  }))
  sm <- do.call(rbind, lapply(g$lev, function(k) {
    s <- g$all(k)
    ci <- .sdcp(sum(s & miss == 100), sum(s), a)
    data.frame(group = k, n = sum(s), none = sum(s & miss == 0),
               all = sum(s & miss == 100), share = ci$share, lo = ci$lo,
               hi = ci$hi, half = sum(s & miss >= 50),
               dayshr = if (is.null(days)) NA_real_ else
                 sum(miss[s] * days[s]) / (100 * sum(days[s])),
               stringsAsFactors = FALSE)
  }))
  out <- list(tab = tab, sum = sm)
  if (!is.null(hours)) out$hrs <- .enthrs(hours, miss, n)
  if (!is.null(ref)) out$ref <- .entref(ref, miss, n, g)
  out$level <- level
  out
}

#' Do decision makers decide alike?
#'
#' When cases are shared among several decision makers (reviewers, judges,
#' panels), the share of their decisions that go one way should differ by
#' no more than chance if the cases are alike. `dmvar()` gives each
#' decision maker's rate with its exact interval and the share of all such
#' decisions that are theirs, the chi-square test that the rates are equal,
#' the same test without the decision makers who decided few cases, and the
#' test with each decision maker left out in turn, which shows whether one
#' of them makes the difference. Sprott, Doob and Iftene (2021, Tables 10
#' and 11) found the share of reviews that kept a person in a Structured
#' Intervention Unit to run from 37.5% to over 75% across twelve decision
#' makers, with and without the one who had decided fewest.
#'
#' Notation as below; the leave-one-out row of decision maker \eqn{j} is
#' the same test on the others. Algorithm: one tabulation, closed forms,
#' \eqn{O(n + m^2)}{O(n + m^2)}. Assumptions: the cases are independent
#' and assigned to decision makers without regard to their features (as
#' if at random); the chi-square reference is asymptotic.
#'
#' The test takes the cases as shared without regard to who decides; where
#' they are not, a difference may be one of the cases and not of the
#' decision makers ([jdgiv()] and [jmono()] treat that question).
#'
#' The test is Pearson's chi-square on the table of decisions by decision
#' maker: with \eqn{n_j} the cases of decision maker \eqn{j}, \eqn{k_j}
#' those decided `out`, \eqn{m} the decision makers and
#' \eqn{\hat p = \sum_j k_j / \sum_j n_j}{p = sum k / sum n},
#' \deqn{X^2 = \sum_j \left[\frac{(k_j - n_j \hat p)^2}{n_j \hat p} +
#'   \frac{(n_j - k_j - n_j (1 - \hat p))^2}{n_j (1 - \hat p)}\right]}{X^2 =
#'   sum_j [(k_j - n_j p)^2 / (n_j p) + (n_j - k_j - n_j (1 - p))^2 / (n_j
#'   (1 - p))]}
#' on \eqn{m - 1} degrees of freedom, with no continuity correction (`NA`
#' when \eqn{m < 2} or \eqn{\hat p}{p} is 0 or 1). `low` counts the
#' expected counts under 5, where the chi-square approximation is poor. The
#' rates carry Clopper-Pearson intervals. A small p-value says the rates
#' differ by more than chance would make them if the cases were shared at
#' random; it is not a finding that any one decision maker decides wrongly.
#'
#' @param dec The decision in each case: labels.
#' @param dm The decision maker of each case: labels.
#' @param out The decision whose rate is compared: one of the labels of
#'   `dec`.
#' @param nmin The cases below which a decision maker is left out of the
#'   second test: a whole number from 1 (default 5).
#' @inheritParams rvwtim
#' @return A list: `tab`, a data frame with one row per decision maker
#'   (`dm`, `n`, `k` the decisions that were `out`, `rate`, `lo`, `hi`,
#'   `share` of all such decisions); `test`, two rows (`set`: `"all"` and
#'   `"n >= nmin"`, with `m` the decision makers, `stat`, `df`, `p` and
#'   `low` the cells with an expected count under 5); `drop`, one row per
#'   decision maker left out (`dm`, `stat`, `df`, `p`); `out`; and `level`.
#' @references
#'   Sprott, J. B., Doob, A. N. and Iftene, A. (2021). *Do Independent
#'   External Decision Makers Ensure that "An Inmate's Confinement in a
#'   Structured Intervention Unit Is to End as Soon as Possible"?
#'   \[Corrections and Conditional Release Act, Section 33\]*. Reports and
#'   Public Policy Documents 51, Schulich School of Law, Dalhousie
#'   University, 10 May 2021.
#'   <https://digitalcommons.schulichlaw.dal.ca/reports/51/>
#'
#'   Clopper, C. J. and Pearson, E. S. (1934). The use of confidence or
#'   fiducial limits illustrated in the case of the binomial.
#'   *Biometrika*, 26(4), 404-413. \doi{10.1093/biomet/26.4.404}
#'
#'   Pearson, K. (1900). On the criterion that a given system of deviations
#'   from the probable in the case of a correlated system of variables is
#'   such that it can be reasonably supposed to have arisen from random
#'   sampling. *The London, Edinburgh, and Dublin Philosophical Magazine
#'   and Journal of Science*, 50(302), 157-175.
#'   \doi{10.1080/14786440009463897}
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' dm <- rep(c("a", "b", "c", "d"), c(30, 28, 25, 4))
#' dec <- rep(c("remain", "remove", "remain", "remove", "remain", "remove",
#'              "remain"), c(24, 6, 10, 18, 15, 10, 4))
#' dmvar(dec, dm, out = "remain")
#' @export
dmvar <- function(dec, dm, out, nmin = 5, level = 0.95) {
  .dmck(dec, dm, out, nmin)
  dec <- as.character(dec)
  dm <- as.character(dm)
  lev <- unique(dm)
  a <- 1 - .sdlev(level, "dmvar")
  j <- match(dm, lev)
  nn <- tabulate(j, length(lev))
  kk <- tabulate(j[dec == as.character(out)], length(lev))
  ci <- .sdcp(kk, nn, a)
  tab <- data.frame(dm = lev, n = nn, k = kk, rate = ci$share, lo = ci$lo,
                    hi = ci$hi, share = kk / sum(kk),
                    stringsAsFactors = FALSE)
  big <- nn >= nmin
  test <- cbind(set = c("all", "n >= nmin"),
                rbind(.dmchi(nn, kk), .dmchi(nn[big], kk[big])),
                stringsAsFactors = FALSE)
  drop <- do.call(rbind, lapply(seq_along(lev), function(i) {
    cbind(dm = lev[i], .dmchi(nn[-i], kk[-i])[c("stat", "df", "p")],
          stringsAsFactors = FALSE)
  }))
  list(tab = tab, test = test, drop = drop, out = as.character(out),
       level = level)
}

# ---- checks and parts shared by the three --------------------------------

#' `x` checked as numbers from 0 with none missing; returns how many.
#' @noRd
.sdnum <- function(x, nm, fn) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x < 0)) {
    stop(fn, ": `", nm, "` must be numbers from 0 with no missing value.",
         call. = FALSE)
  }
  length(x)
}

#' `x` checked as percentages from 0 to 100 with none missing; returns how many.
#' @noRd
.sdpct <- function(x, nm, fn) {
  if (!is.numeric(x) || !length(x) || anyNA(x) || any(x < 0 | x > 100)) {
    stop(fn, ": `", nm, "` must be percentages from 0 to 100 with no ",
         "missing value.", call. = FALSE)
  }
  length(x)
}

#' Stops: an argument must have one value per stay.
#' @noRd
.sdlen <- function(nm, fn) {
  stop(fn, ": `", nm, "` must have one value per stay.", call. = FALSE)
}

#' `cuts` checked as increasing numbers above 0 and below `top`.
#' @noRd
.sdcuts <- function(cuts, fn, top) {
  bad <- !is.numeric(cuts) || !length(cuts) || anyNA(cuts)
  if (!bad) {
    bad <- any(cuts <= 0 | cuts >= top) || is.unsorted(cuts, strictly = TRUE)
  }
  if (bad) {
    stop(fn, ": `cuts` must be increasing numbers above 0",
         c("", paste(" and below", top))[is.finite(top) + 1L], ".",
         call. = FALSE)
  }
  invisible(NULL)
}

#' `level` checked as one number between 0 and 1.
#' @noRd
.sdlev <- function(level, fn) {
  if (!.pnum1(level) || level <= 0 || level >= 1) {
    stop(fn, ": `level` must be one number between 0 and 1.", call. = FALSE)
  }
  level
}

#' the groups in the order they appear, then "all"
#' @noRd
.sdgrp <- function(by, n, fn) {
  if (is.null(by)) {
    return(list(lev = "all", all = function(k) rep(TRUE, n)))
  }
  if (length(by) != n || anyNA(by) || !is.atomic(by)) {
    stop(fn, ": `by` must have one label per stay and no missing value.",
         call. = FALSE)
  }
  by <- as.character(by)
  list(lev = c(unique(by), "all"),
       all = function(k) if (k == "all") rep(TRUE, n) else by == k)
}

#' the names of the bands the cuts part: up to the first, between, over the
#' last (or, with `top`, over the last and under `top`)
#' @noRd
.sdband <- function(cuts, top = NULL) {
  f <- sprintf("%.15g", cuts)
  k <- length(f)
  c(if (is.null(top)) paste("up to", f[1L]) else paste("over 0 to", f[1L]),
    if (k > 1L) paste("over", f[-k], "to", f[-1L]),
    if (is.null(top)) paste("over", f[k]) else
      paste("over", f[k], "to under", top))
}

#' k of n: the share and its Clopper-Pearson limits (NA of no cases)
#' @noRd
.sdcp <- function(k, n, a) {
  lo <- suppressWarnings(ifelse(k > 0, stats::qbeta(a / 2, k, n - k + 1), 0))
  hi <- suppressWarnings(ifelse(k < n, stats::qbeta(1 - a / 2, k + 1, n - k),
                                1))
  z <- n == 0
  list(share = ifelse(z, NA_real_, k / n), lo = ifelse(z, NA_real_, lo),
       hi = ifelse(z, NA_real_, hi))
}

#' the stays that missed, by the hours they received on the days they missed
#' @noRd
.enthrs <- function(hours, miss, n) {
  if (length(hours) != n || !(is.numeric(hours) || all(is.na(hours))) ||
        any(hours < 0, na.rm = TRUE)) {
    stop("entcmp: `hours` must be numbers from 0 (NA: none missed), one ",
         "per stay.", call. = FALSE)
  }
  hc <- c(0.5, 1, 2, 3)
  s <- miss > 0 & !is.na(hours)
  nn <- tabulate(1L + rowSums(outer(as.numeric(hours)[s], hc, ">")), 5L)
  data.frame(band = .sdband(hc), n = nn, share = nn / sum(s),
             stringsAsFactors = FALSE)
}

#' refusals: the stays that refused most days, and those that missed on more
#' days than they refused
#' @noRd
.entref <- function(ref, miss, n, g) {
  if (.sdpct(ref, "ref", "entcmp") != n) .sdlen("ref", "entcmp")
  do.call(rbind, lapply(g$lev, function(k) {
    s <- g$all(k)
    data.frame(group = k, n = sum(s), most = sum(s & ref > 50),
               net = sum(s & miss > ref), stringsAsFactors = FALSE)
  }))
}

#' the checks of dmvar()
#' @noRd
.dmck <- function(dec, dm, out, nmin) {
  n <- length(dec)
  if (!n || anyNA(dec) || !is.atomic(dec)) {
    stop("dmvar: `dec` must be labels with no missing value.", call. = FALSE)
  }
  if (length(dm) != n || anyNA(dm) || !is.atomic(dm)) {
    stop("dmvar: `dm` must have one label per case and no missing value.",
         call. = FALSE)
  }
  if (length(out) != 1L || is.na(out) ||
        !as.character(out) %in% as.character(dec)) {
    stop("dmvar: `out` must be one of the decisions in `dec`.", call. = FALSE)
  }
  if (length(unique(as.character(dm))) < 2L) {
    stop("dmvar: `dm` must name two or more decision makers.", call. = FALSE)
  }
  if (!.pnum1(nmin, 1, Inf, TRUE)) {
    stop("dmvar: `nmin` must be one whole number from 1.", call. = FALSE)
  }
  invisible(NULL)
}

#' Pearson's chi-square that k of n is one rate over the decision makers
#' @noRd
.dmchi <- function(n, k) {
  m <- length(n)
  tot <- sum(n)
  p <- sum(k) / tot
  if (m < 2L || p == 0 || p == 1) {
    return(data.frame(m = m, stat = NA_real_, df = NA_real_, p = NA_real_,
                      low = NA_real_))
  }
  e <- c(n * p, n * (1 - p))
  st <- sum((c(k, n - k) - e)^2 / e)
  data.frame(m = m, stat = st, df = as.numeric(m - 1),
             p = stats::pchisq(st, m - 1, lower.tail = FALSE),
             low = as.numeric(sum(e < 5)))
}
