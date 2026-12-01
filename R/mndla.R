#' Segregation placements under the Mandela Rules
#'
#' The United Nations Standard Minimum Rules for the Treatment of
#' Prisoners (the Mandela Rules) define solitary confinement as 22 hours
#' or more a day without meaningful human contact (Rule 44), and prolonged
#' solitary confinement, which Rule 43 prohibits, as more than 15
#' consecutive days of it. `mndla()` classifies each placement and gives
#' the share that meets the rules, overall and by group (a year, a
#' region), with three denominators that answer different questions:
#'
#' * `stays`: the share of placements;
#' * `people`: the share of people with at least one qualifying placement;
#' * `cumul`: the share of people whose days in segregation add up to more
#'   than `thr`, counting the stays that may qualify: not those `excl`
#'   marks (contact meeting the rules), nor those `elig` leaves out.
#'
#' With only the length of each stay, a stay qualifies when it is longer
#' than `thr` days, and with `alert`, also when it carries at least `amin`
#' alerts (mental health, suicide risk). With `hours` (the average hours
#' out of cell a day) and `miss` (the percentage of days without the four
#' hours out of cell the law requires), the operational definition of
#' Sprott and Doob (2021, Table 19): a stay with at most 2 hours out and
#' every day missed is solitary confinement (class 1) up to `thr` days and
#' torture (class 2) beyond.
#' `elig` restricts the qualifying stays (to stays with an alert, say, as a
#' proxy for the absence of contact) and `excl` removes those where
#' meaningful contact was recorded. Rows of an aggregate table enter with
#' their counts as `w`; the people denominators then need ids.
#'
#' \strong{Setting and notation.} Rows \eqn{i = 1, \dots, n}{i = 1, ...,
#' n} with \eqn{d_i} the days (`days`), \eqn{w_i} the count (`w`, 1
#' without it), \eqn{a_i} the number of alerts (the sum over the columns
#' of `alert`), \eqn{u_i} the hours out of cell (`hours`), \eqn{m_i} the
#' percentage of days missed (`miss`), \eqn{e_i \in \{0, 1\}}{e_i in {0,
#' 1}} the `elig` value (1 without `elig`), \eqn{x_i \in \{0, 1\}}{x_i in
#' {0, 1}} the `excl` value (0 without `excl`), \eqn{\tau}{tau} = `thr`
#' and \eqn{a_0} = `amin`. The class of row \eqn{i} is
#' \deqn{c_i = \begin{cases} 1\{d_i > \tau \text{ or } a_i \ge a_0\} &
#' \text{duration rule,} \\ 1\{u_i \le 2,\ m_i \ge 100\}\,(1 + 1\{d_i >
#' \tau\}) & \text{with hours,} \end{cases}}{c_i = 1{d_i > tau or a_i >=
#' a0} (duration rule); c_i = 1{u_i <= 2 and m_i >= 100} * (1 + 1{d_i >
#' tau}) (with hours),}
#' then set to 0 when \eqn{x_i = 1} or \eqn{e_i = 0} (the alert term
#' only with `alert`; \eqn{m_i \ge 100}{m_i >= 100} means every day
#' missed). A stay qualifies when \eqn{c_i > 0}.
#'
#' \strong{The three shares.} In each group the share is \eqn{k / n}.
#' For `stays`, \eqn{n = \sum_i w_i}{n = sum_i w_i} over the rows of the
#' group and \eqn{k = \sum_i w_i 1\{c_i > 0\}}{k = sum_i w_i 1{c_i > 0}}
#' (and `sol`, `tor` the sums of \eqn{w_i} with \eqn{c_i = 1} and
#' \eqn{c_i = 2}). A person with stays in two groups is counted in each,
#' and once in `"all"`.
#' Row \eqn{i} stands for \eqn{w_i} stays (1 without `w`) of
#' \eqn{d_i} days each. A person is counted once, however many rows or
#' stays they have; rows with \eqn{w_i = 0} stand for no stay and are
#' left out of the people denominators. `people` counts a person with at
#' least one qualifying row. `cumul` adds up, over the rows \eqn{i} of
#' person \eqn{p} in the group (consecutive stays or not),
#' \deqn{D_p = \sum_{i \in p,\ w_i > 0,\ e_i = 1,\ x_i = 0} w_i d_i,}{D_p
#' = sum of w_i * d_i over the rows i of p with w_i > 0, elig_i TRUE and
#' excl_i FALSE,}
#' and counts the person when \eqn{D_p > \tau}{D_p > tau}: a row of 6
#' days with `w = 3` adds 18 days, as three rows of 6 days do. The alert
#' rule plays no part in `cumul`.
#' `lo` and `hi` are the exact (Clopper-Pearson) interval
#' \deqn{\mathrm{lo} = B_{\alpha/2}(k, n - k + 1), \quad \mathrm{hi} =
#' B_{1-\alpha/2}(k + 1, n - k),}{lo = qbeta(alpha / 2, k, n - k + 1), hi
#' = qbeta(1 - alpha / 2, k + 1, n - k),} with \eqn{B_q(a, b)} the
#' \eqn{q} quantile of the beta distribution, \eqn{\alpha = 1 -}{alpha = 1 -}
#' `level`, `lo` = 0 when \eqn{k = 0} and `hi` = 1 when \eqn{k = n};
#' they are `NA` when \eqn{n} or \eqn{k} is not a whole number
#' (fractional weights), and `share` is `NA` when \eqn{n = 0}.
#'
#' \strong{Algorithm.} One pass classifies the rows and adds the stay
#' counts of each group and of all; the people counts sort the rows by
#' (group, id) and by id (a heap sort, \eqn{O(n \log n)}{O(n log n)}) and
#' add each person's days with compensated summation. Nothing is
#' iterated. The classes compare \eqn{d_i} with \eqn{\tau}{tau} strictly
#' (a stay of exactly `thr` days is not prolonged) and \eqn{u_i \le 2}{u_i
#' <= 2} inclusively. Missing values in `days`, `w`, `hours` or `miss`
#' are refused.
#'
#' \strong{Assumptions.} Each row is one placement (or \eqn{w_i} alike);
#' the shares describe the placements recorded, so they are not estimates
#' of a population share, and the interval is the exact binomial interval
#' for \eqn{k} of \eqn{n} independent trials, which treats the stays (or
#' people) as a sample from a process; stays of one person are not
#' independent, so the `stays` interval is too narrow when people have
#' many stays.
#'
#' Sprott and Doob (2021) left out stays of one day before Table 19;
#' drop them first to reproduce their counts. The classes rest on what
#' the records say about hours out of cell and contact; a record that
#' leaves out contact, or counts time in a yard alone as time out, moves
#' a stay between classes. The result measures the placements, as
#' recorded, against the rules; it is not a legal finding about any
#' person or any decision.
#'
#' Errors: an argument without one value per stay, a negative day count
#' or weight, `hours` without `miss` (or the reverse), `miss` outside 0
#' to 100, `alert` together with `hours`, an alert, `elig` or `excl`
#' value that is not `TRUE`/`FALSE`, 0/1 or `"yes"`/`"no"`, `amin` not a
#' whole number from 1, `thr` below 0, `level` outside (0, 1).
#'
#' @param days The length of each stay in days: numbers from 0.
#' @param id `NULL`, or the person of each stay: labels.
#' @param by `NULL`, or the group of each stay: labels.
#' @param w `NULL`, or the count each row stands for: numbers from 0.
#' @param thr The days beyond which a stay is prolonged: one number from 0.
#'   Default 15.
#' @param hours,miss `NULL`, or the average hours out of cell (from 0) and
#'   the percentage of days without four hours out (0 to 100) of each stay.
#' @param alert `NULL`, or alerts on each stay: one column or several (a
#'   matrix, data frame or list), each `TRUE`/`FALSE`, 0/1 or
#'   `"yes"`/`"no"`.
#' @param amin The alerts at which a stay qualifies whatever its length:
#'   a whole number from 1. Default 2.
#' @param elig,excl `NULL`, or for each stay `TRUE` when it may qualify
#'   (`elig`) or when contact meeting the rules was recorded (`excl`), in
#'   the forms `alert` takes.
#' @param level The level of the exact intervals: one number between 0 and
#'   1. Default 0.95.
#' @return An object of class `mndla`, a list: `tab`, a data frame with
#'   one row per group (then `"all"`) and denominator (`group`, `den`, `n`,
#'   `k` those that qualify, `share`, `lo` and `hi` the Clopper-Pearson
#'   interval for whole counts, and with `hours` `sol` and `tor`, the
#'   stays in each class); `cls`, the class of each stay (0, 1 or 2);
#'   `alerts`, the count of alerts on each stay (with `alert`); and
#'   `rule`, `"duration"` or `"rule44"`.
#' @references
#'   United Nations (2015). *United Nations Standard Minimum Rules for the
#'   Treatment of Prisoners (the Nelson Mandela Rules)*. General Assembly
#'   resolution 70/175. <https://docs.un.org/A/RES/70/175>
#'
#'   Sprott, J. B. and Doob, A. N. (2021). *Solitary Confinement, Torture,
#'   and Canada's Structured Intervention Units*. University of Toronto,
#'   Centre for Criminology and Sociolegal Studies, 23 February 2021.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' set.seed(6)
#' d <- data.frame(id = sample(1:80, 150, TRUE), yr = sample(2021:2022, 150,
#'                 TRUE), days = rgeom(150, 0.08) + 1)
#' mndla(d$days, d$id, d$yr)$tab
#' # the rule of Rules 43 and 44 with hours out of cell
#' mndla(c(5, 20, 30), hours = c(1, 1.5, 3), miss = c(100, 100, 40))$tab
#' @export
mndla <- function(
  days,
  id = NULL,
  by = NULL,
  w = NULL,
  thr = 15,
  hours = NULL,
  miss = NULL,
  alert = NULL,
  amin = 2,
  elig = NULL,
  excl = NULL,
  level = 0.95
) {
  r <- .Call(
    C_clab_r_mndla,
    days,
    id,
    by,
    w,
    thr,
    hours,
    miss,
    alert,
    amin,
    elig,
    excl,
    level
  )
  structure(r, class = "mndla")
}

#' @export
print.mndla <- function(x, ...) {
  cat(
    "mndla: placements under the Mandela Rules (",
    if (x[["rule"]] == "duration") "duration" else "Rules 43 and 44",
    ")\n",
    sep = ""
  )
  print(x[["tab"]], row.names = FALSE)
  invisible(x)
}
