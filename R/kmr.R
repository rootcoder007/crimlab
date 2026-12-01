#' Kaplan-Meier survival and recurrence
#'
#' Estimates the share still without an event at each time since the
#' start (release, placement, a case opening, the last incident at a
#' place) by Kaplan-Meier, by group, with Greenwood's standard error and
#' the log-scale interval of `survival::survfit()` (its default), each
#' group's median (where the curve sits at exactly 1/2, halfway to its
#' next fall, as `survfit()` does), and the log-rank test between groups
#' (`survival::survdiff()`). Each product step is a factor in \eqn{[0, 1]},
#' so the curve starts at most 1 and never rises (`proof("kmrec")`).
#'
#' In symbols, with \eqn{n_j} at risk and \eqn{d_j} events at the
#' distinct times \eqn{t_j},
#' \deqn{\hat S(t) = \prod_{t_j \le t} \Big(1 - \frac{d_j}{n_j}\Big),
#' \quad \mathrm{se}(t) = \hat S(t) \sqrt{\sum_{t_j \le t}
#' \frac{d_j}{n_j (n_j - d_j)}},}{S(t) = prod_(t_j <= t) (1 - d_j / n_j),
#' se(t) = S(t) sqrt(sum_(t_j <= t) d_j / (n_j (n_j - d_j))),}
#' and the interval is \eqn{\hat S(t) \exp(\pm z\, \mathrm{se}(t) / \hat
#' S(t))}{S(t) exp(+/- z se(t) / S(t))}, cut at 1, with \eqn{z} the normal
#' quantile of `level`. The log-rank statistic is
#' \eqn{(O - E)^\top V^{-} (O - E)}{(O - E)' V^- (O - E)} over the groups'
#' observed and expected events, on the number of groups less one degrees
#' of freedom. Censoring is taken as unrelated to the risk of the event;
#' a curve of recorded events (rearrests, readmissions) is a curve of what
#' was recorded, not of behaviour.
#'
#' The column `cumhaz` is the Nelson-Aalen estimate of the cumulative
#' hazard (Nelson 1972; Aalen 1978),
#' \deqn{\hat H(t) = \sum_{t_j \le t} \frac{d_j}{n_j},}{H(t) = sum_(t_j <=
#' t) d_j / n_j,}
#' as `survival::survfit(ctype = 1)` gives it (`cumhaz`); with the event
#' indicator it is the covariate that White and Royston (2009) recommend
#' for imputing a variable missing in survival data. No variance of it
#' is computed. It is not \eqn{-\log \hat S(t)}{-log S(t)}, which is
#' larger after every event, since \eqn{-\log(1 - a) > a}{-log(1 - a) > a}
#' for \eqn{0 < a < 1}; the two are close while each \eqn{d_j / n_j} is
#' small.
#'
#' Durations are given directly (`time`, with `event` 0 where a duration
#' was cut short), or, with `unit`, `time` holds the times of events and
#' the durations are the gaps between one unit's consecutive events (time
#' to a repeat incident at a place, a repeat admission of a person); with
#' `end` each unit's last gap, from its last event to `end`, enters as
#' censored, so units with long quiet spells count.
#'
#' `w` gives the number of durations each row stands for (a table of
#' durations by their counts): the result is exactly that of the rows
#' repeated `w` times, so \eqn{n_j} and \eqn{d_j} above are sums of `w`
#' and `n` in the result is \eqn{\sum w}{sum(w)}. It is a frequency, not a
#' sampling weight: the standard errors and the test treat every copy as
#' an observed duration. Not read with `unit`.
#'
#' @section Setting and notation:
#' Durations \eqn{T_i} with event indicators \eqn{\delta_i}{delta_i}
#' (`event`), groups \eqn{g}; the distinct event times \eqn{t_j}, the
#' at-risk counts \eqn{n_j} and events \eqn{d_j} (sums of `w`);
#' \eqn{\hat S}{S}, \eqn{\hat H}{H} the survival and cumulative hazard;
#' \eqn{O}, \eqn{E}, \eqn{V} the observed and expected events and their
#' covariance in the log-rank test.
#'
#' @section Algorithm:
#' One sort and one pass per group for the curves (closed forms); the
#' log-rank sums over the pooled distinct times, \eqn{V^-}{V^-} a
#' generalised inverse.
#'
#' @section Assumptions:
#' Independent durations and non-informative censoring (censoring
#' unrelated to the risk of the event); the intervals and the test are
#' large-sample.
#'
#' @param time Durations from 0, or with `unit` the times of events:
#'   finite numbers from 0.
#' @param event `NULL` (every duration ends in an event) or 1 for an event
#'   and 0 for a censored duration (logical or numbers); not read with
#'   `unit`.
#' @param grp `NULL`, or the group of each time: labels. With `unit` it
#'   must be the same for every time of a unit.
#' @param unit `NULL`, or the unit of each event time: labels.
#' @param end With `unit`, `NULL` or the end of observation: one number at
#'   or after every time.
#' @param level The confidence level: one number strictly between 0 and 1.
#'   Default `0.95`.
#' @param w `NULL`, or the number of durations each row stands for: whole
#'   numbers from 1, one per row (not with `unit`).
#' @return An object of class `kmrec`, a list: `km`, one row per group and
#'   distinct time (`grp`, `time`, `nrisk`, `nevent`, `ncens`, `surv`,
#'   `se`, `lo`, `hi`, `cumhaz`); `med`, one row per group (`grp`, `n`,
#'   `events`, `median`, `NA` when the curve never reaches 1/2); `lr`,
#'   `NULL` for one
#'   group, otherwise the log-rank `stat`, `df` and `p`; `n`, the durations;
#'   and `level`.
#' @references
#'   Kaplan, E. L. and Meier, P. (1958). Nonparametric estimation from
#'   incomplete observations. *Journal of the American Statistical
#'   Association*, 53(282), 457-481. \doi{10.1080/01621459.1958.10501452}
#'
#'   Maltz, M. D. (1984). *Recidivism*. Academic Press, Orlando, FL.
#'
#'   Greenwood, M. (1926). *A Report on the Natural Duration of Cancer*.
#'   Reports on Public Health and Medical Subjects, 33. Ministry of
#'   Health. His Majesty's Stationery Office, London.
#'
#'   Nelson, W. (1972). Theory and applications of hazard plotting for
#'   censored failure data. *Technometrics*, 14(4), 945-966.
#'   \doi{10.1080/00401706.1972.10488991}
#'
#'   Aalen, O. (1978). Nonparametric inference for a family of counting
#'   processes. *The Annals of Statistics*, 6(4), 701-726.
#'   \doi{10.1214/aos/1176344247}
#'
#'   White, I. R. and Royston, P. (2009). Imputing missing covariate values
#'   for the Cox model. *Statistics in Medicine*, 28(15), 1982-1998.
#'   \doi{10.1002/sim.3618}
#'
#'   Mantel, N. (1966). Evaluation of survival data and two new rank order
#'   statistics arising in its consideration. *Cancer Chemotherapy
#'   Reports*, 50(3), 163-170.
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' kmrec(c(3, 8, 8, 12, 20, 24), event = c(1, 1, 0, 1, 0, 1),
#'       grp = c("a", "a", "a", "b", "b", "b"))
#' # repeat incidents at three places, watched to day 100
#' kmrec(c(2, 9, 30, 5, 70, 11, 12, 13),
#'       unit = rep(c("p", "q", "r"), c(3, 2, 3)), end = 100)$med
#' # durations tabulated with their counts
#' kmrec(c(3, 8, 12), event = c(1, 0, 1), w = c(4, 2, 5))$km
#' @export
kmrec <- function(
  time,
  event = NULL,
  grp = NULL,
  unit = NULL,
  end = NULL,
  level = 0.95,
  w = NULL
) {
  if (!is.null(w)) {
    fn <- "kmrec"
    if (!is.null(unit)) {
      .ckstop(fn, "`w` is not read with `unit`: give one row per event time")
    }
    n <- length(time)
    for (a in c("event", "grp")) {
      v <- get(a)
      if (!is.null(v) && length(v) != n) {
        .ckstop(fn, "`%s` must have one value per row of `time`", a)
      }
    }
    i <- .kmw(w, n, fn)
    time <- time[i]
    if (!is.null(event)) event <- event[i]
    if (!is.null(grp)) grp <- grp[i]
  }
  .Call(C_clab_r_kmrec, time, event, grp, unit, end, level)
}

#' @export
print.kmrec <- function(x, ...) {
  cat("kmrec: ", x[["n"]], " durations\n", sep = "")
  print(x[["med"]], row.names = FALSE)
  l <- x[["lr"]]
  if (!is.null(l)) {
    cat("log-rank chi-square ", format(l[["stat"]]), " on ", l[["df"]],
        " df, p ", format(l[["p"]]), "\n", sep = "")
  }
  invisible(x)
}

#' The rows repeated by their frequencies w (kmrec(), rptvic()): whole
#' numbers from 1, one per row; the row of each copy.
#' @noRd
.kmw <- function(w, n, fn) {
  ok <- is.numeric(w) && length(w) == n && !anyNA(w) && all(is.finite(w)) &&
    all(w >= 1) && all(w == floor(w))
  if (!ok) {
    .ckstop(fn, "`w` must be whole numbers from 1, one per row")
  }
  # note: the copies are made, so memory grows with sum(w)
  if (sum(w) > .Machine$integer.max) {
    .ckstop(fn, "`w` must add up to at most 2147483647")
  }
  rep.int(seq_len(n), w)
}
