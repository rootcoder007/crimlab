# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright 2026 Vansh Singh Ruhela (rootcoder007)

#' Staffing rules for cyclic demand compared on the time-varying queue
#'
#' Staffs a cycle of periods by each of the period-by-period rules of
#' [erlstf()] (plain SIPP and its lagged variants) to a target probability
#' of delay, evaluates each staffing on the queue whose arrival rate moves
#' from period to period, and tabulates what Green, Kolesar and Soares
#' (2001) tabulate: the staff-hours each rule uses, the periods in which
#' the probability of delay exceeds 110 per cent of the target at some
#' time, and the largest and mean probability of delay over the cycle.
#'
#' @section Method:
#' For each rule \eqn{R} in `rules`, \eqn{c_i^R} is the staffing of
#' [erlstf()] with `by = "pw"`, `tgt` and `lag = R`, and \eqn{p_D^R(t)} the
#' probability of delay of the \eqn{M_t/M/c_t}{Mt/M/ct} queue under it over
#' one cycle in its periodic regime (the Kolmogorov forward equations
#' solved as the section "Time-varying evaluation" of [erlstf()] states).
#' Reported: `shrs` \eqn{= L \sum_i c_i^R}{= L sum c_i}, the staff-hours of
#' the cycle; `nover`, the number of periods with \eqn{\max_{t \in i}
#' p_D^R(t) > 1.1\,\mathrm{tgt}}{max pD > 1.1 tgt} (the paper's count of
#' planning periods whose delay probability exceeds 110 per cent of the
#' target); `pdmax` and `pdavg`, the largest and mean \eqn{p_D^R(t)} over
#' the cycle.
#'
#' @section Algorithm:
#' For each rule, in the order `"none"`, `"mean"`, `"max"`, `"mix"`,
#' `"inf"` whatever the order of `rules`: [erlstf()] with `tv = TRUE`
#' (staffing and the Runge-Kutta evaluation, `nstep` steps a period), then
#' the four measures from its tables.
#'
#' @section Assumptions:
#' Those of [erlstf()]'s time-varying evaluation: Poisson arrivals at a
#' rate constant within each period and repeating every cycle, exponential
#' service of one rate, servers that change at the period boundaries, no
#' abandonment. The paper's arrival rates are sinusoidal within the
#' period; here they are the steps given.
#'
#' Errors: those of [erlstf()]; `rules` not among its `lag` values.
#'
#' @param lam The arrival rate of each period of the cycle: numbers from 0.
#' @param mu The service rate: one positive number.
#' @param tgt The target probability of delay: one number in (0, 1).
#'   Default `0.2`.
#' @param rules The rules compared: any of `"none"`, `"mean"`, `"max"`,
#'   `"mix"`, `"inf"` (see [erlstf()]). Default all five.
#' @param plen The length of a period in the unit of time of the rates.
#'   Default `1`.
#' @param nstep The Runge-Kutta steps per period. Default `60`.
#' @return A list of class `erlcmp`: `tab`, a data frame with a row per
#'   rule (`rule`, `shrs`, `nover`, `pdmax`, `pdavg`); `stf`, the staffing
#'   of each rule (`rule`, `per`, `c`); `curve`, \eqn{p_D(t)} of each rule
#'   (`rule`, `t`, `pd`); `lam`, `tgt`, `plen`.
#' @references
#'   Green, L. V., Kolesar, P. J. and Soares, J. (2001). Improving the SIPP
#'   approach for staffing service systems that have cyclic demands.
#'   *Operations Research*, 49(4), 549-564.
#'   \doi{10.1287/opre.49.4.549.11228}
#' @seealso [erlstf()], [erlq()].
#' @examplesIf isTRUE(getOption("crimlab.examples"))
#' lam <- 6 + 4 * sin(2 * pi * (0:23) / 24)
#' r <- erlcmp(lam, mu = 1, tgt = 0.2, rules = c("none", "mean", "inf"),
#'             nstep = 10)
#' r$tab
#' op <- par(no.readonly = TRUE)
#' plot(r)
#' par(op)
#' @export
erlcmp <- function(lam, mu, tgt = 0.2,
                   rules = c("none", "mean", "max", "mix", "inf"),
                   plen = 1, nstep = 60) {
  fn <- "erlcmp"
  ok <- c("none", "mean", "max", "mix", "inf")
  if (!is.character(rules) || !length(rules) || anyNA(rules) ||
        !all(rules %in% ok)) {
    .ckstop(fn, "`rules` must be among %s", toString(dQuote(ok, FALSE)))
  }
  rules <- ok[ok %in% rules]
  tgt <- .cknum(tgt, "tgt", fn)
  if (tgt <= 0 || tgt >= 1) .ckstop(fn, "`tgt` must be a share in (0, 1)")
  res <- lapply(rules, function(r) {
    .clas(fn, erlstf(lam, mu, tgt = tgt, by = "pw", lag = r, plen = plen,
                     tv = TRUE, nstep = nstep))
  })
  tab <- data.frame(
    rule = rules,
    shrs = vapply(res, function(x) sum(x$tab$c) * plen, 0),
    nover = vapply(res, function(x) sum(x$tab$pdmax > 1.1 * tgt), 0),
    pdmax = vapply(res, function(x) max(x$tab$pdmax), 0),
    pdavg = vapply(res, function(x) mean(x$tv$pd), 0),
    stringsAsFactors = FALSE
  )
  stf <- do.call(rbind, lapply(seq_along(rules), function(j) {
    data.frame(rule = rules[j], per = res[[j]]$tab$per, c = res[[j]]$tab$c,
               stringsAsFactors = FALSE)
  }))
  curve <- do.call(rbind, lapply(seq_along(rules), function(j) {
    data.frame(rule = rules[j], t = res[[j]]$tv$t, pd = res[[j]]$tv$pd,
               stringsAsFactors = FALSE)
  }))
  structure(list(tab = tab, stf = stf, curve = curve,
                 lam = as.vector(res[[1L]]$tab$lam), tgt = tgt, plen = plen),
            class = "erlcmp")
}

#' @export
print.erlcmp <- function(x, ...) {
  cat("erlcmp: staffing rules on the time-varying queue, target P(delay) ",
      format(x[["tgt"]]), "\n", sep = "")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  invisible(x)
}
