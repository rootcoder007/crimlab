# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception

#' Patrol officers from workload: the performance-based staffing model
#'
#' Officers each period (shift, hour of the week) needs for its calls for
#' service, once a share of their time is kept for patrol, self-initiated
#' and administrative work, and once absences are allowed for: the
#' workload model of Wilson and Weiss (2014). The same arithmetic gives
#' the ICMA saturation index and its "Rule of 60" staffing (McCabe), and
#' the Police Allocation Manual's officers for obligated time (Stenzel
#' 1993).
#'
#' @section Setting and formulas:
#' For period \eqn{p} with \eqn{n_p} calls for service over the span of the
#' data (a year of calls by shift, say), mean time per call \eqn{s_p} in
#' hours (dispatch to the last unit clearing), and a share \eqn{b} of
#' calls handled by an extra back-up unit, the obligated workload is
#' \deqn{W_p = n_p (1 + b) s_p}{W_p = n_p (1 + b) s_p}
#' officer-hours. An officer working the period every day of the span
#' gives \eqn{h d} hours (`plen` times `days`: 8 x 365 = 2,920 for a
#' year of an 8-hour shift), so the officers busy on calls on average are
#' \eqn{B_p = W_p / (h d)}{B_p = W_p / (h d)}. With the share \eqn{q} of
#' time to be spent on calls (`share`: 1/3 in the early IACP model, 0.25
#' in Wilson and Weiss's Delaware, Ohio, example, 0.6 the ceiling of the
#' ICMA Rule of 60), the officers on duty needed are \eqn{N_p = B_p /
#' q}{N_p = B_p / q}, and those to assign are \eqn{N_p\,\mathrm{SRF}}{N_p
#' SRF} with the shift-relief factor of [srfac()] (`srf`), rounded up to
#' whole officers in `nint`. With the officers now on duty \eqn{O_p}
#' (`on`) the saturation index is \eqn{SI_p = B_p / O_p}{SI_p = B_p /
#' O_p}, the share of available officer time taken by the workload.
#'
#' Worked cases: Delaware, Ohio (Wilson and Weiss 2014, tables 3.10 to
#' 3.12): 3,673 hours on shift one over a year, \eqn{3673/2920 = 1.26}
#' officers, times 4 for a 25 per cent share, 5.03, times an SRF of 1.8,
#' 9.06, so 10 officers; the ICMA example (McCabe): 7.52 officer-hours of
#' workload in an hour, \eqn{7.52/0.60 = 12.5} officers on duty, and with
#' a quarter of those assigned away on a typical shift \eqn{12.5/0.75},
#' 17 assigned (`srf = 1/0.75`); the Manual's \eqn{N_r = \mathrm{ADOT} /
#' S}{N_r = ADOT / S} is \eqn{B_p} with `days = 1` and the daily
#' obligated hours. The tests reproduce each.
#'
#' @section Assumptions:
#' Workload is the time recorded by dispatch; back-up officers' time and
#' reports written later are often missing from it (the back-up share
#' \eqn{b} stands in for the first). The model staffs average workload:
#' it does not ask whether a unit is free when a call comes (use
#' [erlstf()] for that), and the share \eqn{q} is a policy choice, not an
#' estimate (Wilson and Weiss 2014 discuss how agencies set it; officers
#' per 1,000 residents, which they criticise, measures no workload).
#' Arithmetic only: no variance is computed.
#'
#' @section Defaults and presets:
#' The default share, 1/3, is the IACP model's as Wilson and Weiss (2014,
#' p. 35) report it (`pre = "iacp"`); `delaware` (0.25 with a relief
#' factor of 1.8, their worked case) and `icma60` (0.6 with 1/0.75,
#' McCabe's) are the other shipped presets ([opspre()]); the share is a
#' policy choice and an agency's own value, given as `share` or in a
#' user's file, is what the model is meant for. The other defaults (8-hour
#' periods, 365 days, no back-up share, no relief factor) are plain
#' choices.
#'
#' Errors: an argument not numeric or not finite; `cfs` or `tpc` below 0;
#' `bkup` below 0; `plen` not in (0, 24]; `days` not positive; `share` not
#' in (0, 1]; `srf` not positive; `on` not positive; lengths that do not
#' recycle.
#'
#' @param cfs The calls for service of each period over the span of the
#'   data: numbers from 0 (or the obligated hours, with `tpc = 1`).
#' @param tpc The mean time per call, in hours: numbers from 0.
#' @param bkup The share of calls with a back-up unit: numbers from 0
#'   (0.25 in Wilson and Weiss's examples).
#' @param plen The hours of the period in a day: numbers in (0, 24] (8 for
#'   a shift, 1 for an hour).
#' @param days The days the counts cover: positive numbers (365 for a
#'   year, 1 for a day's or an hour's average).
#' @param share The share of on-duty time to be spent on calls: numbers in
#'   (0, 1].
#' @param srf The shift-relief factor: positive numbers (1 for officers on
#'   duty only).
#' @param pre `NULL`, the name of a preset (see [opspre()]) or a named
#'   list of values: the values are used for the arguments the call does
#'   not give.
#' @param pfile `NULL`, or a user's file of presets (see [opspre()]).
#' @param presets `NULL`, or presets for this call only: a named list of
#'   named lists of values (see [opsreg()]).
#' @param on `NULL`, or the officers on duty now in each period: positive
#'   numbers (for the saturation index).
#' @return A list of class `ptstaf`: `tab`, a data frame with a row per
#'   period: `per` (the names of `cfs`, or the period numbers), `work`
#'   (\eqn{W}), `busy` (\eqn{B}), `duty` (\eqn{N}), `asgn` (\eqn{N \cdot
#'   \mathrm{SRF}}{N * SRF}), `nint` (it rounded up) and with `on` also `on` and
#'   `si`; `tot`, the sum of `nint`.
#' @references
#'   Wilson, J. M. and Weiss, A. (2014). *A Performance-Based Approach to
#'   Police Staffing and Allocation*. Office of Community Oriented Policing
#'   Services, U.S. Department of Justice, Washington, DC. ISBN
#'   978-1-932582-60-4.
#'
#'   McCabe, J. (undated; the ICMA file is dated November 2013). *An
#'   Analysis of Police Department Staffing: How Many
#'   Officers Do You Really Need?* ICMA Center for Public Safety
#'   Management white paper, International City/County Management
#'   Association, Washington, DC.
#'
#'   Stenzel, W. W. (1993). *Police Personnel Allocation Manual: User's
#'   Guide*, version M3.0. National Highway Traffic Safety
#'   Administration, U.S. Department of Transportation. NCJ 154019.
#' @seealso [srfac()] for the relief factor, [erlstf()] for staffing to a
#'   response target, [ptintv()] for patrol coverage.
#' @examples
#' # Delaware, Ohio: hours on calls by shift over a year (tables 3.10-3.12)
#' ptstaf(c(one = 3673, two = 5280, three = 2124), tpc = 1, days = 365,
#'        share = 0.25, srf = 1.8)
#' # an hour with 7.52 officer-hours of workload, the Rule of 60
#' ptstaf(7.52, 1, plen = 1, days = 1, share = 0.6, srf = 1 / 0.75,
#'        on = 10)$tab
#' @export
ptstaf <- function(cfs, tpc, bkup = 0, plen = 8, days = 365, share = 1 / 3,
                   srf = 1, on = NULL, pre = NULL, pfile = NULL,
                   presets = NULL) {
  fn <- "ptstaf"
  .opsset(pre, pfile, fn, names(as.list(match.call()))[-1L],
          environment(), presets)
  if (missing(tpc)) {
    .ckstop(fn, "`tpc` must be given (or a preset that sets it)")
  }
  nm <- names(cfs)
  cfs <- .cknum(cfs, "cfs", fn, scalar = FALSE, min = 0)
  tpc <- .cknum(tpc, "tpc", fn, scalar = FALSE, min = 0)
  bkup <- .cknum(bkup, "bkup", fn, scalar = FALSE, min = 0)
  plen <- .cknum(plen, "plen", fn, scalar = FALSE, min = 0, max = 24)
  if (any(plen == 0)) .ckstop(fn, "`plen` must be positive")
  days <- .cknum(days, "days", fn, scalar = FALSE, positive = TRUE)
  share <- .cknum(share, "share", fn, scalar = FALSE, min = 0, max = 1)
  if (any(share == 0)) .ckstop(fn, "`share` must be positive")
  srf <- .cknum(srf, "srf", fn, scalar = FALSE, positive = TRUE)
  if (!is.null(on)) on <- .cknum(on, "on", fn, scalar = FALSE,
                                 positive = TRUE)
  l <- list(cfs = cfs, tpc = tpc, bkup = bkup, plen = plen, days = days,
            share = share, srf = srf, on = on)
  l <- l[!vapply(l, is.null, NA)]
  k <- lengths(l)
  n <- max(k)
  if (any(n %% k != 0)) {
    .ckstop(fn, paste("the arguments must have lengths that recycle to a",
                      "common length (%s)"), paste(k, collapse = ", "))
  }
  l <- lapply(l, rep_len, n)
  work <- l$cfs * (1 + l$bkup) * l$tpc
  busy <- work / (l$plen * l$days)
  duty <- busy / l$share
  asgn <- duty * l$srf
  # note: a product that is a whole number up to rounding error (5 x 1.8)
  # is not lifted to the next officer
  nint <- ceiling(asgn - 1e-9 * pmax(1, asgn))
  per <- if (!is.null(nm) && length(nm) == n) nm else as.character(seq_len(n))
  tab <- data.frame(per = per, work = work, busy = busy, duty = duty,
                    asgn = asgn, nint = nint, stringsAsFactors = FALSE)
  .ptstaf2(on, l, busy, nint, tab)
}

#' ptstaf() from here on, split off to keep it short.
#' @noRd
.ptstaf2 <- function(on, l, busy, nint, tab) {
  if (!is.null(on)) {
    tab$on <- l$on
    tab$si <- busy / l$on
  }
  structure(list(tab = tab, tot = sum(nint)), class = "ptstaf")
}

#' @export
print.ptstaf <- function(x, ...) {
  cat("ptstaf: patrol officers from workload; ", format(x[["tot"]]),
      " to assign over ", nrow(x[["tab"]]), " period",
      if (nrow(x[["tab"]]) != 1L) "s", "\n", sep = "")
  print(format(x[["tab"]], digits = 4), row.names = FALSE)
  invisible(x)
}
